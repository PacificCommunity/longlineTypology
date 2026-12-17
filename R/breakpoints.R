## R/breakpoints.R -- breakpoint analysis of the cluster time series.
##
## The method and its detection limits are described in the appendices of
## the breakpoint report (inst/reports/breakpoint_report.Rmd).
##
## Per (cluster, variable) monthly series (aggregateClusterTimeSeries()):
##   1. candidates: EnvCpt (default; mean/trend x iid/AR1 x with/without
##      changepoints, best by AIC) or PELT on the noise-scaled series.
##   2. characterisation of each candidate on +/- `window` months:
##        ramp  y = a + b t + delta * ramp(t; start, duration)
##        pulse y = a + b t + delta * exp(-(t - start) / tau), t >= start
##      against no change y = a + b t, over grids of start / duration / tau.
##      Likelihood ratio with an AR(1)-corrected effective sample size;
##      profile interval [d_lo, d_hi] on the transition duration.
##   3. classification against a timescale T_c: cohort timescale (von
##      Bertalanffy age at the local mean length) or a fixed number of months
##      (HBF: 12 by default in analyseClusterBreakpoints()):
##        pulse fits better and tau <= transient_tau_frac * T_c -> "transient"
##        d_lo >  T_c   -> "gradual"
##        d_hi <= T_c   -> "abrupt"; d_lo <= T_c < d_hi -> "ambiguous"
##      then, for abrupt AND ambiguous changes (if spatial data given):
##        flag mix changed more than usual     -> "composition"
##        else same flags moved more than usual -> "relocation"
##        else abrupt -> "unexplained" (ambiguous stays "ambiguous")
##   4. analyseClusterBreakpoints() (needs all clusters):
##      - "composition" changes whose flag gains / losses are mirrored by
##        another cluster at the same time -> "switch" (rows moving between
##        clusters: the clustering-relevant signal). Not mirrored = the
##        cluster's membership changed for another reason (fleet entering /
##        leaving the fishery): stays "composition".
##      - changes found at the same time in most clusters -> common = TRUE
##        (data / reporting events, or a fleet appearing everywhere). Switch
##        changes are never common and do not count towards it.

utils::globalVariables(c("x", "start_date", "end_plot", "lab"))

.BP_ORIGIN <- as.Date("1900-01-15")

## Colours of the labels in the breakpoint plots
.BP_COLS <- c(unexplained = "#d7301f", abrupt = "#d7301f", switch = "#ae017e", composition = "#7a0177",
			  relocation = "#2b8cbe", transient = "#41ab5d", gradual = "#969696",
			  ambiguous = "#fdae61", common = "#000000")

.bpMonthIdx <- function(d, origin = .BP_ORIGIN) {
	d <- as.POSIXlt(d); o <- as.POSIXlt(origin)
	(d$year - o$year) * 12 + (d$mon - o$mon) + 1
}

.bpIdxToDate <- function(i, origin = .BP_ORIGIN) {
	out <- rep(as.Date(NA), length(i)); ok <- !is.na(i)
	if (any(ok)) out[ok] <- seq(origin, by = "month", length.out = max(i[ok]))[i[ok]]
	out
}

.bpRamp <- function(t, s, d) pmin(pmax((t - s + 1) / d, 0), 1)

.bpHaversine <- function(lon1, lat1, lon2, lat2) {
	rad <- pi / 180
	dlat <- (lat2 - lat1) * rad; dlon <- (lon2 - lon1) * rad
	a <- sin(dlat / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(dlon / 2)^2
	6371 * 2 * atan2(sqrt(a), sqrt(1 - a))
}

# ---- input series ------------------------------------------------------------

#' Aggregate fisheries data into monthly time series per cluster
#'
#' Minimal, purpose-built aggregation for breakpoint analysis: catch per unit
#' effort (CPUE), mean length, and mean hooks-between-floats, one row per
#' cluster and calendar month. Rows with different dates in the same month
#' are pooled. Not a general-purpose cluster summary: see
#' [summaryClusters()] for per-cluster (not per-month) statistics.
#'
#' Missing lengths are ignored. Lengths labelled `"imputed"` in `len_source`
#' or from the sources listed in `len_exclude`, and HBF values that were not
#' reported (`hbf_outlier`), are set to `NA` before averaging, whatever the
#' clustering scenario, so each monthly value rests on the remaining rows only. A (cluster, month) with
#' no remaining row gets `NA`, which the breakpoint analysis drops. CPUE is
#' not affected. If `len_source` or `hbf_outlier` is absent, every value of
#' that variable is used.
#'
#' @param df Data frame with `cluster`, `ymd`, `<species>_n`, `E`, `mean_len`,
#'   `mean_hbf` columns, and optionally `len_source` and `hbf_outlier`.
#'   Missing `mean_len` / `mean_hbf` values are ignored.
#' @param use_imputed Also use the imputed values: lengths labelled
#'   `"imputed"`, and every HBF value whatever its `hbf_outlier`. Default
#'   `FALSE`.
#' @param len_exclude Other values of `len_source` whose lengths are left out,
#'   e.g. `"aggregated_allyear"`. Default `NULL` (none).
#' @param hbf_valid Character, values of `hbf_outlier` marking a reported
#'   HBF (default `"valid"`). Rows with any other value are left out of
#'   `mean_hbf`.
#' @param verbose Print the species and the length sources used. Default
#'   `TRUE`.
#' @param species Focal species, whose catch gives the CPUE. `NULL` (default):
#'   the species attached by [breakpointData()], otherwise `"yft"`.
#'
#' @return A data frame with one row per (cluster, month) present in `df`,
#'   columns `cluster`, `date` (the earliest date of the month in `df`),
#'   `CPUE`, `mean_len`, `mean_hbf`, and `n_len`,
#'   `n_hbf` (number of rows behind each `mean_len` / `mean_hbf` value),
#'   sorted by cluster then date. Attribute `"species"` holds the focal
#'   species.
#'
#' @examples
#' mock <- mockLonglineData()
#' mock$cluster <- match(mock$mock_strategy, unique(mock$mock_strategy))
#' mock$date    <- mock$ymd
#' head(aggregateClusterTimeSeries(mock))
#' ts <- aggregateClusterTimeSeries(mock, len_exclude = "aggregated_allyear")
#'
#' @family breakpoint analysis
#' @export
aggregateClusterTimeSeries <- function(df, use_imputed = FALSE, len_exclude = NULL,
									   hbf_valid = "valid", verbose = TRUE, species = NULL) {
	species <- .speciesOf(species, df)
	sp_n    <- .catchCol(df, species)
	len_exclude <- .checkLenExclude(df, len_exclude, use_imputed)
	if (verbose) message("CPUE: ", sp_n, " / E. ", .lenSourceText(df, len_exclude))
	## One group per cluster and calendar month; the breakpoint analysis
	## indexes the series by month (.bpMonthIdx()).
	key   <- paste(as.character(df$cluster), .bpMonthIdx(df$ymd), sep = "\r")
	first <- !duplicated(key)
	d_cluster <- df$cluster[first]
	d_date    <- as.Date(as.numeric(tapply(as.numeric(df$ymd), factor(key, unique(key)), min)),
						 origin = "1970-01-01")

	len <- df$mean_len
	hbf <- df$mean_hbf
	if (length(len_exclude)) len[df$len_source %in% len_exclude] <- NA
	if (!use_imputed && "hbf_outlier" %in% names(df)) hbf[!df$hbf_outlier %in% hbf_valid] <- NA

	sums <- rowsum(as.matrix(df[, c(sp_n, "E")]), group = key, reorder = FALSE)
	CPUE <- sums[, sp_n] / sums[, "E"]

	## mean and number of non-missing values per key
	mean_by_key <- function(x) {
		ok <- !is.na(x)
		m  <- rowsum(cbind(v = ifelse(ok, x, 0), n = ok), group = key, reorder = FALSE)
		list(mean = ifelse(m[, "n"] > 0, m[, "v"] / m[, "n"], NA_real_), n = m[, "n"])
	}
	ml <- mean_by_key(len)
	mh <- mean_by_key(hbf)

	out <- data.frame(cluster = d_cluster, date = d_date, CPUE = CPUE,
					  mean_len = ml$mean, mean_hbf = mh$mean, n_len = ml$n, n_hbf = mh$n)
	out <- out[order(out$cluster, out$date), ]
	attr(out, "species") <- species
	out
}


# ---- detection and classification ---------------------------------------------

#' Age (months) at length from the von Bertalanffy growth curve
#'
#' Inverts the von Bertalanffy growth curve
#' `L(a) = Linf * (1 - exp(-K * (a - t0)))`, with `a` and `t0` in years, and
#' returns the age in months. Used as the cohort timescale of the breakpoint
#' analysis.
#'
#' @param len Numeric, fork length (cm).
#' @param growth Growth parameters: the list of [growthParams()], or
#'   `c(Linf = , K = , t0 = )` in cm, per year and years.
#' @return Numeric, age in months; `NA` where `len >= Linf`.
#' @examples
#' vbAgeMonths(c(80, 100, 120), growthParams("yft"))
#' vbAgeMonths(c(80, 100), c(Linf = 110, K = 0.4, t0 = -0.5))
#'
#' @family breakpoint analysis
#' @export
vbAgeMonths <- function(len, growth) {
	growth <- .checkGrowth(growth)
	out <- rep(NA_real_, length(len)); ok <- !is.na(len) & len < growth$Linf
	out[ok] <- (growth$t0 - log(1 - len[ok] / growth$Linf) / growth$K) * 12
	out
}

.bpCandidatesPELT <- function(t, y, smooth_span = 0.05, minseglen = 12, penalty = "BIC") {
	sigma <- stats::mad(diff(y)) / sqrt(2)
	z <- if (is.finite(sigma) && sigma > 0) y / sigma else y
	if (!is.null(smooth_span) && !is.na(smooth_span))
		z <- as.numeric(stats::predict(stats::loess(z ~ t, span = smooth_span, degree = 1)))
	if (length(z) <= 2 * minseglen) return(integer(0))
	cp <- changepoint::cpts(changepoint::cpt.mean(z, method = "PELT", penalty = penalty,
												  minseglen = minseglen, test.stat = "Normal"))
	cp[cp < length(z)]
}

.bpCandidatesEnvCpt <- function(y, models = c("mean", "meancpt", "meanar1", "meanar1cpt",
											  "trend", "trendcpt", "trendar1", "trendar1cpt"),
								minseglen = 12) {
	fit <- EnvCpt::envcpt(y, models = models, minseglen = minseglen, verbose = FALSE)
	aic <- stats::AIC(fit)
	if (is.null(names(aic))) names(aic) <- models
	best <- names(aic)[which.min(aic)]
	cp <- if (grepl("cpt", best)) changepoint::cpts(fit[[best]]) else integer(0)
	cp <- cp[cp < length(y)]
	## kept for breakpoint inspection (why a change was / was not proposed)
	cpt_models <- intersect(grep("cpt", names(aic), value = TRUE), names(fit))
	attr(cp, "aic")  <- aic
	attr(cp, "cpts") <- stats::setNames(lapply(cpt_models, function(m) {
		v <- changepoint::cpts(fit[[m]]); v[v < length(y)] }), cpt_models)
	cp
}

.bpCharacterise <- function(t, y, cand_t, T_c, window = 72,
							durations = c(1, 3, 6, 12, 18, 24, 36, 48, 72, 96),
							pulse_taus = c(3, 6, 9, 12, 18, 24, 36, 48, 72, 120),
							start_slack = 12, margin = 6, detail = FALSE) {
	in_w <- t >= cand_t - window & t <= cand_t + window
	tw <- t[in_w]; yw <- y[in_w]; n <- length(yw)
	if (n < 24) return(NULL)
	X0   <- cbind(1, tw - cand_t)
	rss0 <- sum(stats::.lm.fit(X0, yw)$residuals^2)

	prof <- stats::setNames(rep(NA_real_, length(durations)), durations)
	best <- list(rss = Inf)
	for (d in durations) {
		starts <- seq(cand_t - d - start_slack, cand_t + start_slack)
		starts <- starts[starts > min(tw) + margin & starts + d < max(tw) - margin]
		if (!length(starts)) next
		rss_d <- vapply(starts, function(s)
			sum(stats::.lm.fit(cbind(X0, .bpRamp(tw, s, d)), yw)$residuals^2), numeric(1))
		k <- which.min(rss_d)
		prof[as.character(d)] <- rss_d[k]
		if (rss_d[k] < best$rss) best <- list(rss = rss_d[k], s = starts[k], d = d)
	}
	if (!is.finite(best$rss)) return(NULL)

	fit   <- stats::.lm.fit(cbind(X0, .bpRamp(tw, best$s, best$d)), yw)
	delta <- fit$coefficients[3]
	res   <- fit$residuals
	phi   <- suppressWarnings(stats::cor(res[-1], res[-n]))
	phi   <- if (is.finite(phi)) min(max(phi, 0), 0.95) else 0
	n_eff <- n * (1 - phi) / (1 + phi)

	ok    <- is.finite(prof)
	in_ci <- n_eff * log(prof[ok] / best$rss) <= stats::qchisq(0.95, 1)
	d_ok  <- durations[ok]

	p_starts <- seq(cand_t - 24, cand_t + start_slack)
	p_starts <- p_starts[p_starts > min(tw) + margin & p_starts < max(tw) - margin]
	best_p <- list(rss = Inf, s = NA_real_, tau = NA_real_)
	for (tau in pulse_taus) {
		if (!length(p_starts)) break
		rss_p <- vapply(p_starts, function(s)
			sum(stats::.lm.fit(cbind(X0, ifelse(tw >= s, exp(-(tw - s) / tau), 0)), yw)$residuals^2),
			numeric(1))
		k <- which.min(rss_p)
		if (rss_p[k] < best_p$rss) best_p <- list(rss = rss_p[k], s = p_starts[k], tau = tau)
	}
	rss_best <- min(best$rss, best_p$rss)
	lr <- n_eff * log(rss0 / rss_best)

	pre <- y[t >= best$s - 12 & t < best$s]
	out <- data.frame(cand_t = cand_t, s_hat = best$s, d_hat = best$d,
			   d_lo = min(d_ok[in_ci]), d_hi = max(d_ok[in_ci]),
			   T_c = T_c, delta = unname(delta), pre_level = if (length(pre)) mean(pre) else NA_real_,
			   lr = lr, p_nominal = stats::pchisq(lr, df = 3, lower.tail = FALSE),
			   phi = phi, n_eff = n_eff,
			   pulse_tau = best_p$tau,
			   pulse_gain = if (is.finite(best_p$rss)) n_eff * log(best$rss / best_p$rss) else NA_real_)
	if (detail) {
		## profile over durations (LR statistic against the best ramp and the
		## chi-square cutoff that defines [d_lo, d_hi]) and the three local fits
		pulse_x <- if (is.finite(best_p$rss)) ifelse(tw >= best_p$s, exp(-(tw - best_p$s) / best_p$tau), 0) else NULL
		attr(out, "detail") <- list(
			t = tw, y = yw,
			profile = data.frame(d = durations, rss = unname(prof),
								 stat = n_eff * log(unname(prof) / best$rss),
								 in_ci = is.finite(prof) & n_eff * log(unname(prof) / best$rss) <= stats::qchisq(0.95, 1)),
			crit = stats::qchisq(0.95, 1),
			fit_null  = stats::.lm.fit(X0, yw)$coefficients,
			fitted_null  = yw - stats::.lm.fit(X0, yw)$residuals,
			fitted_ramp  = yw - res,
			fitted_pulse = if (is.null(pulse_x)) NULL else yw - stats::.lm.fit(cbind(X0, pulse_x), yw)$residuals,
			pulse_s = best_p$s, rss0 = rss0, rss_ramp = best$rss, rss_pulse = best_p$rss)
	}
	out
}

.bpDedupe <- function(ch, gap = 6) {
	ch <- ch[order(-ch$lr), , drop = FALSE]
	keep <- logical(nrow(ch))
	for (i in seq_len(nrow(ch))) {
		a1 <- ch$s_hat[i] - gap; a2 <- ch$s_hat[i] + ch$d_hat[i] + gap
		clash <- keep & (ch$s_hat - gap <= a2) & (ch$s_hat + ch$d_hat + gap >= a1)
		keep[i] <- !any(clash)
	}
	ch[keep, , drop = FALSE]
}

#' Per-month, per-group position sums for one cluster
#'
#' Pre-computation for the composition / relocation test of
#' [analyseBreakpoints()]; build once per cluster.
#'
#' @param df Row-level data with `cluster`, `longitude`, `latitude`, the date
#'   column and the group column.
#' @param cluster_id Cluster to tabulate.
#' @param group Column defining the fleet units (default `"flag"`).
#' @param date_col Date column (default `"date"`).
#' @return A list (`mi`, `n`, `slon`, `slat`).
#'
#' @examples
#' mock <- mockLonglineData()
#' mock$cluster <- match(mock$mock_strategy, unique(mock$mock_strategy))
#' mock$date    <- mock$ymd
#' str(spatialMonthTable(mock, cluster_id = 1))
#'
#' @family breakpoint analysis
#' @export
spatialMonthTable <- function(df, cluster_id, group = "flag", date_col = "date") {
	d <- df[df$cluster == cluster_id & !is.na(df$longitude) & !is.na(df$latitude), , drop = FALSE]
	mi <- .bpMonthIdx(d[[date_col]])
	g  <- as.character(d[[group]])
	n    <- tapply(rep(1, nrow(d)), list(mi, g), sum)
	slon <- tapply(d$longitude, list(mi, g), sum)
	slat <- tapply(d$latitude,  list(mi, g), sum)
	n[is.na(n)] <- 0; slon[is.na(slon)] <- 0; slat[is.na(slat)] <- 0
	list(mi = as.integer(rownames(n)), n = n, slon = slon, slat = slat)
}

.bpWindowStats <- function(tab, a1, a2, b1, b2, min_rows = 5) {
	ia <- tab$mi >= a1 & tab$mi < a2
	ib <- tab$mi >= b1 & tab$mi < b2
	na <- colSums(tab$n[ia, , drop = FALSE]); nb <- colSums(tab$n[ib, , drop = FALSE])
	if (sum(na) == 0 || sum(nb) == 0) return(c(comp = NA_real_, reloc = NA_real_))
	comp <- 0.5 * sum(abs(na / sum(na) - nb / sum(nb)))
	both <- na >= min_rows & nb >= min_rows
	reloc <- NA_real_
	if (any(both)) {
		lon_a <- colSums(tab$slon[ia, both, drop = FALSE]) / na[both]
		lat_a <- colSums(tab$slat[ia, both, drop = FALSE]) / na[both]
		lon_b <- colSums(tab$slon[ib, both, drop = FALSE]) / nb[both]
		lat_b <- colSums(tab$slat[ib, both, drop = FALSE]) / nb[both]
		w <- pmin(na[both], nb[both])
		reloc <- sum(w * .bpHaversine(lon_a, lat_a, lon_b, lat_b)) / sum(w)
	}
	c(comp = comp, reloc = reloc)
}

.bpSpatialTest <- function(s, d, tab, window = 12, null_step = 3, min_rows = 5, detail = FALSE) {
	obs <- .bpWindowStats(tab, s - window, s, s + d, s + d + window, min_rows)
	lo <- min(tab$mi) + window; hi <- max(tab$mi) - d - window
	p_comp <- p_reloc <- NA_real_
	null <- data.frame(mi = integer(), comp = numeric(), reloc = numeric())
	if (lo <= hi) {
		u <- seq(lo, hi, by = null_step)
		nul <- vapply(u, function(ui) .bpWindowStats(tab, ui - window, ui, ui + d, ui + d + window, min_rows),
					  numeric(2))
		empP <- function(o, v) { v <- v[!is.na(v)]; if (is.na(o) || !length(v)) NA_real_ else (1 + sum(v >= o)) / (1 + length(v)) }
		p_comp  <- empP(obs[["comp"]],  nul[1, ])
		p_reloc <- empP(obs[["reloc"]], nul[2, ])
		null <- data.frame(mi = u, comp = nul[1, ], reloc = nul[2, ])
	}
	out <- list(comp_change = obs[["comp"]], p_comp = p_comp, reloc_km = obs[["reloc"]], p_reloc = p_reloc)
	if (detail) out$null <- null
	out
}

.bpEmpty <- function() {
	data.frame(cand_date = as.Date(character()), start_date = as.Date(character()), end_date = as.Date(character()),
			   d_hat = numeric(), d_lo = numeric(), d_hi = numeric(), T_c = numeric(),
			   delta = numeric(), delta_rel = numeric(), lr = numeric(), p_nominal = numeric(),
			   phi = numeric(), pulse_tau = numeric(), pulse_gain = numeric(), class = character(),
			   comp_change = numeric(), p_comp = numeric(), reloc_km = numeric(), p_reloc = numeric(),
			   label = character(), stringsAsFactors = FALSE)
}

## Shared by analyseBreakpoints() and inspectBreakpoint(): pre-processing,
## timescale and classification. Keep in one place so the inspection always
## reproduces the pipeline.
.bpPrepare <- function(dates, x, variable, mean_len, deseason = TRUE) {
	ok <- !is.na(x) & is.finite(x)
	dates <- dates[ok]; x <- x[ok]; ml <- mean_len[ok]
	ord <- order(dates); dates <- dates[ord]; x <- x[ord]; ml <- ml[ord]
	t <- .bpMonthIdx(dates)
	y <- x
	if (variable == "CPUE") {
		pos <- x[x > 0]
		y <- log(pmax(x, if (length(pos)) min(pos) / 2 else 1e-6))
	}
	clim <- NULL
	if (deseason && length(y)) {
		moy <- (t - 1) %% 12
		clim <- tapply(y, moy, mean)
		y <- as.numeric(y - clim[as.character(moy)] + mean(y))
	}
	list(dates = dates, x = x, t = t, y = y, ml = ml, clim = clim)
}

.bpTimescale <- function(t, ml, ct, abrupt_months = NULL, growth) {
	if (!is.null(abrupt_months)) return(abrupt_months)
	suppressWarnings(stats::median(vbAgeMonths(ml[abs(t - ct) <= 12], growth), na.rm = TRUE))
}

.bpClassify <- function(ch, transient_tau_frac = 0.5) {
	transient <- !is.na(ch$pulse_gain) & ch$pulse_gain > 0 & !is.na(ch$T_c) &
				 ch$pulse_tau <= transient_tau_frac * ch$T_c
	ifelse(is.na(ch$T_c), "no_timescale",
	ifelse(transient,         "transient",
	ifelse(ch$d_hi <= ch$T_c, "abrupt",
	ifelse(ch$d_lo >  ch$T_c, "gradual", "ambiguous"))))
}

.bpSpatialLabel <- function(class, p_comp, p_reloc, spatial_alpha = 0.05) {
	label <- class
	ab   <- class == "abrupt"
	fast <- ab | class == "ambiguous"   # abrupt, or possibly abrupt
	comp_sig  <- !is.na(p_comp)  & p_comp  < spatial_alpha
	reloc_sig <- !is.na(p_reloc) & p_reloc < spatial_alpha
	label[fast & comp_sig]               <- "composition"
	label[fast & !comp_sig & reloc_sig]  <- "relocation"
	label[ab   & !comp_sig & !reloc_sig] <- "unexplained"
	label
}

#' Detect and classify changes in one cluster time series
#'
#' Candidate changes are proposed by EnvCpt (or PELT), then each is refitted
#' locally as a lasting change spread over some months (ramp) or a decaying
#' one (pulse), compared with a timescale, and tested for a change of fleet
#' composition or position. The method, the labels and the detection limits
#' are described in the PDF made by [breakpointReport()].
#'
#' If the detector fails, a warning gives its error message and 0 rows are
#' returned: no change was looked for, which is not the same as no change
#' found.
#'
#' @param dates Date vector (monthly).
#' @param x Numeric series (`CPUE` is analysed on the log scale).
#' @param variable `"CPUE"`, `"mean_len"` or `"mean_hbf"`.
#' @param mean_len Mean length aligned to `dates`; sets the cohort timescale.
#' @param detector `"envcpt"` (default) or `"pelt"`.
#' @param detector_args List of extra arguments for the candidate generator.
#' @param deseason Remove the monthly climatology first. Default `TRUE`.
#' @param window Half-width (months) of the local fit. Default 72.
#' @param alpha Significance level of the change test. Default 0.1 (EnvCpt's
#'   own model choice is the main false-positive filter; see report).
#' @param abrupt_months `NULL` = cohort timescale from `mean_len`; a number =
#'   fixed threshold (months).
#' @param transient_tau_frac A pulse decaying with time constant <= this x
#'   T_c is labelled "transient". Default 0.5.
#' @param spatial_table [spatialMonthTable()] for this cluster, or `NULL` to
#'   skip the composition / relocation test.
#' @param spatial_window,spatial_alpha Window (months) and significance level
#'   of that test.
#' @param species Focal species, the one of `x` and `mean_len`. Default
#'   `"yft"`.
#' @param growth Growth parameters of the species, `c(Linf = , K = , t0 = )`.
#'   Default: those of [growthParams()]. Not used when `abrupt_months` is
#'   given.
#' @return Data frame, one row per significant change (0 rows if none).
#'   `cand_date` is the EnvCpt / PELT candidate the change was characterised
#'   around (used by [inspectBreakpoint()] to reproduce it).
#'
#' @examples
#' \dontrun{
#' mock <- mockLonglineData(breakpoints = TRUE)
#' mock$cluster <- match(mock$mock_strategy, unique(mock$mock_strategy))
#' mock$date    <- mock$ymd
#' ts  <- aggregateClusterTimeSeries(mock)
#' ts1 <- ts[ts$cluster == 1, ]
#' analyseBreakpoints(ts1$date, ts1$CPUE, "CPUE", ts1$mean_len)
#' }
#'
#' @family breakpoint analysis
#' @export
analyseBreakpoints <- function(dates, x, variable, mean_len,
								 detector = c("envcpt", "pelt"), detector_args = list(),
								 deseason = TRUE, window = 72, alpha = 0.1,
								 abrupt_months = NULL, transient_tau_frac = 0.5,
								 spatial_table = NULL, spatial_window = 12, spatial_alpha = 0.05,
								 species = "yft", growth = growthParams(species)) {
	detector <- match.arg(detector)
	if (is.null(abrupt_months)) growth <- .checkGrowth(growth)
	empty <- .bpEmpty()
	pr <- .bpPrepare(dates, x, variable, mean_len, deseason)
	if (length(pr$y) < 48) return(empty)
	t <- pr$t; y <- pr$y; ml <- pr$ml

	cand <- tryCatch(switch(detector,
		envcpt = do.call(.bpCandidatesEnvCpt, c(list(y = y), detector_args)),
		pelt   = do.call(.bpCandidatesPELT,   c(list(t = t, y = y), detector_args))),
		error = function(e) structure(integer(0), error = conditionMessage(e)))
	if (!length(cand)) {
		err <- attr(cand, "error")
		if (!is.null(err)) {
			attr(empty, "error") <- err
			warning(warningCondition(paste0("Detector '", detector, "' failed on ", variable,
											", series not analysed: ", err), class = "bpDetectorError"))
		}
		return(empty)
	}

	rows <- lapply(unique(t[cand]), function(ct)
		.bpCharacterise(t, y, ct, T_c = .bpTimescale(t, ml, ct, abrupt_months, growth), window = window))
	rows <- rows[!vapply(rows, is.null, logical(1))]
	if (!length(rows)) return(empty)
	ch <- do.call(rbind, rows)
	ch <- ch[ch$p_nominal < alpha, , drop = FALSE]
	if (nrow(ch) == 0) return(empty)
	ch <- .bpDedupe(ch)

	ch$cand_date  <- .bpIdxToDate(ch$cand_t)
	ch$start_date <- .bpIdxToDate(ch$s_hat)
	ch$end_date   <- .bpIdxToDate(ch$s_hat + ch$d_hat)
	ch$delta_rel  <- if (variable == "CPUE") expm1(ch$delta) else ch$delta / abs(ch$pre_level)
	ch$class <- .bpClassify(ch, transient_tau_frac)

	ch$comp_change <- ch$p_comp <- ch$reloc_km <- ch$p_reloc <- NA_real_
	ch$label <- ch$class
	if (!is.null(spatial_table)) {
		for (i in seq_len(nrow(ch))) {
			sp <- .bpSpatialTest(ch$s_hat[i], ch$d_hat[i], spatial_table, window = spatial_window)
			ch$comp_change[i] <- sp$comp_change; ch$p_comp[i]  <- sp$p_comp
			ch$reloc_km[i]    <- sp$reloc_km;    ch$p_reloc[i] <- sp$p_reloc
		}
		ch$label <- .bpSpatialLabel(ch$class, ch$p_comp, ch$p_reloc, spatial_alpha)
	}
	out <- ch[order(ch$s_hat), names(empty)]
	rownames(out) <- NULL
	out
}

#' Mark changes found at the same time in most clusters
#'
#' A change is "common" if, for the same variable, at least
#' `ceiling(min_share * n_clusters)` clusters (and at least 2) have a change
#' starting within `tol_months` of it. Such changes point to data or
#' reporting events (or a fleet appearing in every cluster) rather than to
#' the clustering. Changes labelled "switch" (membership change mirrored by
#' another cluster: rows moving between clusters) are never common and are
#' not counted: they change several clusters at once and would otherwise
#' pass as common (always, at K = 2). Unmirrored "composition" changes can
#' be common: the same membership change in most clusters at once is a
#' fleet-wide or data event, not a clustering problem.
#'
#' @param bp Output of [analyseClusterBreakpoints()] (columns `cluster`,
#'   `variable`, `start_date`).
#' @param n_clusters Number of clusters analysed.
#' @param tol_months Tolerance on start dates. Default 6.
#' @param min_share Share of clusters required. Default 0.75.
#' @return `bp` with a logical column `common`.
#'
#' @examples
#' bp <- data.frame(cluster = 1:3, variable = "CPUE", label = "unexplained",
#'                  start_date = as.Date(c("2000-01-15", "2000-03-15", "2010-01-15")))
#' flagCommonBreaks(bp, n_clusters = 3, min_share = 0.6)
#'
#' @family breakpoint analysis
#' @export
flagCommonBreaks <- function(bp, n_clusters, tol_months = 6, min_share = 0.75) {
	bp$common <- logical(nrow(bp))
	need <- max(2, ceiling(min_share * n_clusters))
	if (nrow(bp) == 0 || n_clusters < 2) return(bp)
	mi <- .bpMonthIdx(bp$start_date)
	eligible <- if (is.null(bp$label)) rep(TRUE, nrow(bp)) else bp$label != "switch"
	for (i in which(eligible)) {
		same <- eligible & bp$variable == bp$variable[i] & abs(mi - mi[i]) <= tol_months
		bp$common[i] <- length(unique(bp$cluster[same])) >= need
	}
	bp
}

## Rows per flag after minus before the change, in one cluster.
.bpFlagDelta <- function(tab, s, d, window) {
	ia <- tab$mi >= s - window & tab$mi < s
	ib <- tab$mi >= s + d & tab$mi < s + d + window
	colSums(tab$n[ib, , drop = FALSE]) - colSums(tab$n[ia, , drop = FALSE])
}

## Is a composition change in cluster `cl` (start month index s, duration d)
## mirrored by another cluster? Per flag, rows gained by `cl` and lost by the
## other cluster (and the reverse) count as moved (the smaller of the two).
## Mirror share = moved / total per-flag change in `cl` (0-1). Overall fleet
## growth or decline (same sign in both clusters) does not count.
## Returns list(share, cluster) for the best-matching other cluster.
.bpMirror <- function(tabs, cl, s, d, window = 12) {
	dc <- .bpFlagDelta(tabs[[cl]], s, d, window)
	tot <- sum(abs(dc))
	others <- setdiff(names(tabs), cl)
	if (!length(others) || tot == 0) return(list(share = NA_real_, cluster = NA))
	shares <- vapply(others, function(o) {
		d2 <- .bpFlagDelta(tabs[[o]], s, d, window)
		fl <- union(names(dc), names(d2))
		a <- stats::setNames(numeric(length(fl)), fl); b <- a
		a[names(dc)] <- dc; b[names(d2)] <- d2
		sum(pmin(pmax(a, 0), pmax(-b, 0)) + pmin(pmax(-a, 0), pmax(b, 0))) / tot
	}, numeric(1))
	list(share = max(shares), cluster = others[which.max(shares)], all = shares)
}

#' Breakpoint analysis for all clusters and variables
#'
#' @param ts Output of [aggregateClusterTimeSeries()] (`cluster`, `date`,
#'   `CPUE`, `mean_len`, `mean_hbf`).
#' @param df Row-level data (for the composition / relocation test), or
#'   `NULL` to skip it.
#' @param variables Variables to analyse.
#' @param group Fleet-unit column of `df`. Default `"flag"`.
#' @param hbf_abrupt_months Fixed timescale for `mean_hbf` (gear changes are
#'   not tied to cohort turnover). Default 12. `NULL` = cohort timescale.
#' @param common_tol_months,common_min_share Passed to [flagCommonBreaks()].
#' @param mirror_min Share of a composition change mirrored by another
#'   cluster (rows gained here lost there, or the reverse) above which it is
#'   relabelled "switch". Default 0.5.
#' @param spatial_window Months before / after for the composition,
#'   relocation and mirror tests. Default 12.
#' @param species Focal species, the one of the CPUE and `mean_len` of `ts`.
#'   Default: the species attached by [aggregateClusterTimeSeries()],
#'   otherwise `"yft"`.
#' @param growth Growth parameters of the species, `c(Linf = , K = , t0 = )`.
#'   Default: those of [growthParams()].
#' @param ... Passed to [analyseBreakpoints()].
#' @return Data frame with `cluster`, `variable`, the columns of
#'   [analyseBreakpoints()], `mirror_share`, `mirror_cluster` and `common`.
#'   If the detector failed on some series, a warning lists them and
#'   attribute `"failed"` holds them (`cluster`, `variable`, `error`).
#'
#' @examples
#' \dontrun{
#' mock <- mockLonglineData(breakpoints = TRUE)
#' mock$cluster <- match(mock$mock_strategy, unique(mock$mock_strategy))
#' mock$date    <- mock$ymd
#' ts  <- aggregateClusterTimeSeries(mock)
#' analyseClusterBreakpoints(ts, mock)
#' }
#'
#' @family breakpoint analysis
#' @export
analyseClusterBreakpoints <- function(ts, df = NULL, variables = c("CPUE", "mean_len", "mean_hbf"),
									  group = "flag", hbf_abrupt_months = 12,
									  common_tol_months = 6, common_min_share = 0.75,
									  mirror_min = 0.5, spatial_window = 12,
									  species = .speciesOf(NULL, ts), growth = growthParams(species), ...) {
	growth   <- .checkGrowth(growth)
	clusters <- sort(unique(ts$cluster))
	tabs <- if (is.null(df)) NULL else
		stats::setNames(lapply(clusters, function(cl) spatialMonthTable(df, cl, group = group)),
						as.character(clusters))
	rows <- list(); failed <- list()
	for (cl in clusters) {
		d <- ts[ts$cluster == cl, , drop = FALSE]
		tab <- if (is.null(tabs)) NULL else tabs[[as.character(cl)]]
		for (v in variables) {
			res <- withCallingHandlers(
				analyseBreakpoints(d$date, d[[v]], v, d$mean_len, spatial_table = tab,
								   spatial_window = spatial_window,
								   abrupt_months = if (v == "mean_hbf") hbf_abrupt_months else NULL,
								   species = species, growth = growth, ...),
				bpDetectorError = function(w) invokeRestart("muffleWarning"))
			if (!is.null(attr(res, "error")))
				failed[[length(failed) + 1]] <- data.frame(cluster = cl, variable = v, error = attr(res, "error"),
														   stringsAsFactors = FALSE)
			if (nrow(res)) rows[[length(rows) + 1]] <- cbind(cluster = cl, variable = v, res,
															 stringsAsFactors = FALSE)
		}
	}
	out <- if (length(rows)) do.call(rbind, rows) else
		cbind(data.frame(cluster = ts$cluster[0], variable = character()), .bpEmpty())

	out$mirror_share   <- rep(NA_real_, nrow(out))
	out$mirror_cluster <- rep(NA_character_, nrow(out))
	if (!is.null(tabs)) for (i in which(out$label == "composition")) {
		m <- .bpMirror(tabs, as.character(out$cluster[i]), .bpMonthIdx(out$start_date[i]), out$d_hat[i],
					   window = spatial_window)
		out$mirror_share[i]   <- m$share
		out$mirror_cluster[i] <- as.character(m$cluster)
		if (!is.na(m$share) && m$share >= mirror_min) out$label[i] <- "switch"
	}
	out <- flagCommonBreaks(out, length(clusters), common_tol_months, common_min_share)
	if (length(failed)) {
		failed <- do.call(rbind, failed)
		attr(out, "failed") <- failed
		warning("Breakpoint detector failed on ", nrow(failed), " of ", length(clusters) * length(variables),
				" series, not analysed: ", .bpFailedText(failed), call. = FALSE)
	}
	out
}

## Series on which the detector failed, with the error messages.
.bpFailedText <- function(failed)
	paste(sprintf("cluster %s %s (%s)", failed$cluster, failed$variable, failed$error), collapse = "; ")

#' Plot one series with the changes found by analyseBreakpoints()
#'
#' @param dates,x The series.
#' @param bp Rows of [analyseBreakpoints()] / [analyseClusterBreakpoints()]
#'   for this series (may be 0 rows).
#' @param y_lab Y-axis label.
#' @return A ggplot object.
#'
#' @examples
#' dates <- seq(as.Date("2000-01-15"), by = "month", length.out = 120)
#' bp <- data.frame(start_date = dates[60], end_date = dates[66], label = "gradual")
#' plotBreakpoints(dates, rnorm(120) + (1:120 > 60), bp, y_lab = "CPUE")
#'
#' @family breakpoint analysis
#' @export
plotBreakpoints <- function(dates, x, bp, y_lab = NULL) {
	cols <- .BP_COLS
	p <- ggplot2::ggplot(data.frame(date = dates, x = x), ggplot2::aes(date, x)) +
		ggplot2::geom_line(linewidth = 0.3)
	if (!is.null(bp) && nrow(bp) > 0) {
		bp$lab <- if ("common" %in% names(bp)) ifelse(bp$common, "common", bp$label) else bp$label
		bp$end_plot <- pmax(bp$end_date, bp$start_date + 20)
		p <- p +
			ggplot2::geom_rect(data = bp, ggplot2::aes(xmin = start_date, xmax = end_plot, ymin = -Inf, ymax = Inf,
													   fill = lab), alpha = 0.35, inherit.aes = FALSE) +
			ggplot2::geom_vline(data = bp, ggplot2::aes(xintercept = start_date, colour = lab), linewidth = 0.4) +
			ggplot2::scale_fill_manual(values = cols, name = NULL) +
			ggplot2::scale_colour_manual(values = cols, guide = "none")
	}
	p + ggplot2::labs(x = NULL, y = y_lab) + ggplot2::theme_bw()
}

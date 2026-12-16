utils::globalVariables(c("PC1", "PC2", "k", "gap", "sd", "pct", "x", "y",
						 "contrib", "varname", "col", "label"))

NULL


#' Select variables for PCA clustering from a scenario string
#'
#' Translates a scenario string into a character vector of column names to use
#' as PCA input. The scenario string is composed of tokens separated by `_`,
#' where each token maps to one or more column names. For example, `"yba_hbf"`
#' selects yellowfin, bigeye, and albacore fractions plus hooks between floats.
#' An unknown token is an error.
#'
#' @details Available tokens:
#' \describe{
#'   \item{Species fractions}{`yft`, `bet`, `alb`, `skj`, `oth`,
#'     `yba` (yft + bet + alb), `ybas` (yft + bet + alb + skj),
#'     `sp` (yft + bet + alb + oth)}
#'   \item{Length}{`len` (mean), `lens` (sd), `lenAll` (mean + sd)}
#'   \item{Gear}{`hbf` (mean hooks between floats), `hbfC` (categorised)}
#'   \item{Location}{`lat`, `latabs`, `lat7.5`, `lon`, `bat`, `batC`}
#'   \item{Time}{`month` (sine/cosine encoding), `qua` (quarter)}
#'   \item{Other}{`CPUE`, `flag`, `fleet`}
#' }
#'
#' # Adding variables
#' `tokens` adds tokens for other columns of the data, without changing the
#' package: a named list, each name being a new token and each value the
#' column(s) it stands for. The columns must be numeric or logical (`FALSE`
#' and `TRUE` count as 0 and 1); code categories as numbers first. Columns
#' named `<species>_fraction` are species fractions: they are computed from
#' `<species>_n` by [recalcSpeciesFractions()], so any species of the data can
#' be used.
#'
#' @param scenario Character string of underscore-separated tokens
#'   (e.g. `"yba_hbf"`, `"yft_lat_month"`).
#' @param tokens Optional named list of additional tokens, e.g.
#'   `list(soak = "soak_time", swo = "swo_fraction")`. Names are made of
#'   letters, digits and dots, and cannot replace a token of the package.
#'
#' @return A character vector of column names to extract from the data before
#'   scaling and PCA.
#'
#' @examples
#' selectScenario("yba_hbf")
#' selectScenario("yft_lat_month")
#' selectScenario("sp_hbf_lon_lat")
#' selectScenario("sp_hbf_soak", tokens = list(soak = "soak_time"))
#'
#' @family clustering utilities
#' @export
selectScenario <- function(scenario, tokens = NULL) {
	token_map <- c(.TOKENS, .checkTokens(tokens))
	components <- unlist(strsplit(scenario, "_"))
	unknown <- setdiff(components, names(token_map))
	if (length(unknown) > 0)
		stop("Unknown scenario token(s): ", paste(unknown, collapse = ", "),
			 ". Available: ", paste(names(token_map), collapse = ", "),
			 ". Other columns can be added with `tokens`, see ?selectScenario.")

	unique(unlist(token_map[components], use.names = FALSE))
}

## Tokens of the package
.TOKENS <- list(
	yft    = "yft_fraction",
	bet    = "bet_fraction",
	alb    = "alb_fraction",
	skj    = "skj_fraction",
	oth    = "oth_fraction",
	yba    = c("yft_fraction", "bet_fraction", "alb_fraction"),
	ybas   = c("yft_fraction", "bet_fraction", "alb_fraction", "skj_fraction"),
	sp     = c("yft_fraction", "bet_fraction", "alb_fraction", "oth_fraction"),
	len    = "mean_len",
	lens   = "sd_len",
	lenAll = c("mean_len", "sd_len"),
	hbf    = "mean_hbf",
	hbfC   = "hbf_cat",
	lat    = "latitude",
	latabs = "latAbs",
	lat7.5 = "lat7.5",
	lon    = "longitude",
	bat    = "bat",
	batC   = "bat_cat",
	month  = c("cosmonth", "sinmonth"),
	qua    = "quarter",
	CPUE   = "CPUE",
	flag   = "flag",
	fleet  = "fleet_cat")

.checkTokens <- function(tokens) {
	if (is.null(tokens) || !length(tokens)) return(list())
	tokens <- as.list(tokens)
	nm <- names(tokens)
	if (is.null(nm) || any(!nzchar(nm)) || anyDuplicated(nm) ||
		!all(vapply(tokens, function(x) is.character(x) && length(x) > 0 && !anyNA(x), logical(1))))
		stop("tokens must be a named list of column names, e.g. list(soak = \"soak_time\")")
	if (any(bad <- !grepl("^[A-Za-z0-9.]+$", nm)))
		stop("Token names are made of letters, digits and dots ('_' separates the tokens of a scenario): ",
			 paste(nm[bad], collapse = ", "))
	if (length(dup <- intersect(nm, names(.TOKENS))))
		stop("Token name(s) already used by the package: ", paste(dup, collapse = ", "))
	tokens
}

## Columns brought into a scenario by the user's tokens, except the species
## fractions (computed by recalcSpeciesFractions()).
.tokenCols <- function(scenario, tokens) {
	used <- .checkTokens(tokens)[unlist(strsplit(scenario, "_"))]
	cols <- unique(unlist(used, use.names = FALSE))
	cols[!grepl("_fraction$", cols)]
}


# Z-score scaling with zero-variance handling.
# If all values are identical, centres to zero instead of dividing by zero.
custom_scale <- function(x) {
	if (stats::var(x, na.rm = TRUE) == 0) {
		return(x - mean(x, na.rm = TRUE))
	} else {
		return(as.numeric(scale(x)))
	}
}


#' Scale variables prior to PCA
#'
#' Scales a dataframe of numeric variables using one of two methods. Z-score
#' is the default and most broadly appropriate. Arcsine square root is suited
#' to proportion data bounded in \[0, 1\].
#'
#' @param select_dat A numeric dataframe of variables to scale (typically the
#'   subset of columns returned by [selectScenario()]).
#' @param method Character; one of `"zscore"` (default) or `"arcsine"`.
#'   \describe{
#'     \item{`zscore`}{Subtracts mean and divides by SD per column. Zero-variance
#'       columns are centred only.}
#'     \item{`arcsine`}{Applies arcsine square root transformation. Appropriate
#'       for proportions in \[0, 1\].}
#'   }
#'
#' @return A dataframe of the same dimensions as `select_dat` with scaled values.
#'
#' @examples
#' df <- data.frame(yft_fraction = c(0.1, 0.5, 0.9),
#'                  bet_fraction = c(0.3, 0.2, 0.1))
#' pcaScale(df)
#' pcaScale(df, method = "arcsine")
#'
#' @family clustering utilities
#' @export
pcaScale <- function(select_dat, method = "zscore") {
	f <- switch(method,
				"zscore"  = custom_scale,
				"arcsine" = function(x) asin(sqrt(x)),
				stop("Unknown scaling method: '", method,
					 "'. Use 'zscore' or 'arcsine'."))
	select_dat <- as.data.frame(select_dat)
	bad <- !vapply(select_dat, is.numeric, logical(1))
	if (any(bad))
		stop("pcaScale() needs numeric columns; these are not: ",
			 paste(names(select_dat)[bad], collapse = ", "))

	scale_params <- if (method == "zscore") {
		data.frame(
			variable = names(select_dat),
			mean     = vapply(select_dat, mean, numeric(1), na.rm = TRUE),
			sd       = vapply(select_dat, function(x) {
				s <- stats::sd(x, na.rm = TRUE)
				if (is.na(s) || s == 0) 1 else s   # zero variance: centred only, as in custom_scale()
			}, numeric(1)),
			row.names = NULL
		)
	} else NULL   # arcsine has no linear params to save

	select_dat[] <- lapply(select_dat, f)
	attr(select_dat, "scale_params") <- scale_params
	select_dat
}


#' Apply saved z-score parameters to new data
#'
#' Scales the columns of `df` with the means and standard deviations stored
#' by [pcaScale()] (its `"scale_params"` attribute), rather than with the
#' data's own mean and sd. Use it to put rows that were not used to fit the
#' scaling (e.g. years outside the fit window, or a new data extraction) on
#' the same scale as the fit rows, before projecting them with
#' `predict(<prcomp>, newdata = )`.
#'
#' Zero-variance columns were stored by [pcaScale()] with `sd = 1`, so they
#' are centred only, as in the fit.
#'
#' @param df A dataframe containing every column named in
#'   `scale_params$variable`. Other columns are returned unchanged.
#' @param scale_params A dataframe with columns `variable`, `mean` and `sd`,
#'   typically `attr(pcaScale(...), "scale_params")`.
#'
#' @return `df` as a dataframe, with the `scale_params` columns scaled and
#'   `scale_params` attached as the `"scale_params"` attribute.
#'
#' @examples
#' fit <- data.frame(a = c(1, 2, 3), b = c(10, 20, 30))
#' sp  <- attr(pcaScale(fit), "scale_params")
#' applyScaleParams(data.frame(a = c(2, 5), b = c(20, 0)), sp)
#'
#' @family clustering utilities
#' @export
applyScaleParams <- function(df, scale_params) {
	if (is.null(scale_params) ||
		!all(c("variable", "mean", "sd") %in% names(scale_params)))
		stop("applyScaleParams(): scale_params needs columns variable, mean, ",
			 "sd (as returned by pcaScale(method = \"zscore\"))")
	df <- as.data.frame(df)
	missing_cols <- setdiff(scale_params$variable, names(df))
	if (length(missing_cols) > 0)
		stop("applyScaleParams(): missing column(s): ",
			 paste(missing_cols, collapse = ", "))
	for (i in seq_len(nrow(scale_params))) {
		v <- scale_params$variable[i]
		df[[v]] <- (df[[v]] - scale_params$mean[i]) / scale_params$sd[i]
	}
	attr(df, "scale_params") <- scale_params
	df
}


#' Run PCA and select components by variance threshold
#'
#' Runs PCA on pre-scaled data, retains the minimum number of principal
#' components needed to explain at least `variance_threshold` of total
#' variance, and optionally prints diagnostic plots.
#'
#' @param data_df A numeric dataframe of scaled variables (output of
#'   [pcaScale()]).
#' @param variance_threshold Numeric in (0, 1); retain enough PCs to explain
#'   at least this fraction of total variance. Default is 0.7.
#' @param print_it Logical; if `TRUE`, prints the scree plot, variable
#'   contribution plot, and PC1/PC2 scatter. Default is `TRUE`.
#' @param return_print Logical; if `TRUE`, returns the diagnostic plots as a
#'   list instead of the PCA result. Default is `FALSE`.
#'
#' @return If `return_print = FALSE` (default): a `prcomp` object with an
#'   additional element `no_var` giving the number of retained components
#'   (minimum 2).
#'
#'   If `return_print = TRUE`: a named list with elements `loadings`,
#'   `variances_plot`, `loading_plot`, and `scatter_plot`.
#'
#' @examples
#' \dontrun{
#' pca_res <- customPCA(pca_scaled, variance_threshold = 0.7, print_it = FALSE)
#' pca_scores <- pca_res$x[, 1:pca_res$no_var]
#' }
#'
#' @family clustering utilities
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline geom_text geom_segment geom_col geom_line geom_path scale_colour_identity coord_equal arrow unit labs theme_minimal
#' @export
customPCA <- function(data_df, variance_threshold = 0.7, print_it = TRUE,
					  return_print = FALSE) {
	pca_res    <- stats::prcomp(data_df, scale. = FALSE)
	pca_scores <- as.data.frame(pca_res$x)
	loadings   <- as.data.frame(pca_res$rotation)

	if (print_it) print(loadings)

	eigenvalues    <- (pca_res$sdev)^2
	variance_frac  <- eigenvalues / sum(eigenvalues)
	cumulative_var <- cumsum(variance_frac)
	no_pca         <- min(which(cumulative_var >= variance_threshold),
						  length(cumulative_var))
	pca_res$no_var <- max(no_pca, 2)

	## --- scree plot ---------------------------------------------------------
	scree <- data.frame(k = seq_along(variance_frac),
						pct = variance_frac * 100)
	p1 <- ggplot(scree, aes(x = factor(k), y = pct, group = 1)) +
		geom_col(fill = "steelblue") +
		geom_point() +
		geom_line() +
		geom_hline(yintercept = 0) +
		labs(title = "Scree plot", x = "Principal component",
			 y = "% of explained variance") +
		theme_minimal()

	## --- variable plot ------------------------------------------------------
	## Correlation circle. `contrib` is the eigenvalue-weighted contribution of
	## each variable to the PC1-PC2 plane.
	e12 <- eigenvalues[1] + eigenvalues[2]
	vars <- data.frame(
		varname = rownames(loadings),
		PC1     = loadings$PC1 * sqrt(eigenvalues[1]),
		PC2     = loadings$PC2 * sqrt(eigenvalues[2]),
		contrib = (loadings$PC1^2 * eigenvalues[1] +
				   	loadings$PC2^2 * eigenvalues[2]) / e12 * 100,
		stringsAsFactors = FALSE)
	## Colours interpolated with grDevices::colorRampPalette() and passed
	## through scale_colour_identity(), so no continuous colour scale is needed.
	pal <- grDevices::colorRampPalette(c("#00AFBB", "#E7B800", "#FC4E07"))(100)
	rng <- range(vars$contrib)
	idx <- if (diff(rng) > 0)
		as.integer(round((vars$contrib - rng[1]) / diff(rng) * 99)) + 1L
	else rep(50L, nrow(vars))
	vars$col   <- pal[idx]
	vars$label <- sprintf("%s (%.0f%%)", vars$varname, vars$contrib)

	circ <- data.frame(x = cos(seq(0, 2 * pi, length.out = 200)),
					   y = sin(seq(0, 2 * pi, length.out = 200)))
	p2 <- ggplot(vars, aes(x = PC1, y = PC2)) +
		geom_path(data = circ, aes(x = x, y = y),
				  colour = "grey70", inherit.aes = FALSE) +
		geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
		geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
		geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, colour = col),
					 arrow = arrow(length = unit(0.2, "cm"))) +
		geom_text(aes(label = label), vjust = -0.6, size = 3) +
		scale_colour_identity() +
		coord_equal() +
		labs(title = "Variables - PCA",
			 x = sprintf("Dim1 (%.1f%%)", variance_frac[1] * 100),
			 y = sprintf("Dim2 (%.1f%%)", variance_frac[2] * 100)) +
		theme_minimal()

	p3 <- ggplot(pca_scores, aes(x = PC1, y = PC2)) +
		geom_point() +
		geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
		geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
		geom_text(data = loadings, aes(label = rownames(loadings)),
				  vjust = -0.5, hjust = -0.5) +
		geom_segment(data = loadings,
					 aes(x = 0, y = 0, xend = PC1, yend = PC2),
					 arrow = arrow(length = unit(0.2, "cm")), color = "red") +
		labs(title = "PCA scatter plot",
			 x = "Principal Component 1",
			 y = "Principal Component 2") +
		theme_minimal()

	if (print_it) {
		print(p1)
		print(p2)
		print(p3)
	}

	if (return_print) {
		return(list(loadings       = loadings,
					variances_plot = p1,
					loading_plot   = p2,
					scatter_plot   = p3))
	} else {
		return(pca_res)
	}
}


#' Custom ggplot2 theme for fisheries plots
#'
#' A clean `theme_bw()`-based theme with sensible defaults: legend at the
#' bottom, wide legend keys, and blank facet strip backgrounds.
#'
#' @param text_size Numeric; base text size in points. Default is 11.
#'
#' @return A ggplot2 theme object.
#'
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point() +
#'   customTheme()
#'
#' @family plotting utilities
#' @importFrom ggplot2 theme_bw theme unit element_text element_blank
#' @export
customTheme <- function(text_size = 11) {
	theme_bw() +
		theme(
			legend.position    = "bottom",
			legend.key.width   = unit(2.3, "cm"),
			text               = element_text(size = text_size),
			strip.background   = element_blank()
		)
}


#' Run k-means clustering with gap statistic to determine optimal K
#'
#' Uses [cluster::clusGap()] with the Tibshirani 2001 SEmax criterion to select
#' the optimal number of clusters, then runs k-means with that K. Returns the
#' k-means result, the gap statistic table, and a diagnostic plot.
#'
#' @param data_df A numeric dataframe or matrix of PCA scores (rows =
#'   observations, columns = retained principal components).
#' @param max_k Integer; maximum number of clusters to evaluate. Default is 15.
#' @param random_set Integer; number of bootstrap samples for the gap
#'   statistic (`B` in [cluster::clusGap()]). Default is 100.
#' @param iter_max Integer; maximum iterations passed to [kmeans()]. Default
#'   is 10.
#' @param nstart Integer; number of random starts passed to [kmeans()].
#'   Default is 1.
#' @param d.power Numeric; power of the Euclidean distance used in the gap
#'   statistic computation. Default is 2 (squared Euclidean).
#' @param print_it Logical; if `TRUE`, prints the gap statistic plot. Default
#'   is `TRUE`.
#' @param ncores Integer; number of cores passed through to
#'   [fastClusGap()]'s `ncores` argument for the reference-dataset bootstrap
#'   (embarrassingly parallel via `parallel::mclapply()`). Default 1
#'   (serial). Unix-alikes only, on Windows, values > 1 warn and fall back
#'   to serial execution.
#'
#' @return A named list with three elements:
#' \describe{
#'   \item{`kmeans`}{A `kmeans` object fit at the optimal K.}
#'   \item{`gap_stat`}{A dataframe with columns `logW`, `E.logW`, `gap`, and
#'     `SE.sim` for k = 1 to `max_k`.}
#'   \item{`plot`}{A ggplot2 object showing the gap statistic vs K with error
#'     bars and a vertical line at the selected K.}
#' }
#'
#' @examples
#' \dontrun{
#' res <- customKmeans(pca_scores, max_k = 10, random_set = 50, print_it = FALSE)
#' res$kmeans$cluster  # cluster assignments
#' res$gap_stat        # gap statistic table
#' res$plot            # diagnostic plot
#' }
#'
#' @family clustering utilities
#' @importFrom cluster clusGap maxSE
#' @importFrom ggplot2 ggplot aes geom_point geom_errorbar geom_vline .data
#' @export
customKmeans <- function(data_df, max_k = 15, random_set = 100, iter_max = 10,
						 nstart = 1, d.power = 2, print_it = TRUE, ncores = 1) {

	## --- gap statistic: exact O(n), no dist() -------------------------------
	## The W_k identity holds only for squared Euclidean distance, so fall
	## back to cluster::clusGap() for any other d.power.
	if (d.power == 2) {
		Tab <- fastClusGap(data_df, K.max = max_k, B = random_set,
						   nstart = nstart, iter.max = iter_max,
						   ncores = ncores)
	} else {
		Tab <- cluster::clusGap(x = data_df, FUNcluster = stats::kmeans,
								K.max = max_k, B = random_set,
								d.power = d.power, nstart = nstart,
								iter.max = iter_max)$Tab
		attr(Tab, "k") <- seq_len(nrow(Tab))
	}

	## selectK(), NOT maxSE(): maxSE returns a POSITION in the vector, which
	## equals k only when the table starts at k = 1.
	nc <- selectK(Tab)


	plot_gap <- data.frame(k   = as.factor(attr(Tab, "k")),
						   gap = Tab[, "gap"],
						   sd  = Tab[, "SE.sim"])

	p1 <- ggplot(plot_gap, aes(x = .data$k, y = .data$gap)) +
		geom_point() +
		geom_errorbar(aes(ymin = .data$gap - .data$sd, ymax = .data$gap + .data$sd)) +
		geom_vline(xintercept = which(attr(Tab, "k") == nc)) +
		customTheme()

	if (print_it) print(p1)

	cat("Best K =", nc, "\n")
	if (nc == max_k) cat("Selected K is max K\n")

	kmeans_res <- stats::kmeans(data_df, centers = nc,
								iter.max = iter_max, nstart = nstart)

	return(list(
		kmeans   = kmeans_res,
		gap_stat = as.data.frame(Tab),
		plot     = p1
	))
}


#' Assign observations to the nearest cluster centroid
#'
#' For each row in `df`, computes the Euclidean distance to every centroid and
#' returns the index of the closest one. Used to apply cluster labels from a
#' training subset to the full dataset.
#'
#' @param df A dataframe of PCA scores (rows = observations). Column names
#'   must match those of `centroids`.
#' @param centroids A dataframe of cluster centroids (rows = clusters, columns
#'   = PCA dimensions), typically `as.data.frame(kmeans_res$centers)`.
#'
#' @return An integer vector of length `nrow(df)` giving the cluster index
#'   (1-based row of the nearest centroid) for each observation.
#'
#' @examples
#' \dontrun{
#' EC_clean$cluster <- assignClusters(as.data.frame(pca_full),
#'                                    as.data.frame(kmeans_full$centers))
#' }
#'
#' @family clustering utilities
#' @export
assignClusters <- function(df, centroids) {
	sub_df <- df[, names(centroids), drop = FALSE]
	apply(sub_df, 1, function(point) {
		which.min(apply(centroids, 1, function(cent) {
			sqrt(sum((point - cent)^2))
		}))
	})
}


#' Summarise key statistics per cluster
#'
#' Computes per-cluster summaries of catch, effort, CPUE, and optionally
#' length, hooks between floats, and latitude depending on which columns are
#' present. Always includes catch composition and date range.
#'
#' @param df A dataframe with at minimum columns `cluster`, `E`, `ymd` and the
#'   catch in number of the species, `<species>_n`. Optional columns `mean_len`, `mean_hbf`, and
#'   `latitude` are included in the summary when present.
#' @param species Focal species. Default `"yft"`.
#' @param total_species Species counted in the total catch. `NULL` (default)
#'   uses every `<species>_n` column of the data.
#'
#' @return A dataframe with one row per cluster containing:
#' \describe{
#'   \item{`CPUE_min`, `CPUE_max`}{Range of daily mean CPUE of the focal species
#'     (`<species>_n / E`).}
#'   \item{`len_min`, `len_max`}{Range of mean length (if `mean_len` present).}
#'   \item{`HBF_min`, `HBF_max`}{Range of mean HBF (if `mean_hbf` present).}
#'   \item{`lat_min`, `lat_max`}{Range of mean latitude (if `latitude` present).}
#'   \item{`ymd_min`, `ymd_max`}{Date range of observations in the cluster.}
#'   \item{`<species>_n`}{Total catch of the focal species.}
#'   \item{`total_n`}{Total catch of `total_species`.}
#'   \item{`<species>_catch`}{Percentage of the catch of the focal species taken
#'     in the cluster.}
#'   \item{`<species>_frac`}{Percentage of the focal species in the total catch
#'     of the cluster.}
#' }
#'
#' @examples
#' \dontrun{
#' cluster_summary <- summaryClusters(EC_clustered)
#' }
#'
#' @family clustering utilities
#' @export
summaryClusters <- function(df, species = "yft", total_species = NULL) {
	sp_n  <- .catchCol(df, .checkSpecies(species))
	tot_n <- if (is.null(total_species)) paste0(.speciesCodes(df), "_n") else
		vapply(total_species, function(s) .catchCol(df, s), character(1), USE.NAMES = FALSE)
	has_len <- "mean_len"  %in% names(df)
	has_hbf <- "mean_hbf"  %in% names(df)
	has_lat <- "latitude"  %in% names(df)

	## Group keys are built once; rowsum() does the per-(cluster, date) sums in
	## one pass, which keeps this fast on millions of rows.
	## reorder = FALSE keeps groups in order of first appearance, so the key
	## columns can be recovered with !duplicated() instead of a string split.
	key   <- paste(as.character(df$cluster), format(df$ymd), sep = "\r")
	first <- !duplicated(key)
	d_cluster <- df$cluster[first]      # keeps factor / integer class
	d_ymd     <- df$ymd[first]          # keeps Date class

	sums <- rowsum(as.matrix(df[, unique(c(sp_n, tot_n, "E"))]), group = key, reorder = FALSE)
	d_sp    <- sums[, sp_n]
	d_tot   <- rowSums(sums[, tot_n, drop = FALSE])
	d_CPUE  <- sums[, sp_n] / sums[, "E"]

	## Clusters in sorted order.
	lev <- sort(unique(d_cluster))
	g   <- factor(d_cluster, levels = lev)
	num <- function(x, f) vapply(split(x, g), f, numeric(1), USE.NAMES = FALSE)
	## split() keeps the Date class, so min/max return Dates; c() reassembles.
	dat <- function(x, f) do.call(c, lapply(split(x, g), f))

	result <- data.frame(
		cluster  = lev,
		CPUE_min = num(d_CPUE, min),
		CPUE_max = num(d_CPUE, max),
		ymd_min  = dat(d_ymd, min),
		ymd_max  = dat(d_ymd, max),
		sp_n     = num(d_sp, sum),
		total_n  = num(d_tot, sum),
		stringsAsFactors = FALSE)

	## Optional blocks: per-(cluster, date) mean, then range across dates.
	## Computed on the same `lev` ordering, so they are cbind-ed directly
	## rather than joined; match() guards the ordering regardless.
	range_by_cluster <- function(values) {
		m  <- rowsum(cbind(v = values, n = 1), group = key, reorder = FALSE)
		mu <- m[, "v"] / m[, "n"]
		gg <- factor(d_cluster, levels = lev)
		lo <- vapply(split(mu, gg), min, numeric(1))
		hi <- vapply(split(mu, gg), max, numeric(1))
		list(lo = lo[match(lev, names(lo))], hi = hi[match(lev, names(hi))])
	}

	if (has_len) {
		r <- range_by_cluster(df$mean_len)
		result$len_min <- unname(r$lo); result$len_max <- unname(r$hi)
	}
	if (has_hbf) {
		r <- range_by_cluster(df$mean_hbf)
		result$HBF_min <- unname(r$lo); result$HBF_max <- unname(r$hi)
	}
	if (has_lat) {
		## The per-date statistic is mean(quantile(latitude, c(0.01, 0.99))),
		## i.e. the midrange of the 1st and 99th percentiles, not a mean latitude.
		mid <- vapply(split(df$latitude, factor(key, levels = unique(key))),
					  function(v) mean(stats::quantile(v, c(0.01, 0.99))),
					  numeric(1))
		gg <- factor(d_cluster, levels = lev)
		lo <- vapply(split(mid, gg), min, numeric(1))
		hi <- vapply(split(mid, gg), max, numeric(1))
		result$lat_min <- unname(lo[match(lev, names(lo))])
		result$lat_max <- unname(hi[match(lev, names(hi))])
	}

	result[[paste0(species, "_catch")]] <- result$sp_n / sum(result$sp_n) * 100
	result[[paste0(species, "_frac")]]  <- result$sp_n / result$total_n * 100
	names(result)[names(result) == "sp_n"] <- sp_n
	result
}


## Score used by orderClusters() to rank the clusters: one value per cluster
## of `cl` (named by cluster, sorted). `by` from .orderBy(): <species>_w, total
## catch in weight; <species>_frac, sum(<species>_n) / sum(total_n).
.orderScore <- function(df, cl, by) {
	g <- factor(cl, levels = sort(unique(cl)))
	if (grepl("_frac$", by))
		vapply(split(df[[sub("_frac$", "_n", by)]], g), sum, numeric(1)) /
			vapply(split(df$total_n, g), sum, numeric(1))
	else vapply(split(df[[by]], g), sum, numeric(1), na.rm = TRUE)
}

## Ordering criterion with its species, e.g. "w" and "alb" -> "alb_w". The full
## form is accepted if it is the one of the species.
.orderBy <- function(by, species) {
	full <- paste0(species, "_", c("w", "frac"))
	if (length(by) == 1 && by %in% c("w", "frac")) return(paste0(species, "_", by))
	if (length(by) == 1 && by %in% full) return(by)
	stop("Ordering criterion must be \"w\" (catch in weight) or \"frac\" (fraction of the catch) of species '",
		 species, "', got '", paste(by, collapse = ", "), "'")
}


#' Reorder clusters by descending catch or fraction of a species
#'
#' Renumbers cluster labels so that cluster 1 ranks highest on the chosen
#' criterion for the focal species, cluster 2 second, and so on. Ensures consistent,
#' interpretable ordering across runs.
#'
#' @param df A dataframe with a `cluster` column, plus `<species>_w` when
#'   `by = "w"`, or `<species>_n` and `total_n` when `by = "frac"`.
#' @param by Ordering criterion, one of:
#'   \describe{
#'     \item{`"w"`}{(default) total catch of the species in weight,
#'       `sum(<species>_w)` (missing values ignored).}
#'     \item{`"frac"`}{fraction of the species in the cluster's catch in
#'       number, `sum(<species>_n) / sum(total_n)`.}
#'   }
#'   The full name (e.g. `"yft_w"`) is also accepted, for the focal species.
#' @param species Focal species. Default `"yft"`.
#'
#' @return The input dataframe with `cluster` replaced by a factor ordered
#'   by the chosen criterion, descending. The original labels, in their new
#'   order, are stored in `attr(, "old_ids")`: new label `i` is old label
#'   `old_ids[i]`.
#'
#' @examples
#' df <- data.frame(cluster = c(1, 1, 2, 3),
#'                  yft_n = c(10, 5, 40, 2), total_n = c(20, 20, 50, 10),
#'                  yft_w = c(1, 1, 3, 9))
#' attr(orderClusters(df), "old_ids")                # by yellowfin weight
#' attr(orderClusters(df, by = "frac"), "old_ids")   # by yellowfin fraction
#'
#' @family clustering utilities
#' @export
orderClusters <- function(df, by = "w", species = "yft") {
	by   <- .orderBy(by, .checkSpecies(species))
	need <- c("cluster", if (grepl("_frac$", by)) c(sub("_frac$", "_n", by), "total_n") else by)
	missing_cols <- setdiff(need, names(df))
	if (length(missing_cols) > 0)
		stop("orderClusters(by = \"", by, "\"): missing column(s): ",
			 paste(missing_cols, collapse = ", "))

	lev   <- sort(unique(df$cluster))
	score <- .orderScore(df, df$cluster, by)
	## order() is stable: ties keep their original order
	old_ids <- lev[order(score, decreasing = TRUE)]
	new_ids <- seq_along(old_ids)
	df$cluster <- factor(new_ids[match(df$cluster, old_ids)], levels = new_ids)
	attr(df, "old_ids") <- old_ids
	df
}

#' Number of PCA components to retain from species count in a scenario
#'
#' Resolves `scenario` via [selectScenario()] and counts how many of the
#' resulting columns are species fractions (`<species>_fraction`). Returns
#' that count minus one, floored at `min_components`.
#'
#' @param scenario Character string, as passed to [selectScenario()].
#' @param min_components Integer; minimum value returned regardless of the
#'   species count. Default 2.
#' @param tokens Additional tokens, as in [selectScenario()].
#'
#' @return Integer number of components to retain.
#'
#' @examples
#' nSpeciesComponents("yba_lat")   # 3 species -> 2
#' nSpeciesComponents("sp_hbf")    # 4 species -> 3
#'
#' @family clustering utilities
#' @export
nSpeciesComponents <- function(scenario, min_components = 2, tokens = NULL) {
	n_species <- length(grep("_fraction$", selectScenario(scenario, tokens)))
	n_out     <- n_species - 1L
	if (n_out < min_components) {
		message("nSpeciesComponents(): n_species - 1 = ", n_out,
				" is below min_components = ", min_components,
				"; using ", min_components, " instead.")
		n_out <- min_components
	}
	n_out
}

#' Recompute species fractions scoped to the species used in a scenario
#'
#' Overwrites `total_n` and the relevant `*_fraction` columns so that,
#' within each row, the fractions of the species present in `scenario` sum
#' to 1. Species not referenced by `scenario` are left untouched.
#'
#' When `scenario` contains the `sp` token (and skj is not selected
#' explicitly), skipjack catch is counted as "other":
#' `oth_fraction = (oth_n + skj_n) / total_n` and `total_n` includes `skj_n`.
#' The `oth_n`, `skj_n` and `skj_fraction` columns are not modified.
#'
#' Any species of the data can be used with `tokens`. A species that is also
#' counted in `oth_n` must be removed from it first, otherwise its catch counts
#' twice in scenarios that use both.
#'
#' @param df A dataframe with the count column `<species>_n` of each species of
#'   the scenario (and `skj_n` for `sp`).
#' @param scenario Character string, as passed to [selectScenario()].
#' @param tokens Additional tokens, as in [selectScenario()].
#'
#' @return `df` with `total_n` and the scenario's `*_fraction` columns
#'   recomputed.
#'
#' @examples
#' df <- data.frame(yft_n = 2, bet_n = 1, alb_n = 1, skj_n = 4, oth_n = 2)
#' recalcSpeciesFractions(df, "yft_bet")
#' recalcSpeciesFractions(df, "sp")   # skipjack counted with the others
#' df$swo_n <- 2
#' recalcSpeciesFractions(df, "yba_swo", tokens = list(swo = "swo_fraction"))
#'
#' @family clustering utilities
#' @export
recalcSpeciesFractions <- function(df, scenario, tokens = NULL) {
	frac_cols <- grep("_fraction$", selectScenario(scenario, tokens), value = TRUE)
	if (length(frac_cols) == 0) {
		message("recalcSpeciesFractions(): no species tokens in scenario '",
				scenario, "'; leaving fractions and total_n unchanged.")
		return(df)
	}
	n_cols <- sub("_fraction$", "_n", frac_cols)

	## sp scenarios: fold skj into oth for the fraction only.
	fold_skj <- "sp" %in% strsplit(scenario, "_", fixed = TRUE)[[1]] && !("skj_fraction" %in% frac_cols)

	need_n    <- if (fold_skj) c(n_cols, "skj_n") else n_cols
	missing_n <- setdiff(need_n, names(df))
	if (length(missing_n) > 0)
		stop("recalcSpeciesFractions(): missing count column(s): ",
			 paste(missing_n, collapse = ", "))

	counts <- df[, n_cols, drop = FALSE]
	if (fold_skj) counts$oth_n <- counts$oth_n + df$skj_n

	df$total_n <- rowSums(counts)
	for (i in seq_along(frac_cols)) {
		df[[frac_cols[i]]] <- ifelse(df$total_n > 0,
									 counts[[n_cols[i]]] / df$total_n, 0)
	}
	df
}

## R/clusterTables.R -- tables describing the clusters: size, catch
## composition and range of each cluster, and fleets fishing in it.


#' Description of each cluster
#'
#' One row per cluster: number of rows, effort, catch, years, share of each
#' species in the catch, and the quartiles of hooks between floats (HBF),
#' length and latitude. Species are found from the columns named
#' `<species>_n` (catch in number), whatever the species of the clustering
#' scenario. Columns missing from the data are left out.
#'
#' @param data A data frame with the column `E` (effort), and optionally
#'   `<species>_n`, `ymd`, `mean_hbf`, `mean_len` and `latitude`. Only rows
#'   with `hbf_outlier == "valid"` count for HBF, when that column exists, and
#'   rows with `len_source == "imputed"` do not count for length.
#' @param cluster Cluster label of each row of `data`.
#'
#' @return A data frame, one row per cluster: `cluster`, `rows`, `rows_pct`,
#'   `effort`, `effort_pct`, `catch_n` (all species), `year_min`,
#'   `year_max`, one `<species>_pct` per species (percentage of `catch_n`),
#'   and `<variable>_q25`, `_median` and `_q75` for `hbf`, `len` and `lat`.
#'
#' @examples
#' mock <- mockLonglineData()
#' clusterTable(mock, match(mock$mock_strategy, unique(mock$mock_strategy)))
#'
#' @family cluster tables
#' @export
clusterTable <- function(data, cluster) {
	.checkMapData(data, cluster, "E")
	sp  <- .speciesCodes(data)
	lev <- sort(unique(cluster[!is.na(cluster)]))
	if ("mean_hbf" %in% names(data) && "hbf_outlier" %in% names(data))
		data$mean_hbf[!data$hbf_outlier %in% "valid"] <- NA
	if ("mean_len" %in% names(data) && "len_source" %in% names(data))
		data$mean_len[data$len_source %in% "imputed"] <- NA

	out <- do.call(rbind, lapply(lev, function(cl) {
		d   <- data[cluster %in% cl, , drop = FALSE]
		row <- data.frame(cluster = cl, rows = nrow(d), rows_pct = 100 * nrow(d) / sum(!is.na(cluster)),
						  effort = sum(d$E, na.rm = TRUE))
		n <- vapply(sp, function(s) sum(d[[paste0(s, "_n")]], na.rm = TRUE), numeric(1))
		row$catch_n <- if (length(sp)) sum(n) else NA_real_
		if ("ymd" %in% names(d)) {
			yr <- as.integer(format(d$ymd, "%Y"))
			row$year_min <- min(yr); row$year_max <- max(yr)
		}
		for (s in sp) row[[paste0(s, "_pct")]] <- if (sum(n) > 0) 100 * n[[s]] / sum(n) else NA_real_
		for (v in intersect(c("mean_hbf", "mean_len", "latitude"), names(d))) {
			q <- stats::quantile(d[[v]], c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
			nm <- c(mean_hbf = "hbf", mean_len = "len", latitude = "lat")[[v]]
			row[paste0(nm, c("_q25", "_median", "_q75"))] <- as.list(q)
		}
		row
	}))
	effort_pct <- 100 * out$effort / sum(out$effort)
	i <- match("effort", names(out))
	cbind(out[seq_len(i)], effort_pct = effort_pct, out[-seq_len(i)])
}


#' Fleets of each cluster
#'
#' Share of each cluster that comes from each flag (or any other grouping
#' column), in effort or in number of rows.
#'
#' @param data A data frame with the grouping column and the `weight`
#'   column.
#' @param cluster Cluster label of each row of `data`.
#' @param group Grouping column. Default `"flag"`.
#' @param weight Column summed per group and cluster (default `"E"`,
#'   effort), or `NULL` to count rows.
#' @param top_n Groups listed, by decreasing total; the others are summed
#'   in a row `"other"`. `Inf` lists them all.
#'
#' @return A data frame, one row per group: the group, one column per
#'   cluster (percentage of the cluster's total, so each column sums to 100)
#'   and `all` (percentage of the total of all clusters).
#'
#' @examples
#' mock <- mockLonglineData()
#' clusterGroupTable(mock, match(mock$mock_strategy, unique(mock$mock_strategy)), top_n = 5)
#'
#' @family cluster tables
#' @export
clusterGroupTable <- function(data, cluster, group = "flag", weight = "E", top_n = Inf) {
	.checkMapData(data, cluster, c(group, weight))
	w <- if (is.null(weight)) rep(1, nrow(data)) else data[[weight]]
	g <- as.character(data[[group]])
	g[is.na(g)] <- "missing"
	ok  <- !is.na(cluster) & !is.na(w)
	tot <- sort(tapply(w[ok], g[ok], sum), decreasing = TRUE)
	if (length(tot) > top_n) {
		keep <- names(tot)[seq_len(top_n)]
		g[!g %in% keep] <- "other"
		lev <- c(keep, "other")
	} else lev <- names(tot)
	tab <- tapply(w[ok], list(factor(g[ok], levels = lev), cluster[ok]), sum)
	tab[is.na(tab)] <- 0
	pct <- 100 * sweep(tab, 2, colSums(tab), "/")
	out <- data.frame(lev, pct, all = 100 * rowSums(tab) / sum(tab), check.names = FALSE,
					  row.names = NULL, stringsAsFactors = FALSE)
	names(out)[1] <- group
	out
}

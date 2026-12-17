## R/diagnostics.R -- building blocks of the clustering diagnostics report.
##
## Every function works from the diagnostics object of runClustering()
## (cluster_diagnostics.RDS) and the processed dataset used to fit it. Computation and plotting are separate: compute functions return data
## frames, plot functions return ggplot objects (or draw with base graphics
## for plotGapSet()), and nothing is printed or written to disk.
## clusterReport() assembles them into a PDF.

utils::globalVariables(c("cluster", "variable", "value", "metric", "m"))


# ---- internal helpers ------------------------------------------------------

## Diagnostics given as a list or as the path to the saved RDS.
.asDiagnostics <- function(diagnostics) {
	if (is.character(diagnostics)) {
		if (length(diagnostics) != 1 || !file.exists(diagnostics))
			stop("diagnostics: no file at '", diagnostics, "'")
		diagnostics <- readRDS(diagnostics)
	}
	need <- c("pca_select", "n_components", "scale_params", "pca_res",
			  "kmeans_full", "cluster_k")
	miss <- setdiff(need, names(diagnostics))
	if (length(miss))
		stop("diagnostics is missing element(s): ", paste(miss, collapse = ", "),
			 ". Rerun runClustering().")
	diagnostics$cluster_reorder <- .normaliseReorder(diagnostics$cluster_reorder,
													 names(diagnostics$kmeans_full))
	diagnostics
}

## cluster_reorder as a named list keyed by K, each a data.frame(old, new).
## Some older files store it as one data.frame(old, new) whose extra columns
## hold the per-K tables (e.g. a column "7" with data.frame(old, new)): those
## are converted. NULL stays NULL (no ordering saved).
.normaliseReorder <- function(ro, ks) {
	if (is.null(ro) || !is.data.frame(ro)) return(ro)
	out <- list()
	for (k in ks) {
		if (is.data.frame(ro[[k]])) {
			out[[k]] <- as.data.frame(ro[[k]])[, c("old", "new")]
		} else if (all(c("old", "new") %in% names(ro)) && nrow(ro) == as.integer(k)) {
			out[[k]] <- data.frame(old = ro$old, new = ro$new)
		}
	}
	out
}

## Checks the old -> new table of one K: one row per cluster, `old` without
## duplicates, `new` = 1..K.
.checkReorder <- function(ro, k) {
	if (is.null(ro))
		stop("No cluster_reorder for K = ", k, " in diagnostics: rerun the clustering ",
			 "or use reorder = FALSE.")
	if (!is.data.frame(ro) || !all(c("old", "new") %in% names(ro)) ||
		nrow(ro) != as.integer(k) || anyDuplicated(ro$old) ||
		!identical(sort(as.integer(ro$new)), seq_len(as.integer(k))))
		stop("cluster_reorder for K = ", k, " is malformed: expected data.frame(old, new) ",
			 "with ", k, " rows and new = 1..", k, ".")
	ro
}

## Nearest centre by squared Euclidean distance, vectorised. Same result as
## assignClusters() but fast enough for the full dataset.
.nearestCenter <- function(X, centers) {
	X  <- as.matrix(X)
	C  <- as.matrix(centers)[, colnames(X), drop = FALSE]
	d2 <- outer(rowSums(X^2), rowSums(C^2), "+") - 2 * X %*% t(C)
	max.col(-d2, ties.method = "first")
}

## Evaluate `expr` with a fixed seed, then restore the caller's RNG state.
.withSeed <- function(seed, expr) {
	if (is.null(seed)) return(expr)
	old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
		get(".Random.seed", envir = globalenv()) else NULL
	on.exit({
		if (is.null(old)) {
			if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
				rm(".Random.seed", envir = globalenv())
		} else assign(".Random.seed", old, envir = globalenv())
	})
	set.seed(seed)
	expr
}


# ---- rows, labels and scores ---------------------------------------------

#' Rows of the fit window
#'
#' Positions of the rows of `data` whose year falls inside the fit window
#' used to fit the scaling, the PCA and kmeans (`diagnostics$fit_years`).
#' Diagnostics files saved before `fit_years` existed were fitted on 1990
#' onwards, which is used as the default.
#'
#' @param diagnostics The diagnostics list returned by [runClustering()],
#'   or the path to the `cluster_diagnostics.RDS` file it saved.
#' @param data The processed dataset used for the clustering (same rows, same
#'   order), with a `Date` column `ymd`.
#'
#' @return Integer vector of row positions in `data`.
#'
#' @examples
#' mock <- mockLonglineData()
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5, verbose = FALSE)
#' dat  <- clusterData(diag, mock)
#' range(dat$ymd[fitRows(diag, dat)])
#'
#' @family diagnostics
#' @export
fitRows <- function(diagnostics, data) {
	diagnostics <- .asDiagnostics(diagnostics)
	if (!"ymd" %in% names(data)) stop("fitRows(): data needs a column 'ymd'")
	fy  <- if (is.null(diagnostics$fit_years)) c(1990, Inf) else diagnostics$fit_years
	yrs <- as.integer(format(data$ymd, "%Y"))
	which(yrs >= fy[1] & yrs <= fy[2])
}


#' Cluster labels for one K
#'
#' Returns ordered cluster labels for a given K, using the ordering saved in
#' the diagnostics (`diagnostics$cluster_reorder`), i.e. the labels used in
#' the reports. The ordering is computed once, when clustering, and only read
#' here.
#'
#' Without `raw`, the labels are those of the rows of the clustered dataset
#' (`cluster_k<K>` columns of the diagnostics). With `raw`, the given raw
#' kmeans labels are converted instead, e.g. those of another dataset assigned
#' to the saved centroids with [assignClusters()].
#'
#' @inheritParams fitRows
#' @param k Number of clusters (one of `names(diagnostics$kmeans_full)`).
#' @param reorder Logical; use the ordered labels (`TRUE`, default) or the
#'   raw kmeans labels.
#' @param raw Optional integer vector of raw kmeans labels (positions of the
#'   centroids in `diagnostics$kmeans_full[[k]]$centers`) to convert. `NULL`
#'   (default) uses the clustered dataset. `NA` values stay `NA`.
#'
#' @return Integer vector, one label per row of the clustered dataset, or per
#'   element of `raw`.
#'
#' @examples
#' mock <- mockLonglineData()
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5, verbose = FALSE)
#' dat  <- clusterData(diag, mock)
#' k    <- names(diag$kmeans_full)[1]
#' table(clusterLabels(diag, k), dat$mock_strategy)
#'
#' @family diagnostics
#' @export
clusterLabels <- function(diagnostics, k, reorder = TRUE, raw = NULL) {
	diagnostics <- .asDiagnostics(diagnostics)
	k <- as.character(k)
	if (!k %in% names(diagnostics$kmeans_full))
		stop("No K = ", k, " in diagnostics; available K: ",
			 paste(names(diagnostics$kmeans_full), collapse = ", "))
	from_data <- is.null(raw)
	if (from_data) {
		col <- paste0("cluster_k", k)
		if (!col %in% names(diagnostics$cluster_k))
			stop("No ", col, " in diagnostics$cluster_k.")
		raw <- diagnostics$cluster_k[[col]]
	}
	raw <- as.integer(raw)
	if (!reorder) return(raw)
	ro  <- .checkReorder(diagnostics$cluster_reorder[[k]], k)
	bad <- setdiff(stats::na.omit(unique(raw)), ro$old)
	if (length(bad))
		stop("raw label(s) ", paste(sort(bad), collapse = ", "),
			 " not in cluster_reorder for K = ", k, " (expected 1..", k, ").")
	if (from_data && !setequal(ro$old, unique(raw)))
		stop("cluster_reorder for K = ", k, " does not match the cluster_k", k, " labels.")
	as.integer(ro$new[match(raw, ro$old)])
}


#' Project the data on the saved PCA
#'
#' Scales the clustering variables with the saved `scale_params` (fit-window
#' means and sds, not the data's own) and projects every row on the saved
#' PCA. The scores are then checked against the saved cluster assignments:
#' assigning each row to the nearest saved centroid must give back
#' `cluster_k<K>` for every K. A mismatch means `data` is not the dataset the
#' clustering was fitted on (other rows, other order or other processing).
#'
#' @inheritParams fitRows
#'
#' @return A matrix of PC scores (one row per row of `data`, the
#'   `diagnostics$n_components` retained PCs).
#'
#' @examples
#' mock <- mockLonglineData()
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5, verbose = FALSE)
#' dat  <- clusterData(diag, mock)
#' head(pcaScores(diag, dat))
#'
#' @family diagnostics
#' @export
pcaScores <- function(diagnostics, data) {
	diagnostics <- .asDiagnostics(diagnostics)
	if (nrow(data) != nrow(diagnostics$cluster_k))
		stop("data has ", nrow(data), " rows; the clustering had ",
			 nrow(diagnostics$cluster_k), ". Use the same processed dataset.")
	miss <- setdiff(diagnostics$pca_select, names(data))
	if (length(miss)) stop("data is missing clustering variable(s): ",
						   paste(miss, collapse = ", "))

	scaled <- applyScaleParams(data[, diagnostics$pca_select, drop = FALSE],
							   diagnostics$scale_params)
	scores <- stats::predict(diagnostics$pca_res, newdata = scaled)[,
		seq_len(diagnostics$n_components), drop = FALSE]

	for (kk in names(diagnostics$kmeans_full)) {
		mis <- mean(.nearestCenter(scores, diagnostics$kmeans_full[[kk]]$centers) !=
					diagnostics$cluster_k[[paste0("cluster_k", kk)]])
		if (mis > 0)
			warning("K = ", kk, ": the projected scores assign ", round(100 * mis, 3),
					"% of rows to another cluster than saved: data probably differs ",
					"from the dataset the clustering was fitted on.")
	}
	scores
}


# ---- PCA ------------------------------------------------------------------

#' PCA diagnostic plots
#'
#' Scree plot, correlation circle and score scatter of a fitted PCA, as in
#' [customPCA()] but from a saved PCA (`diagnostics$pca_res`), without
#' refitting it.
#'
#' @param pca_res A `prcomp` object, e.g. `diagnostics$pca_res`.
#' @param scores Optional matrix of scores with columns `PC1` and `PC2`, e.g.
#'   from [pcaScores()]. `NULL` (default) skips the scatter plot.
#' @param max_points Maximum number of points drawn in the scatter plot; a
#'   random subset is drawn above that, to keep PDF files small. `Inf` draws
#'   them all.
#' @param seed Seed of the random subset (the caller's RNG state is
#'   restored).
#'
#' @return A named list of ggplot objects: `scree`, `loadings` and, if
#'   `scores` is given, `scatter`.
#'
#' @examples
#' mock <- mockLonglineData()
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5, verbose = FALSE)
#' dat  <- clusterData(diag, mock)
#' p <- plotPCA(diag$pca_res, pcaScores(diag, dat))
#' p$loadings
#' p$scatter
#'
#' @family diagnostics
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline geom_text geom_segment geom_col geom_line geom_path scale_colour_identity coord_equal arrow unit labs theme_minimal
#' @export
plotPCA <- function(pca_res, scores = NULL, max_points = 1e4, seed = 1) {
	loadings      <- as.data.frame(pca_res$rotation)
	eigenvalues   <- pca_res$sdev^2
	variance_frac <- eigenvalues / sum(eigenvalues)

	scree <- data.frame(k = seq_along(variance_frac), pct = variance_frac * 100)
	p_scree <- ggplot(scree, aes(x = factor(k), y = pct, group = 1)) +
		geom_col(fill = "steelblue") +
		geom_point() +
		geom_line() +
		geom_hline(yintercept = 0) +
		labs(title = "Scree plot", x = "Principal component",
			 y = "% of explained variance") +
		theme_minimal()

	## Correlation circle; contrib = eigenvalue-weighted contribution of each
	## variable to the PC1-PC2 plane. Colours interpolated by hand and passed
	## through scale_colour_identity(), as in customPCA().
	e12  <- eigenvalues[1] + eigenvalues[2]
	vars <- data.frame(
		varname = rownames(loadings),
		PC1     = loadings$PC1 * sqrt(eigenvalues[1]),
		PC2     = loadings$PC2 * sqrt(eigenvalues[2]),
		contrib = (loadings$PC1^2 * eigenvalues[1] + loadings$PC2^2 * eigenvalues[2]) / e12 * 100,
		stringsAsFactors = FALSE)
	pal <- grDevices::colorRampPalette(c("#00AFBB", "#E7B800", "#FC4E07"))(100)
	rng <- range(vars$contrib)
	idx <- if (diff(rng) > 0)
		as.integer(round((vars$contrib - rng[1]) / diff(rng) * 99)) + 1L
	else rep(50L, nrow(vars))
	vars$col   <- pal[idx]
	vars$label <- sprintf("%s (%.0f%%)", vars$varname, vars$contrib)

	circ <- data.frame(x = cos(seq(0, 2 * pi, length.out = 200)),
					   y = sin(seq(0, 2 * pi, length.out = 200)))
	p_load <- ggplot(vars, aes(x = PC1, y = PC2)) +
		geom_path(data = circ, aes(x = x, y = y), colour = "grey70", inherit.aes = FALSE) +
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

	out <- list(scree = p_scree, loadings = p_load)

	if (!is.null(scores)) {
		if (!all(c("PC1", "PC2") %in% colnames(scores)))
			stop("plotPCA(): scores needs columns PC1 and PC2")
		sc <- as.data.frame(scores[, c("PC1", "PC2"), drop = FALSE])
		n_drawn <- nrow(sc)
		if (nrow(sc) > max_points) {
			sc <- sc[.withSeed(seed, sample.int(nrow(sc), max_points)), , drop = FALSE]
			n_drawn <- max_points
		}
		out$scatter <- ggplot(sc, aes(x = PC1, y = PC2)) +
			geom_point(alpha = if (n_drawn > 2000) 0.3 else 1) +
			geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
			geom_vline(xintercept = 0, linetype = "dashed", color = "gray") +
			geom_text(data = loadings, aes(label = rownames(loadings)),
					  vjust = -0.5, hjust = -0.5) +
			geom_segment(data = loadings, aes(x = 0, y = 0, xend = PC1, yend = PC2),
						 arrow = arrow(length = unit(0.2, "cm")), color = "red") +
			labs(title = "PCA scatter plot",
				 subtitle = if (n_drawn < nrow(scores))
				 	sprintf("%d of %d rows drawn at random", n_drawn, nrow(scores)),
				 x = "Principal Component 1", y = "Principal Component 2") +
			theme_minimal()
	}
	out
}


# ---- variable importance ----------------------------------------------------

#' Subsamples of the replicate samples
#'
#' Draws, without replacement, `size` positions from each element of
#' `sample_indices` (the replicate samples of the gap statistic,
#' `diagnostics$sample_indices`, which are positions in the fit-window rows).
#' Used to run costly diagnostics (random forests, distance matrices) on
#' smaller samples.
#'
#' @param sample_indices List of integer vectors, e.g.
#'   `diagnostics$sample_indices`.
#' @param size Number of positions drawn from each element; capped at the
#'   element's length.
#' @param seed Seed (the caller's RNG state is restored). `NULL` uses the
#'   current RNG state.
#'
#' @return A list of integer vectors, same length as `sample_indices`.
#'
#' @examples
#' lengths(subsampleReplicates(list(1:10, 1:200), size = 50, seed = 1))
#'
#' @family diagnostics
#' @export
subsampleReplicates <- function(sample_indices, size = 3000, seed = NULL) {
	.withSeed(seed, lapply(sample_indices, function(s)
		s[sample.int(length(s), min(size, length(s)))]))
}


#' Variable importance of each cluster
#'
#' For each cluster, a one-vs-rest random forest (cluster against all other
#' clusters) is fitted on each sample of rows, and the importance of each
#' variable is averaged over the samples. Requires the `randomForest`
#' package.
#'
#' Three metrics are returned:
#' \describe{
#'   \item{`MeanDecreaseAccuracy`}{drop in out-of-bag accuracy over all rows
#'     when the variable is permuted.}
#'   \item{`MeanDecreaseAccuracyCluster`}{same, among the rows of the cluster
#'     only, so not capped by the cluster's share of the rows.}
#'   \item{`MeanDecreaseGini`}{total decrease in node impurity.}
#' }
#'
#' @param data A dataframe with the clustering variables.
#' @param variables Names of the variables (e.g. `diagnostics$pca_select`).
#' @param cluster Cluster label of each row of `data`.
#' @param samples List of integer vectors, positions in `data` of the rows of
#'   each sample, e.g. from [subsampleReplicates()]. `NULL` uses all rows
#'   once.
#' @param seed Seed of the random forests (the caller's RNG state is
#'   restored). `NULL` uses the current RNG state.
#' @param ... Passed to [randomForest::randomForest()], e.g. `ntree`.
#'
#' @return A dataframe with columns `cluster`, `variable`, `metric`, `m`
#'   (mean over samples) and `s` (sd over samples; `NA` with one sample).
#'
#' @examples
#' if (requireNamespace("randomForest", quietly = TRUE)) {
#'   mock <- recalcSpeciesFractions(mockLonglineData(), "sp")
#'   vi <- varImportance(mock, selectScenario("sp_latabs"), mock$mock_strategy,
#'                       samples = list(1:500), seed = 1, ntree = 50)
#'   head(vi)
#' }
#'
#' @family diagnostics
#' @export
varImportance <- function(data, variables, cluster, samples = NULL, seed = NULL, ...) {
	if (!requireNamespace("randomForest", quietly = TRUE))
		stop("varImportance() needs the 'randomForest' package.")
	if (length(cluster) != nrow(data))
		stop("cluster has ", length(cluster), " values; data has ", nrow(data), " rows")
	miss <- setdiff(variables, names(data))
	if (length(miss)) stop("data is missing variable(s): ", paste(miss, collapse = ", "))
	if (is.null(samples)) samples <- list(seq_len(nrow(data)))

	x  <- as.data.frame(data)[, variables, drop = FALSE]
	cl <- sort(unique(cluster))
	if (length(cl) < 2) stop("varImportance() needs at least 2 clusters")

	res <- .withSeed(seed, do.call(rbind, lapply(cl, function(c) {
		y <- factor(ifelse(cluster == c, "1", "0"), levels = c("0", "1"))
		do.call(rbind, lapply(seq_along(samples), function(i) {
			r   <- samples[[i]]
			imp <- randomForest::randomForest(x = x[r, , drop = FALSE], y = y[r],
											  importance = TRUE, ...)$importance
			metrics <- c(MeanDecreaseAccuracy        = "MeanDecreaseAccuracy",
						 MeanDecreaseAccuracyCluster = "1",
						 MeanDecreaseGini            = "MeanDecreaseGini")
			do.call(rbind, lapply(names(metrics), function(mt) data.frame(
				cluster = c, variable = rownames(imp), metric = mt,
				value = imp[, metrics[[mt]]], sample = i, row.names = NULL)))
		}))
	})))

	key <- interaction(res$cluster, res$variable, res$metric, drop = TRUE, lex.order = TRUE)
	agg <- do.call(rbind, lapply(split(res, key), function(d) data.frame(
		cluster = d$cluster[1], variable = d$variable[1], metric = d$metric[1],
		m = mean(d$value), s = if (nrow(d) > 1) stats::sd(d$value) else NA_real_)))
	rownames(agg) <- NULL
	agg
}


#' Plot variable importance per cluster
#'
#' One heat map per metric (clusters by variables), each with its own colour
#' scale since the metrics have different units.
#'
#' @param vi Output of [varImportance()].
#' @param metrics Metrics to plot, among those of `vi`.
#' @param variable_order Optional order of the variables (bottom to top);
#'   variables of `vi` not listed are added after it.
#'
#' @return A named list of ggplot objects, one per metric.
#'
#' @examples
#' if (requireNamespace("randomForest", quietly = TRUE)) {
#'   mock <- recalcSpeciesFractions(mockLonglineData(), "sp")
#'   vi <- varImportance(mock, selectScenario("sp_latabs"), mock$mock_strategy,
#'                       samples = list(1:500), seed = 1, ntree = 50)
#'   plotVarImportance(vi, metrics = "MeanDecreaseAccuracy")
#' }
#'
#' @family diagnostics
#' @importFrom ggplot2 ggplot aes geom_tile labs theme_bw theme
#' @export
plotVarImportance <- function(vi, metrics = unique(vi$metric), variable_order = NULL) {
	vars   <- unique(vi$variable)
	levels <- c(intersect(variable_order, vars), setdiff(vars, variable_order))
	vi$variable <- factor(vi$variable, levels = levels)
	vi$cluster  <- factor(vi$cluster, levels = sort(unique(vi$cluster)))
	stats::setNames(lapply(metrics, function(mt) {
		ggplot(vi[vi$metric == mt, , drop = FALSE], aes(cluster, variable, fill = m)) +
			geom_tile() +
			ggplot2::scale_fill_viridis_c() +
			labs(x = "Cluster", y = NULL, fill = "Importance", title = mt) +
			theme_bw() +
			theme(legend.position = "bottom", legend.direction = "horizontal")
	}), metrics)
}


# ---- variable distributions -------------------------------------------------

#' Distribution of the clustering variables by cluster
#'
#' Box plots (interquartile range and median) of the clustering variables,
#' with every variable rescaled to \[0, 1\] so they share one axis, in two
#' arrangements: one panel per cluster (the profile of each cluster across
#' the variables) and one panel per variable (how the clusters differ on
#' it). By default a variable is rescaled over its range; `limits` sets
#' another range for some variables (values outside are clamped), e.g. to
#' stop a few extreme values from squashing the boxes.
#'
#' @param data A dataframe with the variables.
#' @param variables Names of the variables (e.g. `diagnostics$pca_select`).
#' @param cluster Cluster label of each row of `data`.
#' @param limits Optional named list of `c(min, max)` per variable.
#'
#' @return A list of two ggplot objects: `by_cluster` (one panel per
#'   cluster) and `by_variable` (one panel per variable).
#'
#' @examples
#' mock <- mockLonglineData()
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5, verbose = FALSE)
#' dat  <- clusterData(diag, mock)
#' k    <- names(diag$kmeans_full)[1]
#' p <- plotClusterVar(dat, diag$pca_select, clusterLabels(diag, k))
#' p$by_cluster
#' p$by_variable
#'
#' @family diagnostics
#' @importFrom ggplot2 ggplot aes geom_boxplot labs scale_y_continuous facet_wrap scale_fill_manual theme element_text element_blank
#' @export
plotClusterVar <- function(data, variables, cluster, limits = NULL) {
	if (length(cluster) != nrow(data))
		stop("cluster has ", length(cluster), " values; data has ", nrow(data), " rows")
	miss <- setdiff(variables, names(data))
	if (length(miss)) stop("data is missing variable(s): ", paste(miss, collapse = ", "))

	long <- do.call(rbind, lapply(variables, function(v) {
		x   <- data[[v]]
		rng <- if (!is.null(limits[[v]])) limits[[v]] else range(x, na.rm = TRUE)
		x   <- pmin(pmax(x, rng[1]), rng[2])
		x   <- if (diff(rng) == 0) rep(0, length(x)) else (x - rng[1]) / diff(rng)
		data.frame(cluster = cluster, variable = v, value = x)
	}))
	long$variable <- factor(long$variable, levels = variables)
	long$cluster  <- factor(long$cluster, levels = sort(unique(long$cluster)))
	## by_cluster: one pastel colour per variable, distinct from the cluster
	## colours; by_variable: the colour of each cluster
	var_cols <- stats::setNames(grDevices::hcl.colors(length(variables), "Pastel 1"), variables)
	th <- customTheme() + theme(legend.position = "none", panel.border = element_blank(),
								strip.background = element_blank(),
								axis.text.x = element_text(angle = 45, hjust = 1))
	list(
		by_cluster = ggplot(long, aes(variable, value, fill = variable)) +
			geom_boxplot(outlier.shape = NA, coef = 0) +
			scale_fill_manual(values = var_cols) +
			scale_y_continuous(limits = c(0, 1)) +
			facet_wrap(~ cluster, nrow = 1, labeller = function(l) list(paste("cluster", l$cluster))) +
			labs(x = NULL, y = "Scaled value") + th,
		by_variable = ggplot(long, aes(cluster, value, fill = cluster)) +
			geom_boxplot(outlier.shape = NA, coef = 0) +
			scale_fill_manual(values = .clusterPalette(cluster)) +
			scale_y_continuous(limits = c(0, 1)) +
			facet_wrap(~ variable, nrow = 1) +
			labs(x = "Cluster", y = "Scaled value") + th)
}


# ---- report -----------------------------------------------------------------

#' Clustering diagnostics report
#'
#' Renders a PDF report with the selected diagnostics, from the diagnostics
#' object of [runClustering()] (or of the clustering vignette) and the data
#' the clustering was fitted on. Needs `rmarkdown` and a LaTeX installation;
#' the `"varimp"` section also needs `randomForest`.
#'
#' Sections, in report order:
#' \describe{
#'   \item{`"settings"`}{data file, length sources, package version and
#'     settings of the clustering.}
#'   \item{`"pca"`}{loadings table, scree plot, correlation circle and score
#'     scatter of all rows ([plotPCA()]).}
#'   \item{`"gap"`}{gap profiles of the replicates ([plotGapSet()]) and the
#'     number of replicates selecting each K.}
#'   \item{`"summary"`}{per K, size, catch composition, HBF, length,
#'     latitude and years of each cluster ([clusterTable()]) and its flags
#'     ([clusterGroupTable()]), fit years.}
#'   \item{`"centroids"`}{per K, variability of the replicate centroids
#'     around the full-fit centroids ([centroidVariability()]).}
#'   \item{`"jaccard"`}{per K, Jaccard stability of each cluster across the
#'     replicate fits, fit years ([jaccardStability()]).}
#'   \item{`"silhouette"`}{per K, silhouette widths on subsamples of the
#'     replicate samples, fit years ([silhouetteStats()]); with
#'     `null_silhouette = TRUE`, compared with a null reference.}
#'   \item{`"varimp"`}{per K, variable importance of each cluster
#'     ([varImportance()]) on the same subsamples as the silhouette.}
#'   \item{`"vardist"`}{per K, distribution of the clustering variables by
#'     cluster, all rows ([plotClusterVar()]).}
#'   \item{`"temporal"`}{per K, each cluster's share of each year's rows,
#'     fit years ([temporalStability()]).}
#'   \item{`"dominance"`}{per K, dominant cluster per cell
#'     ([plotDominance()]) and share of each cluster per cell
#'     ([plotClusterShare()]), in effort, fit years.}
#'   \item{`"maps"`}{per K, maps of CPUE, mean length and mean HBF per
#'     cluster with longitude and latitude profiles ([plotClusterMap()]),
#'     fit years.}
#'   \item{`"breakpoints"`}{per K, the monthly series of every cluster with
#'     the changes found by [analyseClusterBreakpoints()], fit years
#'     ([plotClusterBreakpoints()]). Details of each change are in
#'     [breakpointReport()].}
#' }
#'
#' The subsamples of the silhouette and the variable importance are drawn
#' once per K from the replicate samples of the gap statistic
#' (`diagnostics$sample_indices`, fit years) with [subsampleReplicates()],
#' seed `seed + K`, so both sections use the same rows.
#'
#' @inheritParams fitRows
#' @param data `NULL` (default) to reload the data from
#'   `diagnostics$data_path`, or the data given to [runClustering()] (data
#'   frame or path). Prepared with [clusterData()] in both cases.
#' @param sections Sections to include (see Details). Default: all.
#' @param k Values of K reported in the per-K sections. `NULL` (default)
#'   reports every K of the diagnostics.
#' @param output_file Path of the PDF.
#' @param subsample_size Rows per subsample for the silhouette and the
#'   variable importance (distance matrices grow as the square of it).
#' @param seed Seed of the subsamples, random forests and null silhouette
#'   (`seed + K` for K).
#' @param null_silhouette Compare the silhouette with a null reference
#'   (slow: `n_null` kmeans fits per K). Default `FALSE`.
#' @param n_null Number of null datasets when `null_silhouette = TRUE`.
#' @param share_threshold Passed to [temporalStability()] as `threshold`.
#' @param dom_cell_size,map_cell_size Cell sizes (degrees) of the dominance
#'   map and of the share and variable maps.
#' @param map_limits Optional named list of colour limits `c(min, max)` for
#'   the variable maps (`CPUE`, `mean_len`, `mean_hbf`); default: 2nd and
#'   98th percentiles of the cells.
#' @param map_per_fig Clusters per map figure (the maps of more clusters are
#'   split over several figures sharing one colour scale).
#' @param breakpoint_args List of settings passed to
#'   [analyseClusterBreakpoints()] for the `"breakpoints"` section.
#' @param var_limits Passed to [plotClusterVar()] as `limits`.
#' @param title Title of the report.
#' @param quiet Passed to [rmarkdown::render()].
#' @param len_exclude Other values of `len_source` whose lengths are left out
#'   of the tables, the mean length maps and the mean length series. `NULL`
#'   (default): those excluded from the clustering (`len_exclude` of
#'   [runClustering()]). `character(0)`: none. Lengths labelled `"imputed"`
#'   are never used. The sources used are printed and written in the report.
#' @param top_n Flags listed in the flag table; the others are summed.
#' @param growth Growth parameters of the focal species, for the `"breakpoints"`
#'   section: `c(Linf = , K = , t0 = )`. `NULL` (default): those saved by
#'   [runClustering()], otherwise those of [growthParams()].
#'
#' @return The path of the PDF, invisibly.
#'
#' @examples
#' \dontrun{
#' clusterReport("cluster_outputs/cluster_diagnostics.RDS",
#'               sections = c("pca", "gap", "varimp"),
#'               output_file = "cluster_report.pdf")
#' }
#'
#' @family diagnostics
#' @export
clusterReport <- function(diagnostics, data = NULL,
						  sections = c("settings", "pca", "gap", "summary", "centroids", "jaccard",
									   "silhouette", "varimp", "vardist", "temporal", "dominance",
									   "maps", "breakpoints"),
						  k = NULL, output_file = "cluster_report.pdf",
						  subsample_size = 3000, seed = 123,
						  null_silhouette = FALSE, n_null = 100, share_threshold = 0.01, breakpoint_args = list(),
						  dom_cell_size = 5, map_cell_size = 1, map_limits = NULL, map_per_fig = 6,
						  var_limits = NULL, title = "Clustering diagnostics report",
						  quiet = TRUE, len_exclude = NULL, top_n = 12, growth = NULL) {
	if (!requireNamespace("rmarkdown", quietly = TRUE))
		stop("clusterReport() needs the 'rmarkdown' package.")
	sections <- match.arg(sections, several.ok = TRUE)
	if ("varimp" %in% sections && !requireNamespace("randomForest", quietly = TRUE))
		stop("The 'varimp' section needs the 'randomForest' package.")

	diagnostics <- .asDiagnostics(diagnostics)
	ks <- names(diagnostics$kmeans_full)
	if (!is.null(k)) {
		bad <- setdiff(as.character(k), ks)
		if (length(bad)) stop("K not in diagnostics: ", paste(bad, collapse = ", "),
							  " (available: ", paste(ks, collapse = ", "), ")")
		ks <- as.character(k)
	}

	## Data rebuilt and checked up front, so a wrong dataset fails before
	## rendering rather than halfway through the PDF.
	data     <- clusterData(diagnostics, data)
	scores   <- pcaScores(diagnostics, data)
	fit_rows <- fitRows(diagnostics, data)
	len_exclude <- .checkLenExclude(data, .reportLenExclude(diagnostics, len_exclude))
	len_sources <- .lenSourceText(data[fit_rows, , drop = FALSE], len_exclude)
	message(len_sources)
	species <- .diagSpecies(diagnostics)
	if ("breakpoints" %in% sections) growth <- .diagGrowth(diagnostics, growth)
	species_text <- .speciesText(species, growth)
	warning(species_text, call. = FALSE)

	.renderReport("cluster_report.Rmd", output_file, title, quiet, list(
		diagnostics = diagnostics, data = data, scores = scores, fit_rows = fit_rows,
		sections = sections, ks = ks, subsample_size = subsample_size, seed = seed,
		null_silhouette = null_silhouette, n_null = n_null, share_threshold = share_threshold,
		var_limits = var_limits, breakpoint_args = breakpoint_args, dom_cell_size = dom_cell_size,
		map_cell_size = map_cell_size, map_limits = map_limits, map_per_fig = map_per_fig,
		len_exclude = len_exclude, len_sources = len_sources, top_n = top_n,
		species = species, growth = growth, species_text = species_text))
}

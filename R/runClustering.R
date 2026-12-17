## R/runClustering.R -- the clustering pipeline of the clusters vignette as
## functions: prepareClusterData() (row filtering and species fractions),
## runClustering() (scaling, PCA, gap statistic replicates, kmeans per K,
## diagnostics object) and clusterData() (rebuild the clustered dataset
## from the diagnostics).


## Data given as a data frame or as the path to an RDS file.
.readClusterInput <- function(data) {
	if (is.character(data)) {
		if (length(data) != 1 || !file.exists(data))
			stop("data: no file at '", data, "'")
		return(list(df = readRDS(data),
					path = normalizePath(data),
					md5 = unname(tools::md5sum(data))))
	}
	if (!is.data.frame(data)) stop("data must be a data frame or the path to an RDS file")
	list(df = data, path = NULL, md5 = NULL)
}


## Length sources of `data`: rows used, excluded and without length, as one
## line of text for the console and the reports.
.lenSourceText <- function(data, len_exclude = NULL) {
	if (!"mean_len" %in% names(data)) return("Length data: no mean_len column.")
	has <- !is.na(data$mean_len)
	src <- if ("len_source" %in% names(data)) as.character(data$len_source) else
		rep("no len_source column", nrow(data))
	src[is.na(src)] <- "source not given"
	out <- has & src %in% len_exclude
	cnt <- function(x) {
		tab <- sort(table(x), decreasing = TRUE)
		if (length(tab)) paste(names(tab), as.integer(tab), collapse = ", ") else "none"
	}
	excluded <- if (length(len_exclude))
		paste0(" Excluded: ", cnt(factor(src[out], levels = len_exclude)), ".")
	paste0("Length data used (rows per len_source): ", cnt(src[has & !out]), ".", excluded,
		   " Rows without length: ", sum(!has), ".")
}

## Length sources left out: those of `len_exclude`, checked against the data,
## and "imputed" when the data have such lengths (unless `use_imputed`).
.checkLenExclude <- function(data, len_exclude, use_imputed = FALSE) {
	if (length(len_exclude) && !"len_source" %in% names(data))
		stop("len_exclude needs a column 'len_source' in the data")
	len_exclude <- as.character(len_exclude)
	if (use_imputed) return(setdiff(len_exclude, "imputed"))
	if ("imputed" %in% data[["len_source"]]) union("imputed", len_exclude) else len_exclude
}

## Length sources excluded from a report: the given value, or the one of the
## clustering.
.reportLenExclude <- function(diagnostics, len_exclude) {
	if (is.null(len_exclude)) diagnostics$settings[["len_exclude"]] else len_exclude
}


#' Prepare a dataset for clustering
#'
#' The data processing done before the clustering, in one place so that the
#' clustering and the diagnostics use exactly the same rows:
#' \enumerate{
#'   \item recompute the species fractions of the scenario
#'     ([recalcSpeciesFractions()]);
#'   \item if the scenario uses HBF, keep rows with `hbf_outlier == "valid"`;
#'   \item if the scenario uses length, drop rows without a length, and rows
#'     whose `len_source` is `"imputed"` or in `len_exclude`;
#'   \item convert the logical columns of `tokens` to 0 and 1, and drop the rows
#'     where a column of `tokens` is missing.
#' }
#' Running it on data it already prepared returns the same rows.
#'
#' @param data A data frame in the `seafisheries` output format.
#' @param scenario Scenario string, as passed to [selectScenario()].
#' @param len_exclude Other values of `len_source` whose lengths are not used,
#'   e.g. `"aggregated_allyear"`. Missing lengths and those labelled
#'   `"imputed"` are never used. Only acts on scenarios that use length.
#' @param tokens Additional tokens, as in [selectScenario()].
#'
#' @return `data` with the fractions recomputed and the invalid rows
#'   removed. Rows with missing values in the clustering variables are not
#'   removed: [runClustering()] stops on them.
#'
#' @examples
#' mock <- mockLonglineData()
#' nrow(mock)
#' nrow(prepareClusterData(mock, "sp_hbf_latabs"))   # valid HBF only
#' nrow(prepareClusterData(mock, "sp_len", len_exclude = "aggregated_allyear"))
#'
#' @family clustering pipeline
#' @export
prepareClusterData <- function(data, scenario, len_exclude = NULL, tokens = NULL) {
	data <- recalcSpeciesFractions(as.data.frame(data), scenario, tokens)
	vars <- selectScenario(scenario, tokens)
	if (any(c("mean_hbf", "hbf_cat") %in% vars)) {
		if (!"hbf_outlier" %in% names(data))
			stop("Scenario '", scenario, "' uses HBF: data needs a column 'hbf_outlier'")
		data <- data[data$hbf_outlier %in% "valid", , drop = FALSE]
	}
	len_vars <- intersect(c("mean_len", "sd_len"), vars)
	if (length(len_vars)) {
		miss <- setdiff(len_vars, names(data))
		if (length(miss)) stop("data is missing column(s): ", paste(miss, collapse = ", "))
		len_exclude <- .checkLenExclude(data, len_exclude)
		keep <- stats::complete.cases(data[, len_vars, drop = FALSE])
		if (length(len_exclude)) keep <- keep & !data$len_source %in% len_exclude
		data <- data[keep, , drop = FALSE]
	}
	extra <- .tokenCols(scenario, tokens)
	if (length(extra)) {
		miss <- setdiff(extra, names(data))
		if (length(miss)) stop("tokens: data is missing column(s): ", paste(miss, collapse = ", "))
		lgl <- extra[vapply(data[extra], is.logical, logical(1))]
		data[lgl] <- lapply(data[lgl], as.integer)
		bad <- extra[!vapply(data[extra], is.numeric, logical(1))]
		if (length(bad))
			stop("tokens: column(s) not numeric: ", paste(bad, collapse = ", "),
				 ". Code categories as numbers, e.g. one 0/1 column per category.")
		data <- data[stats::complete.cases(data[extra]), , drop = FALSE]
	}
	rownames(data) <- NULL
	data
}


## Number of components with a non-zero variance (at least 2): species
## fractions sum to 1, so the last component of such a set is empty.
.nInformativePC <- function(pca_res) max(2L, sum(pca_res$sdev > 1e-8 * pca_res$sdev[1]))


#' Run the clustering
#'
#' Runs the clustering of the clusters vignette and returns the diagnostics
#' object the diagnostic functions and [clusterReport()] read:
#' \enumerate{
#'   \item prepares the data ([prepareClusterData()]);
#'   \item fits the z-score scaling and the PCA on the rows of the fit years,
#'     and projects every row on them;
#'   \item runs `kmeans_set` replicates of the gap statistic, each on
#'     `sample_no` rows drawn with replacement from the fit years
#'     ([customKmeans()]);
#'   \item for every K selected by at least one replicate, fits kmeans on
#'     the fit years and assigns every row to the nearest centroid;
#'   \item orders the clusters of each K ([orderClusters()]).
#' }
#'
#' @param data A data frame in the `seafisheries` output format, or the
#'   path to an RDS file of one. With a path, the path and the file's MD5
#'   checksum are stored in the diagnostics, so [clusterData()] and
#'   [clusterReport()] can reload the data without being given it.
#' @param scenario Scenario string, as passed to [selectScenario()].
#' @param species Focal species, a code such as `"yft"` (default): its catch in
#'   number `<species>_n` gives the CPUE and the weights of the mean length
#'   maps, and its catch in weight `<species>_w` the order of the clusters. It
#'   is saved and used by the reports. `mean_len` must be the length of this
#'   species. The variables of the clustering are set by `scenario`, not by
#'   `species`.
#' @param growth Growth parameters of the focal species, used by the breakpoint
#'   analysis only: `c(Linf = , K = , t0 = )`. `NULL` (default) uses
#'   [growthParams()] when it has the species.
#' @param tokens Additional scenario tokens for other columns of the data, as
#'   in [selectScenario()], e.g. `list(soak = "soak_time")`. Saved in the
#'   diagnostics.
#' @param outdir Folder where `cluster_diagnostics.RDS` is written (created
#'   if needed). `NULL` (default) writes nothing.
#' @param n_pc Number of principal components kept (default 4), reduced to
#'   the number of components with a non-zero variance if the scenario has
#'   fewer. `0` chooses the number with `pca_method` instead.
#' @param pca_method Used when `n_pc = 0`, or when it is given without
#'   `n_pc`: `"n_components"` (number of species in the scenario
#'   minus one, [nSpeciesComponents()]) or `"threshold"` (enough components
#'   to explain `pca_variance_threshold` of the variance).
#' @param pca_variance_threshold Used when `pca_method = "threshold"`.
#' @param len_exclude Other values of `len_source` whose lengths are not used
#'   ([prepareClusterData()]). Missing lengths and those labelled `"imputed"`
#'   are never used. Saved in the diagnostics, and applied by default by
#'   [clusterReport()] and [breakpointReport()].
#' @param fit_years Years used to fit the scaling, the PCA and kmeans,
#'   `c(first, last)`. Rows outside are only assigned to the clusters.
#' @param sample_no Rows per gap statistic replicate.
#' @param kmeans_set Number of gap statistic replicates.
#' @param max_k Largest K tested by the gap statistic.
#' @param iter_max,nstart Passed to [stats::kmeans()].
#' @param B Reference datasets per gap statistic replicate.
#' @param ncores Cores of the gap statistic (Unix only).
#' @param order_by Criterion of [orderClusters()] for the focal species (`"w"`,
#'   catch in weight, by default, or `"frac"`), or `NULL` to keep the
#'   kmeans labels. The ordering is computed on all rows (not only the fit
#'   years) and saved as `cluster_reorder`: one `data.frame(old, new, <order_by>)`
#'   per K, the last column holding the value used to rank each cluster, and
#'   the criterion as `cluster_order_by`. Read it with [clusterLabels()].
#' @param seed Seed of the run (the caller's RNG state is restored).
#' @param verbose Print progress messages, including the length sources used, and
#'   warn about what the data must be for the focal species.
#'
#' @return The diagnostics list (invisibly when `outdir` is given). Besides
#'   the fitted objects, it holds the run settings (`settings`), the data
#'   source (`data_path`, `data_md5`, `NULL` when `data` was a data frame)
#'   and the package version.
#'
#' @examples
#' mock <- tempfile(fileext = ".RDS")
#' saveRDS(mockLonglineData(), mock)
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5)
#' diag$freq_df
#' \dontrun{
#' clusterReport(diag, output_file = "mock_report.pdf")
#' }
#'
#' @family clustering pipeline
#' @export
runClustering <- function(data, scenario, outdir = NULL,
						  n_pc = 4, pca_method = c("n_components", "threshold"),
						  pca_variance_threshold = 0.7, len_exclude = NULL, fit_years = c(1990, 2022),
						  sample_no = 20000, kmeans_set = 15, max_k = 20,
						  iter_max = 1e6, nstart = 10, B = 25, ncores = 1,
						  order_by = "w", seed = 123, verbose = TRUE,
						  species = "yft", growth = NULL, tokens = NULL) {
	default_pc <- missing(n_pc)
	if (default_pc && !missing(pca_method)) n_pc <- 0
	pca_method <- match.arg(pca_method)
	say <- function(...) if (verbose) message(...)
	species <- .checkSpecies(species)
	tokens  <- .checkTokens(tokens)
	if (is.null(growth) && species %in% .GROWTH$species) growth <- growthParams(species)
	if (!is.null(growth)) growth <- .checkGrowth(growth)
	if (!is.null(order_by)) order_by <- .orderBy(order_by, species)
	settings <- list(scenario = scenario, species = species, n_pc = n_pc, pca_method = pca_method,
					 pca_variance_threshold = pca_variance_threshold,
					 len_exclude = character(0),
					 fit_years = fit_years, sample_no = sample_no,
					 kmeans_set = kmeans_set, max_k = max_k, iter_max = iter_max,
					 nstart = nstart, B = B, order_by = order_by, seed = seed)

	input <- .readClusterInput(data)
	if ("len_source" %in% names(input$df)) len_exclude <- .checkLenExclude(input$df, len_exclude)
	settings$len_exclude <- as.character(len_exclude)
	df    <- prepareClusterData(input$df, scenario, len_exclude, tokens)
	vars  <- selectScenario(scenario, tokens)
	order_cols <- if (!is.null(order_by)) sub("_frac$", "_n", order_by)
	miss  <- setdiff(c(vars, "ymd", paste0(species, "_n"), order_cols), names(df))
	if (length(miss)) stop("data is missing column(s): ", paste(miss, collapse = ", "))
	say("Variables: ", paste(vars, collapse = ", "), "; ", nrow(df), " valid rows")
	say(if (any(c("mean_len", "sd_len") %in% vars)) .lenSourceText(input$df, len_exclude) else
		"Length data: not used by this scenario.")
	extra <- .tokenCols(scenario, tokens)
	for (v in extra) say("Added variable ", v, ": ", sum(is.na(input$df[[v]])), " of ", nrow(input$df),
						 " rows without a value, left out.")
	if (verbose) warning(.speciesText(species, growth), call. = FALSE)

	## Fit rows, scaling and PCA
	yrs     <- as.integer(format(df$ymd, "%Y"))
	idx_fit <- which(yrs >= fit_years[1] & yrs <= fit_years[2])
	if (length(idx_fit) < 2) stop("Fewer than 2 rows in the fit years")
	select_dat   <- df[, vars, drop = FALSE]
	scale_params <- attr(pcaScale(select_dat[idx_fit, , drop = FALSE], method = "zscore"),
						 "scale_params")
	pca_scaled   <- applyScaleParams(select_dat, scale_params)
	pca_res      <- customPCA(pca_scaled[idx_fit, , drop = FALSE],
							  variance_threshold = pca_variance_threshold, print_it = FALSE)
	if (ncol(pca_res$x) < 2) stop("The clustering needs at least 2 variables")
	max_pc <- .nInformativePC(pca_res)

	if (n_pc != 0) {
		if (n_pc != round(n_pc) || n_pc < 2) stop("n_pc must be 0 or an integer >= 2, got ", n_pc)
		if (n_pc > max_pc) {
			txt <- paste0("n_pc = ", n_pc, " exceeds the ", max_pc, " PCs available; using ", max_pc)
			if (default_pc) say(txt) else warning(txt)
			n_pc <- max_pc
		}
		pca_res$no_var <- as.integer(n_pc)
	} else if (pca_method == "n_components") {
		pca_res$no_var <- nSpeciesComponents(scenario, min_components = 2, tokens = tokens)
	}
	n_comp <- pca_res$no_var
	say("PCA: ", n_comp, " of ", max_pc, " components kept, ",
		round(100 * sum(pca_res$sdev[seq_len(n_comp)]^2) / sum(pca_res$sdev^2)), "% of the variance")

	pca_full <- stats::predict(pca_res, newdata = pca_scaled)[, seq_len(n_comp), drop = FALSE]
	bad <- !stats::complete.cases(pca_full)
	if (any(bad))
		stop(sum(bad), " rows have missing values in ", paste(vars, collapse = ", "),
			 "; filter them before the clustering")
	pca_fit <- pca_full[idx_fit, , drop = FALSE]

	run <- .withSeed(seed, {
		## Gap statistic replicates
		sample_indices <- lapply(seq_len(kmeans_set), function(i)
			sample(seq_len(nrow(pca_fit)), size = sample_no, replace = TRUE))
		kmeans_res <- vector("list", kmeans_set)
		gap_stat   <- vector("list", kmeans_set)
		for (i in seq_len(kmeans_set)) {
			say("Gap statistic replicate ", i, "/", kmeans_set)
			## customKmeans() always cat()s "Best K"; silenced unless verbose
			fit_rep <- function() customKmeans(pca_fit[sample_indices[[i]], , drop = FALSE],
											   max_k = max_k, random_set = B, iter_max = iter_max,
											   nstart = nstart, d.power = 2, ncores = ncores,
											   print_it = FALSE)
			if (verbose) res <- fit_rep() else utils::capture.output(res <- fit_rep())
			kmeans_res[[i]] <- res$kmeans
			gap_stat[[i]]   <- res$gap_stat
		}
		n_sel   <- vapply(kmeans_res, function(x) length(unique(x$cluster)), integer(1))
		ft      <- table(n_sel)
		freq_df <- data.frame(n_clusters = as.numeric(names(ft)), freq = as.numeric(ft))

		## kmeans per selected K, every row assigned to the nearest centroid
		kmeans_full <- list(); cluster_reorder <- list()
		cluster_k   <- data.frame(row.names = seq_len(nrow(df)))
		for (k in sort(unique(n_sel))) {
			say("kmeans on the fit years, K = ", k)
			km  <- stats::kmeans(pca_fit, centers = k, iter.max = iter_max, nstart = nstart)
			raw <- .nearestCenter(pca_full, km$centers)
			kmeans_full[[as.character(k)]] <- km
			cluster_k[[paste0("cluster_k", k)]] <- as.integer(raw)
			## Ordering computed on all rows of df (not only the fit years); the
			## total used to rank is saved next to it, in a column named after
			## the criterion. Read back with clusterLabels().
			if (is.null(order_by)) {
				cluster_reorder[[as.character(k)]] <- data.frame(old = seq_len(k),
																 new = seq_len(k))
			} else {
				old_ids <- attr(orderClusters(cbind(df[, setdiff(names(df), "cluster"), drop = FALSE],
													cluster = raw), by = order_by, species = species), "old_ids")
				ro <- data.frame(old = old_ids, new = seq_along(old_ids))
				ro[[order_by]] <- .orderScore(df, raw, order_by)[as.character(old_ids)]
				cluster_reorder[[as.character(k)]] <- ro
			}
		}
		list(sample_indices = sample_indices, kmeans_res = kmeans_res, gap_stat = gap_stat,
			 freq_df = freq_df, kmeans_full = kmeans_full, cluster_k = cluster_k,
			 cluster_reorder = cluster_reorder,
			 cluster_order_by = if (is.null(order_by)) NA_character_ else order_by)
	})

	pca_res$x <- NULL   # rebuilt from the data with pcaScores()
	diagnostics <- c(list(
		scenario = scenario, species = species, growth = growth, tokens = tokens,
		pca_method = pca_method,
		pca_variance_threshold = if (pca_method == "threshold") pca_variance_threshold else NA,
		pca_select = vars, n_components = n_comp, n_pc_requested = settings$n_pc,
		n_pc_available = max_pc,
		train_nrow = nrow(df), train_nrow_1990 = length(idx_fit),
		train_date_range = range(df$ymd), fit_years = fit_years,
		scale_params = scale_params, pca_res = pca_res),
		run,
		list(data_path = input$path, data_md5 = input$md5, settings = settings,
			 package_version = as.character(utils::packageVersion("longlineTypology"))))

	if (!is.null(outdir)) {
		dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
		f <- file.path(outdir, "cluster_diagnostics.RDS")
		saveRDS(diagnostics, f)
		say("Saved ", f)
		return(invisible(diagnostics))
	}
	diagnostics
}


#' Rebuild the clustered dataset
#'
#' Returns the dataset the clustering was fitted on, prepared as in
#' [runClustering()] ([prepareClusterData()]), with rows in the same order
#' as the saved cluster assignments.
#'
#' @param diagnostics The diagnostics list from [runClustering()], or the
#'   path to `cluster_diagnostics.RDS`.
#' @param data The data given to [runClustering()] (data frame or path), or
#'   the already prepared data. `NULL` (default) reads the file at
#'   `diagnostics$data_path`, and warns if its checksum changed since the
#'   clustering.
#'
#' @return The prepared data frame, with the focal species of the clustering in
#'   attribute `"species"`. Stops if its number of rows differs from
#'   the clustering's.
#'
#' @examples
#' mock <- mockLonglineData()
#' diag <- runClustering(mock, "sp_hbf_latabs", sample_no = 100, kmeans_set = 3,
#'                       max_k = 6, B = 5, verbose = FALSE)
#' nrow(clusterData(diag, mock))
#'
#' @family clustering pipeline
#' @export
clusterData <- function(diagnostics, data = NULL) {
	diagnostics <- .asDiagnostics(diagnostics)
	if (is.null(data)) {
		if (is.null(diagnostics$data_path))
			stop("diagnostics has no data_path (clustering run on a data frame, or by an ",
				 "older version): give the data.")
		if (!file.exists(diagnostics$data_path))
			stop("Data file of the clustering not found: ", diagnostics$data_path,
				 ". Give the data, or its new path.")
		data <- diagnostics$data_path
	}
	input <- .readClusterInput(data)
	if (!is.null(input$md5) && !is.null(diagnostics$data_md5) &&
		input$md5 != diagnostics$data_md5)
		warning("The data file changed since the clustering (different MD5 checksum): ",
				input$path)
	scenario <- diagnostics$scenario
	df <- prepareClusterData(input$df, scenario, diagnostics$settings[["len_exclude"]], diagnostics$tokens)
	if (nrow(df) != nrow(diagnostics$cluster_k))
		stop("The prepared data have ", nrow(df), " rows; the clustering had ",
			 nrow(diagnostics$cluster_k), ". This is not the clustered dataset.")
	attr(df, "species") <- .diagSpecies(diagnostics)
	df
}

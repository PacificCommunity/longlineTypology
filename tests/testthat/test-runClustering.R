## Tests for R/runClustering.R: rows and lengths used, number of components.

quickRun <- function(data, scenario, ...) {
	runClustering(data, scenario, sample_no = 100, kmeans_set = 2, max_k = 6, B = 5, nstart = 3, ...)
}

test_that("prepareClusterData() drops missing lengths only, and the excluded sources", {
	m   <- mockLonglineData()
	all <- prepareClusterData(m, "sp_len")
	expect_equal(nrow(all), sum(!is.na(m$mean_len)))
	ex  <- prepareClusterData(m, "sp_len", len_exclude = c("aggregated_allyear", "aggregated_year"))
	expect_setequal(unique(ex$len_source), c("operational_real", "operational_proxy"))
	expect_identical(prepareClusterData(ex, "sp_len", len_exclude = "aggregated_allyear"), ex)
	## no effect on scenarios without length
	expect_equal(nrow(prepareClusterData(m, "sp_hbf", len_exclude = "aggregated_year")),
				 sum(m$hbf_outlier == "valid"))
	## len_source is optional, unless sources are excluded
	expect_equal(nrow(prepareClusterData(m[names(m) != "len_source"], "sp_len")), nrow(all))
	expect_error(prepareClusterData(m[names(m) != "len_source"], "sp_len", "aggregated_year"), "len_source")
	expect_error(prepareClusterData(m, "sp_lenAll"), "sd_len")
})

test_that("prepareClusterData() drops rows with a missing hbf_outlier", {
	m <- mockLonglineData()
	m$hbf_outlier[1:10] <- NA
	p <- prepareClusterData(m, "sp_hbf")
	expect_false(anyNA(p$flag))
	expect_equal(nrow(p), sum(m$hbf_outlier == "valid", na.rm = TRUE))
})

test_that("runClustering() prints the length sources and saves the excluded ones", {
	m <- mockLonglineData()
	expect_message(suppressWarnings(quickRun(m, "sp_hbf_latabs")), "Length data: not used")
	expect_message(d <- suppressWarnings(quickRun(m, "sp_len", len_exclude = "aggregated_allyear")),
				   "Length data used .*operational_real.*Excluded: aggregated_allyear")
	expect_identical(d$settings$len_exclude, "aggregated_allyear")
	dat <- clusterData(d, m)                       # reloads the same rows
	expect_false("aggregated_allyear" %in% dat$len_source)
	expect_silent(pcaScores(d, dat))
})

test_that("clusterData() keeps the row filter of files saved before len_exclude", {
	m <- mockLonglineData()
	m$len_source[m$len_source %in% "aggregated_allyear"] <- "imputed"
	d <- quickRun(m, "sp_len", len_exclude = "imputed", verbose = FALSE)
	d$settings$len_exclude <- NULL                 # as saved by earlier versions
	expect_equal(nrow(clusterData(d, m)), nrow(d$cluster_k))
	expect_false("imputed" %in% clusterData(d, m)$len_source)
})

test_that("runClustering() keeps 4 components by default, fewer when not available", {
	m <- mockLonglineData()
	expect_equal(quickRun(m, "sp_hbf_latabs", verbose = FALSE)$n_components, 4)
	expect_equal(quickRun(m, "sp_hbf_latabs", n_pc = 0, verbose = FALSE)$n_components, 3)
	expect_equal(quickRun(m, "sp_hbf_latabs", pca_method = "n_components", verbose = FALSE)$n_components, 3)
	## 3 species and 1 variable: 3 informative components
	expect_silent(d <- quickRun(m, "yba_hbf", verbose = FALSE))
	expect_equal(d$n_components, 3)
	expect_equal(d$n_pc_available, 3)
	expect_warning(quickRun(m, "yba_hbf", n_pc = 4, verbose = FALSE), "exceeds")
	expect_error(quickRun(m, "yba_hbf", n_pc = 1, verbose = FALSE), "n_pc")
})

test_that("an unknown scenario token stops the clustering", {
	expect_error(quickRun(mockLonglineData(), "sp_hfb_latabs", verbose = FALSE), "hfb")
})

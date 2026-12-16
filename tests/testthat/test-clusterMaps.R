mapData <- function() {
	set.seed(1)
	n <- 400
	d <- data.frame(longitude = runif(n, 140, 200), latitude = runif(n, -30, 10),
					E = runif(n, 1, 10), yft_n = rpois(n, 5),
					mean_len = runif(n, 90, 140), mean_hbf = runif(n, 5, 30))
	list(data = d, cluster = sample(1:3, n, replace = TRUE))
}

test_that("clusterColours gives k distinct colours", {
	expect_length(clusterColours(4), 4)
	expect_named(clusterColours(3), as.character(1:3))
	expect_length(unique(clusterColours(12)), 12)
})

test_that("plotDominance shows one cluster per cell", {
	m <- mapData()
	p <- plotDominance(m$data, m$cluster, cell_size = 10)
	expect_s3_class(p, "ggplot")
	expect_silent(ggplot2::ggplot_build(p))
	cells <- p$data[, c("lon_cell", "lat_cell")]
	expect_false(anyDuplicated(cells) > 0)
})

test_that("plotClusterShare gives shares summing to 1 per cell", {
	m <- mapData()
	p <- plotClusterShare(m$data, m$cluster, cell_size = 10)
	expect_s3_class(p, "ggplot")
	tot <- tapply(p$data$share, paste(p$data$lon_cell, p$data$lat_cell), sum)
	expect_equal(unname(as.numeric(tot)), rep(1, length(tot)))
})

test_that("plotClusterMap draws maps with and without profiles", {
	m <- mapData()
	p <- plotClusterMap(m$data, m$cluster, "CPUE", cell_size = 10, profiles = FALSE)
	expect_s3_class(p, "ggplot")
	expect_silent(ggplot2::ggplot_build(p))
	skip_if_not_installed("patchwork")
	for (v in c("CPUE", "mean_len", "mean_hbf")) {
		pp <- plotClusterMap(m$data, m$cluster, v, cell_size = 10, clusters = 1:2)
		expect_s3_class(pp, "patchwork")
	}
	expect_error(plotClusterMap(m$data[, -3], m$cluster, "CPUE"), "E")
})

test_that("a cluster has the same colour in every plot", {
	m <- mapData()
	cols <- clusterColours(3)
	dom <- ggplot2::ggplot_build(plotDominance(m$data, m$cluster, cell_size = 10))
	expect_true(all(dom$data[[length(dom$data)]]$fill %in% cols))
	ts <- temporalStability(rep(2000:2003, 100), m$cluster)
	expect_setequal(unique(ggplot2::ggplot_build(plotTemporalShare(ts))$data[[1]]$fill), cols)
	v <- plotClusterVar(m$data, c("mean_len", "mean_hbf"), m$cluster)$by_variable
	expect_setequal(unique(ggplot2::ggplot_build(v)$data[[1]]$fill), cols)
})

test_that("plotClusterMap() leaves out the excluded length sources", {
	m <- mapData()
	m$data$len_source <- rep(c("a", "b"), 200)
	p <- plotClusterMap(m$data, m$cluster, "mean_len", cell_size = 10, profiles = FALSE, len_exclude = "b")
	ref <- m$data$len_source == "a"
	q <- plotClusterMap(m$data[ref, ], m$cluster[ref], "mean_len", cell_size = 10, profiles = FALSE)
	expect_equal(p$data$value, q$data$value)
	expect_error(plotClusterMap(m$data[names(m$data) != "len_source"], m$cluster, "mean_len",
								len_exclude = "b"), "len_source")
})

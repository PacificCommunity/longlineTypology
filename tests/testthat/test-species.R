## Tests for the focal species, its growth parameters and the added tokens.

quick <- function(data, scenario = "sp_hbf_latabs", ...) {
	runClustering(data, scenario, sample_no = 100, kmeans_set = 2, max_k = 6, B = 5, nstart = 3,
				  verbose = FALSE, ...)
}
ALB <- c(Linf = 110, K = 0.4, t0 = -0.5)   # made-up values

test_that("growthParams() gives known species and asks for the others", {
	expect_named(growthParams("yft"), c("Linf", "K", "t0", "reference"))
	expect_true(all(c("yft", "alb") %in% growthParams()$species))
	for (sp in growthParams()$species) expect_true(is.finite(vbAgeMonths(80, growthParams(sp))))
	expect_error(growthParams("xyz"), "No growth parameters for species 'xyz'")
	expect_error(vbAgeMonths(100, c(Linf = 110, K = 0.4)), "growth needs")
	expect_equal(vbAgeMonths(50, ALB), (-0.5 - log(1 - 50 / 110) / 0.4) * 12)
})

test_that("species sets the order, CPUE and length weights, and is saved", {
	m <- mockLonglineData()
	y <- quick(m)
	a <- quick(m, species = "alb", growth = ALB)
	expect_identical(a$cluster_k, y$cluster_k)          # same clusters, other order
	expect_identical(a$cluster_order_by, "alb_w")
	k  <- names(a$kmeans_full)[1]
	ro <- a$cluster_reorder[[k]]
	d  <- clusterData(a, m)
	tot <- tapply(d$alb_w, a$cluster_k[[paste0("cluster_k", k)]], sum)
	expect_equal(ro$alb_w, as.numeric(sort(tot, decreasing = TRUE)))

	bd <- breakpointData(a, k, m, verbose = FALSE)
	expect_message(ts <- aggregateClusterTimeSeries(bd), "alb_n / E")
	i  <- bd$cluster == 1 & format(bd$date, "%Y-%m") == "2000-06"
	expect_equal(ts$CPUE[ts$cluster == 1 & format(ts$date, "%Y-%m") == "2000-06"],
				 sum(bd$alb_n[i]) / sum(bd$E[i]))
	cl <- clusterLabels(a, k)
	expect_equal(plotClusterMap(d, cl, "CPUE", profiles = FALSE)$data$value,
				 plotClusterMap(m[m$hbf_outlier == "valid", ], cl, "CPUE", profiles = FALSE,
				 				species = "alb")$data$value)
})

test_that("the results follow the species whatever its name", {
	m <- mockLonglineData()
	r <- m
	names(r) <- sub("^yft_", "xyz_", names(r))
	tok <- list(xyz = "xyz_fraction")
	y <- quick(m, "yft_bet_alb_oth_hbf")
	x <- quick(r, "xyz_bet_alb_oth_hbf", species = "xyz", tokens = tok, growth = growthParams("yft"))
	expect_identical(unname(as.list(x$cluster_k)), unname(as.list(y$cluster_k)))
	k <- names(x$kmeans_full)[1]
	expect_identical(clusterLabels(x, k), clusterLabels(y, k))
	sx <- aggregateClusterTimeSeries(breakpointData(x, k, r, verbose = FALSE), verbose = FALSE)
	sy <- aggregateClusterTimeSeries(breakpointData(y, k, m, verbose = FALSE), verbose = FALSE)
	expect_equal(sx, sy, ignore_attr = "species")
})

test_that("the user is warned about the focal species", {
	m <- mockLonglineData()
	run <- function(...) suppressMessages(utils::capture.output(
		runClustering(m, "sp", sample_no = 50, kmeans_set = 1, max_k = 4, B = 3, nstart = 2, ...)))
	expect_warning(run(), "Focal species: yft.*mean_len must be the length of yft.*Linf = 150.3")
	expect_warning(run(species = "bet"), "growth parameters must be those of bet")
	expect_error(quick(m, species = "swo"), "swo_n")
	expect_error(quick(m, species = c("yft", "alb")), "one species code")
	expect_error(quick(m, growth = c(Linf = 1)), "growth needs")
})

test_that("reports need growth parameters for a species without known ones", {
	m <- mockLonglineData()
	a <- quick(m, species = "bet")
	expect_null(a$growth)
	expect_error(breakpointReport(a, k = names(a$kmeans_full)[1], data = m), "No growth parameters")
	expect_error(suppressMessages(clusterReport(a, m, sections = "breakpoints")), "No growth parameters")
})

test_that("files saved without a species are read as yellowfin", {
	m <- mockLonglineData()
	d <- quick(m)
	d$species <- d$growth <- d$tokens <- NULL
	expect_identical(attr(clusterData(d, m), "species"), "yft")
	expect_equal(longlineTypology:::.diagGrowth(d)$Linf, 150.3)
})

# ---- tokens ------------------------------------------------------------------

test_that("selectScenario() accepts added tokens and checks them", {
	tok <- list(soak = "soak_time", env = c("sst", "chl"))
	expect_equal(selectScenario("yft_soak_env", tok), c("yft_fraction", "soak_time", "sst", "chl"))
	expect_error(selectScenario("yft_soak"), "soak")
	expect_error(selectScenario("yft", list("soak_time")), "named list")
	expect_error(selectScenario("yft", list(soak_t = "x")), "Token names")
	expect_error(selectScenario("yft", list(hbf = "x")), "already used")
})

test_that("added variables are used, converted, filtered and saved", {
	m <- mockLonglineData()
	m$soak  <- as.numeric(seq_len(nrow(m)) %% 7)
	m$night <- m$latitude > -10
	m$soak[1:20] <- NA
	tok <- list(soak = "soak", night = "night", gear = "flag")
	p <- prepareClusterData(m, "sp_soak_night", tokens = tok)
	expect_equal(nrow(p), nrow(m) - 20)
	expect_type(p$night, "integer")
	expect_equal(nrow(prepareClusterData(m, "sp_night", tokens = tok)), nrow(m))   # soak not used
	expect_error(prepareClusterData(m, "sp_gear", tokens = tok), "not numeric")
	expect_error(prepareClusterData(m, "sp_x", tokens = list(x = "absent")), "absent")

	d <- quick(m, "sp_soak_night", tokens = tok)
	expect_true(all(c("soak", "night") %in% d$pca_select))
	dat <- clusterData(d, m)                  # tokens read from the diagnostics
	expect_silent(pcaScores(d, dat))
	expect_message(suppressWarnings(utils::capture.output(
		runClustering(m, "sp_soak", tokens = tok, sample_no = 50, kmeans_set = 1, max_k = 4, B = 3))),
		"Added variable soak: 20 of")
})

test_that("a species added with tokens gets its fraction", {
	m <- mockLonglineData()
	m$swo_n <- 5
	p <- prepareClusterData(m, "yba_swo", tokens = list(swo = "swo_fraction"))
	expect_equal(rowSums(p[, c("yft_fraction", "bet_fraction", "alb_fraction", "swo_fraction")]),
				 rep(1, nrow(p)), ignore_attr = TRUE)
	expect_equal(nSpeciesComponents("yba_swo", tokens = list(swo = "swo_fraction")), 3)
	expect_error(prepareClusterData(m[names(m) != "swo_n"], "yba_swo", tokens = list(swo = "swo_fraction")),
				 "swo_n")
})

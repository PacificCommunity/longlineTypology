## Tests for R/clusterTables.R.

tabData <- function() data.frame(
	flag = c("A", "A", "B", "C"), E = c(10, 30, 40, 20),
	ymd = as.Date(c("2000-01-15", "2005-01-15", "2010-01-15", "2011-01-15")),
	yft_n = c(1, 3, 0, 2), swo_n = c(1, 3, 10, NA), yft_n_est = 99, total_n = 99,
	mean_hbf = c(10, 20, 30, 40), hbf_outlier = c("valid", "above_threshold", "valid", "valid"))

test_that("clusterTable() describes each cluster, for any species", {
	tab <- clusterTable(tabData(), c(1, 1, 2, 2))
	expect_equal(tab$rows, c(2, 2))
	expect_equal(tab$effort, c(40, 60))
	expect_equal(tab$effort_pct, c(40, 60))
	expect_equal(tab$catch_n, c(8, 12))                      # yft and swo only
	expect_equal(tab$swo_pct, c(50, 100 * 10 / 12))
	expect_equal(tab$year_max, c(2005, 2011))
	expect_equal(tab$hbf_median, c(10, 35))                  # valid HBF only
	expect_false(any(c("len_median", "total_pct") %in% names(tab)))
	expect_error(clusterTable(tabData(), 1:3), "rows")
})

test_that("clusterGroupTable() gives shares summing to 100 per cluster", {
	tab <- clusterGroupTable(tabData(), c(1, 1, 2, 2))
	expect_equal(colSums(tab[, -1]), c(`1` = 100, `2` = 100, all = 100))
	expect_equal(tab[["2"]][tab$flag == "B"], 100 * 40 / 60)
	expect_equal(tab$all[tab$flag == "A"], 40)
	top <- clusterGroupTable(tabData(), c(1, 1, 2, 2), weight = NULL, top_n = 1)
	expect_equal(top$flag, c("A", "other"))
	expect_equal(top[["1"]], c(100, 0))
})

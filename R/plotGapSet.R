#' Overlay the gap profiles from a set of replicates and show the selection rule
#'
#' Left panel: gap profile of each replicate, with the mean profile and mean
#' standard error in red. Right panel: the Tibshirani (2001) SE-max criterion
#' `Gap(k) - (Gap(k+1) - SE.factor * s(k+1))`; the selected k of each
#' replicate is the first k where it is >= 0 (red dots), or the largest k
#' tested if there is none, as in [selectK()].
#'
#' @param gap_stat list of gap tables (e.g. `diagnostics$gap_stat` from
#'   [runClustering()]); each element needs columns `gap` and `SE.sim`
#'   with rownames giving k.
#' @param SE.factor as passed to cluster::maxSE(); 1 matches customKmeans().
#' @param file optional png path; if NULL, draws to the current device.
#' @return invisibly, the selected k per replicate and their frequency table.
#'
#' @examples
#' x <- rbind(matrix(rnorm(100, sd = 0.3), ncol = 2),
#'            matrix(rnorm(100, mean = 4, sd = 0.3), ncol = 2))
#' plotGapSet(lapply(1:3, function(i) fastClusGap(x, K.max = 5, B = 10, verbose = FALSE)))
#' @export
plotGapSet <- function(gap_stat, SE.factor = 1, file = NULL) {
  if (!is.null(file)) grDevices::png(file, 1100, 520, res = 110)
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.6, 1))
  ks <- as.integer(rownames(gap_stat[[1]]))
  G  <- sapply(gap_stat, function(d) d[, "gap"])
  S  <- sapply(gap_stat, function(d) d[, "SE.sim"])

  ## panel 1 -- the gap curves themselves
  graphics::matplot(ks, G, type = "l", lty = 1, col = "#00000030", lwd = 1.5,
          xlab = "k", ylab = "Gap(k)", main = sprintf("Gap profiles, %d replicates", length(gap_stat)))
  graphics::lines(ks, rowMeans(G), col = "firebrick", lwd = 2.5)
  graphics::arrows(ks, rowMeans(G) - rowMeans(S), ks, rowMeans(G) + rowMeans(S),
         angle = 90, code = 3, length = 0.03, col = "firebrick")

  ## panel 2 -- the Tibshirani rule made explicit.
  ## Selected k = FIRST k with  Gap(k) - (Gap(k+1) - SE.factor*s_{k+1})  >= 0
  D <- G[-nrow(G), , drop = FALSE] -
       (G[-1, , drop = FALSE] - SE.factor * S[-1, , drop = FALSE])
  graphics::matplot(ks[-length(ks)], D, type = "l", lty = 1, col = "#00000030", lwd = 1.5, xlim = range(ks),
          xlab = "k", ylab = "Gap(k) - [Gap(k+1) - s(k+1)]",
          main = "Selection: first k >= 0")
  graphics::abline(h = 0, col = "firebrick", lwd = 2, lty = 2)
  sel <- apply(D, 2, function(z) { i <- which(z >= 0); if (length(i)) ks[i[1]] else max(ks) })
  graphics::points(sel, rep(0, length(sel)), pch = 19, col = "firebrick", cex = 1.1)
  graphics::par(op); if (!is.null(file)) grDevices::dev.off()
  invisible(list(selected = sel, table = table(sel, useNA = "ifany")))
}


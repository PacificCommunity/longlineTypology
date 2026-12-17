# longlineTypology

<!-- badges: start -->
[![R-CMD-check](https://github.com/PacificCommunity/longlineTypology/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/PacificCommunity/longlineTypology/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

longlineTypology builds a typology of longline fisheries: it groups
fisheries records into clusters of similar fishing strategy (species
composition, hooks between floats, fish length, area) with a PCA followed by
k-means, the number of clusters being chosen with the gap statistic. It is
designed for effort and catch, and length-frequency data in the format produced
by the [seafisheries](https://github.com/PacificCommunity/seafisheries) package,
though any data in that format can be used (see [Input data](#input-data)).

## Installation

Install the version from GitHub. Use `build_vignettes = TRUE` to
be able to open the vignette after installation:

``` r
# install.packages("remotes")
remotes::install_github("PacificCommunity/longlineTypology", build_vignettes = TRUE)
```

## Vignettes

``` r
vignette("longlineTypology")   # getting started: from a data file to the reports
vignette("clusters")           # the clustering method, step by step
```

If R says the vignette is not found, the package was installed without
`build_vignettes = TRUE`. The sources are in the `vignettes/` folder.

## Input data

One row per set, or per vessel, month and cell, with these columns:

| Column | Content | Needed for |
|--------|---------|------------|
| `ymd` | date (`Date`) | everything |
| `yft_n`, `bet_n`, `alb_n`, `skj_n`, `oth_n` | catch in number, any species as `<species>_n` | species tokens of the scenario, CPUE of the focal species |
| `yft_w` | catch in weight of the focal species, `<species>_w` | order of the clusters (default) |
| `E` | effort | reports, CPUE |
| `latitude`, `longitude` | position (longitude 0 to 360) | reports, `lat`, `lon` |
| `latAbs` | absolute latitude | `latabs` |
| `mean_hbf`, `hbf_outlier` | hooks between floats; `"valid"` marks the values used | reports, `hbf` |
| `mean_len`, `len_source` | mean length (cm) of the focal species, and its origin | reports, `len` |
| `flag` | flag of the vessel | reports |

`mockLonglineData()` gives an example. Missing lengths, and lengths with
`len_source == "imputed"`, are left out. Every other length is used, and the
origins are printed; leave more out with `len_exclude`, e.g. `len_exclude = "aggregated_allyear"`, in `runClustering()`,
`clusterReport()` or `breakpointReport()`.

## Focal species

`runClustering(species = "yft")` sets the species used for the order of the
clusters, the CPUE and the weights of the mean length maps. `mean_len` must be
the length of this species. The breakpoint analysis also needs its growth
parameters: `growthParams()` lists those of the package, otherwise give them with
`growth = c(Linf = , K = , t0 = )`.

## Your own variables

A scenario is made of tokens (`?selectScenario`). `tokens` adds new ones for any
numeric column of the data:

``` r
runClustering("data.RDS", "sp_hbf_soak", tokens = list(soak = "soak_time"))
```

See `vignette("longlineTypology")` for other examples.

## Mock data

`mockLonglineData()` simulates operational longline data in the `seafisheries`
format, from four fishing strategies (tropical shallow, tropical deep,
subtropical albacore, temperate mixed). Column `mock_strategy` gives the
strategy behind each row, to compare with the clusters found.

``` r
library(longlineTypology)

mock    <- mockLonglineData()                    # small: 3 rows per strategy and month
mock_bp <- mockLonglineData(breakpoints = TRUE)  # 25 rows per strategy and month, with planted changes
attr(mock_bp, "events")                          # what was planted, where and when
```

With `breakpoints = TRUE`, six changes are planted, one for each label of the
breakpoint analysis (`mockEvents()` lists them, see also `?mockLonglineData`):

| Change | Strategy | Start | Expected label |
|--------|----------|-------|----------------|
| CPUE drop in every strategy | all | 1995 | `common` |
| strong year class (small fish, more catch) | tropical deep | 2008 | `transient` in mean length (the CPUE increase is labelled `unexplained`) |
| mean length +15 cm over 6 years | subtropical albacore | 2001 | `gradual` |
| same flags fish 25 degrees further east, catch rate x 2.5 | temperate mixed | 2005 | `relocation` |
| CPUE drop to 35 % in one month | tropical shallow | 2010 | `unexplained` |
| three temperate flags switch to the albacore strategy | temperate mixed to subtropical albacore | 2014 | `switch` |

Cluster numbers follow the clustering (ordered by the catch of the focal species), not the
order of the strategies. The analysis also finds a few changes that were not
planted: false alarms of the method on autocorrelated series. The strategies are
more distinct than real ones: the mock data show how to use the package, not how
the method copes with overlapping fisheries.

## Basic example

Run the clustering on the small mock dataset, then make a PDF report of the
diagnostics. Small settings, so it runs in about a minute.

``` r
library(longlineTypology)

saveRDS(mockLonglineData(), "mock.RDS")

# 1. Clustering: writes mock_outputs/cluster_diagnostics.RDS
diag <- runClustering("mock.RDS", scenario = "sp_hbf_latabs", outdir = "mock_outputs",
                      sample_no = 500, max_k = 10)

# 2. Report: reloads the data from the path stored in the diagnostics
clusterReport("mock_outputs/cluster_diagnostics.RDS", k = 4, output_file = "mock_report.pdf")
```

## Breakpoint example

The same steps on the mock data with planted changes (with 3 components, so that
the four simulated strategies come out as K = 4), then the breakpoint
report for K = 4: all cluster series with the changes found, and a detailed
section for each change labelled `switch`, `unexplained` or `ambiguous`.

``` r
saveRDS(mockLonglineData(breakpoints = TRUE), "mock_bp.RDS")

diag_bp <- runClustering("mock_bp.RDS", scenario = "sp_hbf_latabs", outdir = "mock_bp_outputs",
                         n_pc = 3, sample_no = 1000, kmeans_set = 5, max_k = 8, B = 10)

clusterReport(diag_bp, k = 4, output_file = "mock_bp_cluster_report.pdf")
breakpointReport(diag_bp, k = 4, output_file = "mock_bp_breakpoint_report.pdf")

# every change, with a detailed section for each
breakpointReport(diag_bp, k = 4, cards = "all", output_file = "mock_bp_all_changes.pdf")
```

## Notes

- `scenario` selects the clustering variables (see `?selectScenario`): e.g.
  `sp` = yellowfin, bigeye, albacore and other species fractions, `hbf` = hooks
  between floats, `latabs` = absolute latitude.
- The clustering uses the first 4 principal components by default (`n_pc`); see
  `vignette("clusters")`.
- The default `sample_no` (20000) is sized for real data; lower it for small
  datasets such as the mock data.
- Give `runClustering()` the **path** to the data file, so the reports can find
  the data again. If the data were given as a data frame, or the file has
  moved, pass the data to the report: `clusterReport(diag, data = "new/path.RDS")`.
- The reports need `rmarkdown` and a LaTeX installation (e.g.
  `tinytex::install_tinytex()`); the variable importance section also needs
  `randomForest`.
- Choose the report sections and values of K with
  `clusterReport(diag, sections = c("pca", "gap"), k = 4)`.
- `breakpointReport()` takes one K at a time; `manual =` adds an inspection of
  any cluster, variable and date, whether or not a change was found there.

The plots of the reports are also available as functions (`plotPCA()`,
`plotGapSet()`, `plotVarImportance()`, `plotClusterVar()`,
`plotClusterBreakpoints()`), e.g.:

``` r
dat <- clusterData(diag)                       # the clustered data
plotGapSet(diag$gap_stat)
plotClusterVar(dat, diag$pca_select, clusterLabels(diag, k = 4))
clusterTable(dat, clusterLabels(diag, k = 4))  # size, catch, HBF, length and latitude
```

## Citation

`citation("longlineTypology")` gives the reference of the package. The method is
described in the manuscript "A typology of tuna longline fisheries for use in
population dynamics models".

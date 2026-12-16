## R/species.R -- focal species of the analyses and its growth parameters.


## Growth parameters known to the package, one row per species: von Bertalanffy
## Linf (cm), K (per year) and t0 (years). Add a row to add a species.
.GROWTH <- data.frame(
	species = c("yft", "alb"),
	Linf    = c(150.3, 104.52),
	K       = c(0.442, 0.40),
	t0      = c(-0.244, -0.49),
	reference = c("Farley et al. (2020), western and central Pacific Ocean, WCPFC-SC16-2020/SA-WP-02",
				  "Williams et al. (2012), South Pacific Ocean, both sexes, PLoS ONE 7(6): e39318"),
	stringsAsFactors = FALSE)


#' Growth parameters of a species
#'
#' Parameters of the von Bertalanffy growth curve
#' `L(a) = Linf * (1 - exp(-K * (a - t0)))`. The breakpoint analysis uses them
#' to turn the mean length of a cluster into an age, its timescale for a fast
#' or a slow change ([vbAgeMonths()]). They are not used by the clustering.
#'
#' Lengths are fork lengths. A cluster whose mean length is at or above `Linf`
#' has no age, and its changes are labelled `no_timescale`: more likely for a
#' species with a low `Linf`, such as albacore.
#'
#' For a species that is not in the table, give your own values to the
#' `growth` argument of [runClustering()] (saved with the clustering), or of
#' [clusterReport()], [breakpointReport()] and the breakpoint functions, as a
#' named vector: `growth = c(Linf = , K = , t0 = )`. An element `reference`
#' can be added in a list, and is then written in the breakpoint report.
#'
#' @references Farley, J., Krusic-Golub, K., Eveson, P., Clear, N.,
#'   Roupsard, F., Sanchez, C., Nicol, S. and Hampton, J. (2020). Age and
#'   growth of yellowfin and bigeye tuna in the western and central Pacific
#'   Ocean from otoliths. WCPFC-SC16-2020/SA-WP-02, Western and Central
#'   Pacific Fisheries Commission.
#'
#'   Williams, A.J., Farley, J.H., Hoyle, S.D., Davies, C.R. and Nicol, S.J.
#'   (2012). Spatial and sex-specific variation in growth of albacore tuna
#'   (*Thunnus alalunga*) across the South Pacific Ocean. PLoS ONE 7(6):
#'   e39318.
#'
#' @param species Species code, e.g. `"yft"`. `NULL` (default) returns the
#'   table of all species.
#'
#' @return A list with `Linf` (cm), `K` (per year), `t0` (years) and
#'   `reference`, or the table (a data frame) when `species` is `NULL`. Stops
#'   if the species is not in the table.
#'
#' @examples
#' growthParams()
#' growthParams("yft")$Linf
#'
#' @family species
#' @export
growthParams <- function(species = NULL) {
	if (is.null(species)) return(.GROWTH)
	i <- match(species, .GROWTH$species)
	if (is.na(i))
		stop("No growth parameters for species '", species, "' in growthParams(). Give them: ",
			 "growth = c(Linf = , K = , t0 = ), with Linf in cm, K per year and t0 in years.",
			 call. = FALSE)
	as.list(.GROWTH[i, c("Linf", "K", "t0", "reference")])
}


# ---- internal helpers ------------------------------------------------------

.checkSpecies <- function(species) {
	if (!is.character(species) || length(species) != 1 || is.na(species) ||
		!grepl("^[A-Za-z0-9]+$", species))
		stop("species must be one species code, e.g. \"yft\" for the columns yft_n and yft_w")
	species
}

## Focal species: the given one, or the one attached to `x` by breakpointData()
## or aggregateClusterTimeSeries(), or "yft".
.speciesOf <- function(species, x = NULL) {
	if (is.null(species)) species <- attr(x, "species")
	.checkSpecies(if (is.null(species)) "yft" else species)
}

## Species of a dataset: the columns <species>_n, except total_n.
.speciesCodes <- function(data)
	setdiff(sub("_n$", "", grep("^[A-Za-z0-9]+_n$", names(data), value = TRUE)), "total")

## Catch column of a species in number; stops if the data do not have it.
.catchCol <- function(data, species) {
	col <- paste0(species, "_n")
	if (!col %in% names(data)) stop("species '", species, "': no column '", col, "' in the data")
	col
}

## Growth given by the user as a list with Linf, K, t0 and reference.
.checkGrowth <- function(growth) {
	growth <- as.list(growth)
	need <- c("Linf", "K", "t0")
	ok <- all(need %in% names(growth)) &&
		all(vapply(growth[need], function(x) is.numeric(x) && length(x) == 1 && is.finite(x), logical(1)))
	if (!ok || growth$Linf <= 0 || growth$K <= 0)
		stop("growth needs three numbers: c(Linf = (cm), K = (per year), t0 = (years))", call. = FALSE)
	c(growth[need], reference = if (is.null(growth$reference)) "given by the user" else growth$reference)
}

## Focal species of a clustering ("yft" for files saved without it).
.diagSpecies <- function(diagnostics)
	if (is.null(diagnostics$species)) "yft" else diagnostics$species

## Growth of a report: the given one, the one saved with the clustering, or
## the one of growthParams() for the species.
.diagGrowth <- function(diagnostics, growth = NULL) {
	if (is.null(growth)) growth <- diagnostics$growth
	.checkGrowth(if (is.null(growth)) growthParams(.diagSpecies(diagnostics)) else growth)
}

## What the results need from the data for the focal species.
.speciesText <- function(species, growth = NULL) {
	paste0("Focal species: ", species, ". CPUE, cluster order and length weights use ", species, "_n and ",
		   species, "_w. For coherent results, mean_len must be the length of ", species,
		   if (is.null(growth)) paste0(", and the growth parameters must be those of ", species, ".") else
			   sprintf(", and the growth parameters used (Linf = %g cm, K = %g per year, t0 = %g years; %s) must be those of %s.",
					   growth$Linf, growth$K, growth$t0, growth$reference, species))
}

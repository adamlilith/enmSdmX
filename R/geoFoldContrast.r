#' Assign geographically-distinct k-folds to background/absence sites
#'
#' This function generates geographically-distinct cross-validation folds, or "geo-folds" of background or absence sites (i.e., "contrast" sites). Each contrast site is assigned to a fold based on the fold of the presence site that is closest. Typically, this function is run after [geoFold()] is run to assign presences to folds.
#'
#' @param contrast	A "spatial points" object representing contrast sites:
#' * A SpatVector or sf vector with points
#' * A data.frame or matrix: Points will be assumed to have the WGS84 coordinate system (i.e., unprojected), and contrastLongLat should denote the columns with coordinates.
#' @param pres 		A "spatial points" object representing presence sites:
#' * A SpatVector or sf vector with points
#' * A data.frame or matrix: Points will be assumed to have the WGS84 coordinate system (i.e., unprojected), and presLongLat should denote the columns with coordinates.
#' @param presFolds		Numeric vector: These provide the folds to which pres are assigned. There must be one value per point in pres.
#' @param contrastLongLat,presLongLat 	Character or integer vector: A character or integer vector specifying the columns in contrast and pres corresponding to longitude and latitude (in that order). The default is to assume that the first two columns in contrast represent coordinates. These are ignored if contrast or pres are a SpatVector or an sf object.
#' @param ... Additional arguments (unused)
#'
#' @return A vector of integers the same length as the number of points in contrast. Each integer indicates which fold a point in contrast belongs to.
#'
#' @seealso [geoFold()]
#'
#' @example man/examples/geoFold_examples.r
#' 
#' @export
geoFoldContrast <- function(
	contrast,
	pres,
	presFolds,
	contrastLongLat = 1:2,
	presLongLat = 1:2,
	...
) {

	if (!inherits(contrast, c('SpatVector', 'sf'))) contrast <- sf::st_as_sf(contrast, coords=contrastLongLat, crs=getCRS('wgs84'))
	if (!inherits(pres, c('SpatVector', 'sf'))) pres <- sf::st_as_sf(pres, coords=presLongLat, crs=getCRS('wgs84'))
	
	if (!inherits(contrast, 'sf')) contrast <- sf::st_as_sf(contrast)
	if (!inherits(pres, 'sf')) pres <- sf::st_as_sf(pres)
	
	dists <- sf::st_distance(contrast, pres)
	dists <- -1 * dists # necessary for max.col()

	closest <- max.col(dists)

	# closest <- apply(dists, 1L, which.min)
	# closest <- apply(dists, 1L, which.min)

	presFolds[closest]
	
}

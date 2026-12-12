#' Convert SpatVector to Spatial*
#' 
#' This function converts a SpatVector object from the **terra** package to a Spatial object of the appropriate class (SpatialPoints, SpatialPointsDataFrame, SpatialPolygons, or SpatialPolygonsDataFrame) from the **sp** package. Note that **sp** is to be retired in 2023, so this function is to be come useful only for legacy applications.
#'
#' @param x		SpatVector object.
#' @return Object of class Spatial.
#' @examples
#'
#' library(terra)
#' f <- system.file('ex/lux.shp', package='terra')
#' v <- vect(f)
#' spat <- spatVectorToSpatial(v)
#' class(spat)
#'
#' @export
spatVectorToSpatial <- function(x) {

	if (FALSE) sp::SpatialPointsDataFrame(x) # need to avoid "package not used" devtools::check() issue
	
	x <- sf::st_as_sf(x)
	x <- sf::as_Spatial(x)
	x

}

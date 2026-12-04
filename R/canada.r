#' @name canada
#'
#' @title Vector outline of Canada
#'
#' @description This SpatVector represents the outline of Canada in WGS84 (unprojected) coordinates. This is the "low resolution" (less accurate) version from GADM.
#'
#' @docType data
#'
#' @format An object of class 'SpatVector'.
#'
#' @keywords Canada
#'
#' @source [Database of Global Administrative Areas (GADM)](https://gadm.org/index.html)
#' 
#' @examples
#'
#' library(terra)
#' canFile <- system.file('extdata', 'canada_level0_gadm41.gpkg', package='enmSdmX')
#' canada <- vect(canFile)
#' plot(canada)
#'
NULL

#' Extract "most conservative" environments from points and/or polygons
#'
#' This function implements the "nearest environmental point" method (Smith et al. 2023) to enable the use of occurrence records geolocated only to a general place (e.g., a country or province), along with occurrences georeferenced with little error.  The function returns environments from a set of precisely-geolocated points plus the environment associated with each imprecise record.
#'
#' @param rasts	A SpatRaster or "stack" of SpatRasters. Please also see argument pca.
#' @param pts A set of spatial points of class SpatVector or sf.
#' @param polys A set of spatial polygons of class SpatVector or sf.
#' @param centerFrom Indicates how to locate the "reference" centroid used to identify single points on each polygon. This is only relevant if both pts and polys are specified.
#' * 'pts': The default is to use the environmental centroid of pts, which finds the centroid of pts, then finds the location on the border of each polygon closest to this centroid.
#' * 'polys': This option will first calculate the environmental centroid of each polygon, then the centroid of these points, and then find the location on the border of each polygon closest to this point.
#' * 'both': This option first calculates the environmental centroid of each polygon, then finds the joint centroid of these points plus of pts, and lastly locates on the border of each polygon the point closest to this grand centroid.
#' @param pca If TRUE (default) and there is more than one raster specified in rasts, then a principal components analysis (PCA) is applied to the values of the rasters before finding the closest points. The returned values are those of the original rasters and the PC scores.
#' @param numPcs The number of PC axes used to find environmental centroids. This is only used if pca is TRUE. By default, all axes are used.
#' @param center,scale Settings for [stats::prcomp()]. These indicate if, when calculating the PCA, variables should first be centered and scaled (both TRUE by default). If the values in rasts are not of the same units, this should almost always be TRUE. They are ignored if pca is FALSE.
#' @param rule Determines how to identify the single environmental point to associate with each polygon. Options include:
#' * 'nearest' (default): Returns the environmental point *closest* to the centroid (i.e., the "nearest environmental point").
#' * 'farthest': Returns the environmental point *farthest* from the centroid (i.e., opposite of the "nearest" point)
#' @param na.rm If TRUE (default), ignore NAs when extracting from rasters (e.g., if a point or polygon falls onto an NA cell). If FALSE, then any NAs that overlap a point or polygon will result in an error.
#' @param out Determines what is returned. Only used if both pts and polys are provided.
#' * 'both' (default): Returns all environmental points. If *n* is the number of points in pts and *m* the number of polygons in polys, then the first n rows in the returned data frame refer to the environments of the pts and the subsequent *m* to each poly.
#' * 'pts': Returns the environmental values associated with each point.
#' * 'polys': Returns the environmental values on each poly polygon closest to the given center.
#'
#' @details This function locates a set of points from the environments covered by each polygon using the following procedure, the details of which depend on what arguments are specified:
#' * Only pts is specified: Environments are taken directly from the locations of pts in environmental space.
#' * Only polys is specified: Environments are taken from the closest environment of all the environments associated with each each polygon that is closest to the environmental centroid of the environmental centroids of the polygons (that may be confusing, but it is not a typo).
#' * pts and polys are specified: Environments are taken from the locations of pts plus the environment from each polygon closest to the environmental centroid of pts. By default, the function uses the environmental centroid of the precise occurrences in step (1), but this can be changed to the environmental centroid of the centroids of the polygons or the environmental centroid of the points defined by the union of precise occurrence points plus the environmental centroids of the polygons.
#'
#' The function can alternatively return the points on the vertices of the MCP, or points on the input polygons closest to the reference centroid.
#'
#' @return A data frame.
#'
#' @references
#' Smith, A.B., Murphy, S.J., Henderson, D., and Erickson, K.D. 2023. Including imprecisely georeferenced specimens improves accuracy of species distribution models and estimates of niche breadth.  *Global Ecology and Biogeography* In press. Open access pre-print: \doi{10.1101/2021.06.10.447988}
#'
#' @seealso [nearestGeogPoints()] for the "nearest geographic point" method, a related approach for geographic space.
#'
#' @example man/examples/nearestEnvPoints_example.r
#'
#' @export
nearestEnvPoints <- function(
	rasts,
	pts = NULL,
	polys = NULL,
	centerFrom = 'pts',
	pca = TRUE,
	numPcs = 3,
	center = TRUE,
	scale = TRUE,
	rule = 'nearest',
	na.rm = TRUE,
	out = 'both'
) {

	if (inherits(rasts, c('Raster', 'RasterStack', 'RasterBrick'))) {
		warning('Please note that support for the "raster" package will be deprecated in future releases.')
		rasts <- terra::rast(rasts)
	}

	# PCA
	if (pca) {
		numPcs <- min(numPcs, terra::nlyr(rasts))

		env <- as.data.frame(rasts)
		pcModel <- stats::prcomp(env, center=center, scale.=scale)
		rastsPcs <- terra::predict(rasts, pcModel)
		rasts <- c(rasts, rastsPcs)

		vars <- paste0('PC', 1L:numPcs)
	} else {
		vars <- names(rasts)
	}

	if (!is.null(pts)) {
		if (!inherits(pts, 'SpatVector')) pts <- terra::vect(pts)
		envPts <- terra::extract(rasts, pts)
		envPts$ID <- paste0('point ', envPts$ID)
	}
	if (!is.null(polys)) {
		if (!inherits(polys, 'SpatVector')) polys <- terra::vect(polys)
		envPolys <- terra::extract(rasts, polys)
		envPolys$ID <- paste0('poly ', envPolys$ID)
	}

	### calculate centroid
	if (is.null(pts) & is.null(polys)) {
		stop('Either "polys", "pts", or both must be specified.')
	} else if (!is.null(pts) & is.null(polys)) {
		output <- envPts
	} else if (is.null(pts) & !is.null(polys)) {

		# centroid and distances to centroid
		centroid <- colMeans(envPolys[ , vars], na.rm = na.rm)
		dists <- sweep(envPolys[ , vars, drop=FALSE], 2, centroid)
		dists <- dists^2
		dists <- rowSums(dists)
		# dists <- sqrt(dists) # skipping bc unnecessary to find closest point

		# for each polygon environment, get nearest to centroid
		output <- data.frame()
		ids <- unique(envPolys$ID)
		for (id in ids) {

			theseDists <- dists[envPolys$ID == id]
			closest <- if (rule == 'nearest') {
				which.min(theseDists)
			} else if (rule == 'farthest') {
				which.max(theseDists)
			} else {
				stop('Argument "rule" must be either "nearest" or "farthest".')
			}
			thisEnvPolys <- envPolys[envPolys$ID == id, , drop=FALSE]
			nearestPolyEnv <- thisEnvPolys[closest, , drop=FALSE]
			output <- rbind(output, nearestPolyEnv)

		}

	} else {

		env <- if (centerFrom == 'pts') {
			envPts
		} else if (centerFrom == 'polys') {
			envPolys
		} else {
			rbind(envPts, envPolys)
		}

		# centroid and distances to centroid
		centroid <- colMeans(env[ , vars], na.rm = na.rm)

		dists <- sweep(envPolys[ , vars, drop=FALSE], 2L, centroid)
		dists <- dists^2
		dists <- rowSums(dists)
		# dists <- sqrt(dists) # skipping bc unnecessary to find closest point

		# nearest polygon environments to centroid
		nearestPolyEnvs <- data.frame()
		ids <- unique(envPolys$ID)
		for (id in ids) {

			theseDists <- dists[envPolys$ID == id]
			closest <- if (rule == 'nearest') {
				which.min(theseDists)
			} else if (rule == 'farthest') {
				which.max(theseDists)
			} else {
				stop('Argument "rule" must be either "nearest" or "farthest".')
			}
			thisEnvPolys <- envPolys[envPolys$ID == id, , drop=FALSE]
			thisNearestPolyEnv <- thisEnvPolys[closest, , drop=FALSE]
			nearestPolyEnvs <- rbind(nearestPolyEnvs, thisNearestPolyEnv)

		}

		output <- if (out == 'both') {
			rbind(envPts, nearestPolyEnvs)
		} else if (out == 'polys') {
			nearestPolyEnvs
		} else if (out == 'pts') {
			envPts
		} else {
			stop('Argument "out" must be one of "both", "polys", or "pts".')
		}

	} # if both points and polys exist

	if (na.rm) output <- output[stats::complete.cases(output), , drop=FALSE]
	rownames(output) <- NULL
	output

}

#' enmSdmX: Species distribution modeling and ecological niche modeling
#'
#' Tools for implementing species distribution models and ecological niche models, including: bias correction, spatial cross-validation, model evaluation, raster interpolation, biotic "velocity" (speed and direction of movement of a "mass" represented by a raster), and tools for using spatially imprecise records. The heart of the package is a set of "training" functions which automatically optimize model complexity based number of available occurrences. These algorithms include MaxEnt, MaxNet, boosted regression trees/gradient boosting machines, generalized additive models, generalized linear models,	natural splines, and random forests. To enhance interoperability to and from other packages, the package does not create any new classes. The package works with PROJ6 geodetic objects and coordinate reference systems.\cr \cr
#'
#' Create an issue on [GitHub](https://github.com/adamlilith/enmSdmX/issues).
#'
#' @details
#' @section Using imprecisely-georeferenced occurrences:
#' 		[coordImprecision()]: Coordinate imprecision \cr
#' 		[nearestEnvPoints()]: Extract "most conservative" environments from points and/or polygons \cr
#' 		[nearestGeogPoints()]: Create a minimum convex polygon from a set of spatial polygons and/or points \cr
#'
#' @section Data preparation:
#' 		[geoFold()]: Assign geographically-distinct k-folds \cr
#' 		[geoFoldBalanced()]: Assign geographically-distinct equal-size k-folds \cr
#' 		[geoFoldContrast()]: Assign geographically-distinct k-folds to background or absence sites\cr
#' 		[elimCellDuplicates()]: Eliminate duplicate points in each cell of a raster \cr
#'
#' @section Bias correction:
#'		[geoThin()]: Thin geographic points deterministically or randomly \cr
#'		[weightByDist()]: Proximity-based weighting for occurrences (points) to correct for spatial bias \cr
#'
#' @section Model calibration:
#' 		[trainByCrossValid()]: and [summaryByCrossValid()]: Implement a trainXYZ function across calibration folds (which are distinct from evaluation folds). \cr
#' 		[trainBRT()]: Boosted regression trees (BRTs) \cr
#' 		[trainESM()]: Ensembles of small models (ESMs) \cr
#' 		[trainGLM()]: Generalized linear models (GLMs) \cr
#' 		[trainGLM()]: Generalized linear models (GLMs) \cr
#' 		[trainMaxEnt()]: MaxEnt models \cr
#'		[trainMaxNet()]: MaxNet models
#' 		[trainNS()]: Natural spline (NS) models \cr
#' 		[trainRF()]: Random forest (RF) models \cr
#'
#' @section Model prediction:
#' 		[predictEnmSdm()]: Predict most model types using default settings \cr
#' 		[predictMaxEnt()]: Predict MaxEnt model \cr
#' 		[predictMaxNet()]: Predict MaxNet model \cr
#'
#' @section Model evaluation:
#' 		[evalAUC()]: AUC (with/out site weights) \cr
#' 		[evalMultiAUC()]: Multivariate version of AUC (with/out site weight) \cr
#' 		[evalContBoyce()]: Continuous Boyce Index (with/out site weights) \cr
#' 		[evalThreshold()]: Thresholds to convert continuous predictions to binary predictions (with/out site weights) \cr
#' 		[evalThresholdStats()]: Model performance statistics based on thresholded predictions (with/out site weights) \cr
#' 		[evalTjursR2()]: Tjur's R2 (with/out site weights) \cr
#' 		[evalTSS()]: True Skill Statistic (TSS) (with/out site weights) \cr
#' 		[modelSize()]: Number of response values in a model object \cr
#'
#' @section Response curves and niche overlap:
#' 		[compareResponse()]: Compare model responses to a single variable \cr
#' 		[nicheOverlapMetrics()]: Niche overlap metrics \cr
#' 		[responseCurves()]: Create plots of response curves for one or more models \cr
#'
#' @section Functions for rasters:
#' 		[bioticVelocity()]: Velocity of movement across a series of rasters \cr
#'		[getValueByCell()]: Get value(s) in raster cell(s) by cell number \cr
#'		[globalx()]: "Friendly" wrapper for terra::global() for calculating raster statistics \cr
#' 		[interpolateRasts()]: Interpolate a stack of rasters \cr
#' 		[longLatRasts()]: Generate rasters with values of longitude/latitude for cell values \cr
#' 		[sampleRast()]: Sample raster with/out replacement \cr
#'		[setValueByCell()]: Set value(s) in raster cell(s) by cell number \cr
#' 		[squareCellRast()]: Create a raster with square cells \cr
#'
#' @section Coordinate reference systems:
#' 		[getCRS()]: Return a WKT2 string (coordinate reference system string) using a nickname \cr
#' 		[crss()]: Table of coordinate reference systems and nicknames \cr
#' 		[customAlbers()]: Create a custom Albers conic equal-area projection \cr
#' 		[customLambert()]: Create a custom Lambert azimuthal equal-area projection \cr
#' 		[customVNS()]: Create a custom "vertical near-side" projection \cr
#'
#' @section Geographic utility functions:
#'		[countPoints()]: Number of points in a "spatial points" object \cr
#' 		[decimalToDms()]: Convert decimal coordinate to degrees-minutes-seconds \cr
#' 		[dmsToDecimal()]: Convert degrees-minutes-seconds coordinate to decimal \cr
#' 		[extentToVect()]: Convert extent to polygon \cr
#'		[plotExtent()]: Create a `SpatialPolygon` the same size as a plot region \cr
#'		[spatVectorToSpatial()]: Convert SpatVector object to a Spatial* object. \cr
#'
#' @section Data:
#' 		[canada()]: Outline of Canada \cr
#' 		[lemurs()]: Lemur occurrences \cr
#' 		[mad0()]: Madagascar spatial object \cr
#' 		[mad1()]: Madagascar spatial object \cr
#' 		[madClim()]: Madagascar climate rasters for the present \cr
#' 		[madClim2030()]: Madagascar climate rasters for the 2030s \cr
#' 		[madClim2050()]: Madagascar climate rasters for the 2050s \cr
#' 		[madClim2070()]: Madagascar climate rasters for the 2070s \cr
#' 		[madClim2090()]: Madagascar climate rasters for the 2090s \cr
#'
#' @docType package
#' @author Adam B. Smith
#' @name enmSdmX
#' @keywords internal 
"_PACKAGE"
NULL

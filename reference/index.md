# Package index

## Package overview

- [`enmSdmX-package`](https://adamlilith.github.io/enmSdmX/reference/enmSdmX.md)
  [`enmSdmX`](https://adamlilith.github.io/enmSdmX/reference/enmSdmX.md)
  : enmSdmX: Species distribution modeling and ecological niche modeling

## Data preparation and spatial thinning

Functions for cleaning, thinning, and organizing occurrence records.

- [`coordImprecision()`](https://adamlilith.github.io/enmSdmX/reference/coordImprecision.md)
  : Calculate the precision of a geographic coordinate
- [`countPoints()`](https://adamlilith.github.io/enmSdmX/reference/countPoints.md)
  : Number of points in a "spatial points" object
- [`elimCellDuplicates()`](https://adamlilith.github.io/enmSdmX/reference/elimCellDuplicates.md)
  : Thin spatial points so that there is but one per raster cell
- [`geoThin()`](https://adamlilith.github.io/enmSdmX/reference/geoThin.md)
  : Thin geographic points deterministically or randomly
- [`nearestEnvPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestEnvPoints.md)
  : Extract "most conservative" environments from points and/or polygons
- [`nearestGeogPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestGeogPoints.md)
  : Minimum convex polygon from a set of spatial polygons and/or points
- [`weightByDist()`](https://adamlilith.github.io/enmSdmX/reference/weightByDist.md)
  : Proximity-based weighting for occurrences to correct for spatial
  bias

## Spatial data and coordinate reference systems

Functions for raster, vector, coordinate, and spatial-reference
operations.

- [`customAlbers()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md)
  [`customLambert()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md)
  [`customVNS()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md)
  : Custom coordinate reference system WKT2 string
- [`decimalToDms()`](https://adamlilith.github.io/enmSdmX/reference/decimalToDms.md)
  : Convert geographic coordinates in decimal format to
  degrees-minutes-second
- [`dmsToDecimal()`](https://adamlilith.github.io/enmSdmX/reference/dmsToDecimal.md)
  : Convert geographic coordinates in degrees-minutes-second to decimal
  format
- [`extentToVect()`](https://adamlilith.github.io/enmSdmX/reference/extentToVect.md)
  : Convert extent to a spatial polygon
- [`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md)
  : WKT string for a named coordinate reference system or a spatial
  object
- [`getValueByCell()`](https://adamlilith.github.io/enmSdmX/reference/getValueByCell.md)
  [`setValueByCell()`](https://adamlilith.github.io/enmSdmX/reference/getValueByCell.md)
  : Get or assign values to cells in a raster
- [`globalx()`](https://adamlilith.github.io/enmSdmX/reference/globalx.md)
  : "Friendly" wrapper for terra::global() for calculating raster
  statistics
- [`longLatRasts()`](https://adamlilith.github.io/enmSdmX/reference/longLatRasts.md)
  : Generate rasters with cell values equal to cell longitude or
  latitude
- [`plotExtent()`](https://adamlilith.github.io/enmSdmX/reference/plotExtent.md)
  : Create spatial polygon same size as a plot
- [`spatVectorToSpatial()`](https://adamlilith.github.io/enmSdmX/reference/spatVectorToSpatial.md)
  : Convert SpatVector to Spatial\*
- [`squareCellRast()`](https://adamlilith.github.io/enmSdmX/reference/squareCellRast.md)
  : Create a raster with square cells

## Spatial cross-validation

Functions for assigning training and evaluation folds.

- [`geoFold()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md)
  [`geoFoldBalanced()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md)
  : Assign geographically-distinct k-folds
- [`geoFoldContrast()`](https://adamlilith.github.io/enmSdmX/reference/geoFoldContrast.md)
  : Assign geographically-distinct k-folds to background/absence sites
- [`trainByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/trainByCrossValid.md)
  : Calibrate a distribution/niche model using cross-validation
- [`summaryByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/summaryByCrossValid.md)
  : Summarize distribution/niche model cross-validation object

## Raster processing

Functions for summarizing, interpolating, and sampling raster data.

- [`bioticVelocity()`](https://adamlilith.github.io/enmSdmX/reference/bioticVelocity.md)
  : Velocity of shifts in densities across a series of rasters
- [`interpolateRasts()`](https://adamlilith.github.io/enmSdmX/reference/interpolateRasts.md)
  : Interpolate values from a series of rasters
- [`sampleRast()`](https://adamlilith.github.io/enmSdmX/reference/sampleRast.md)
  : Sample random points from a raster with/out replacement

## Model training

Functions for calibrating species distribution and ecological niche
models.

- [`trainBRT()`](https://adamlilith.github.io/enmSdmX/reference/trainBrt.md)
  : Calibrate a boosted regression tree (generalized boosting machine)
  model
- [`trainESM()`](https://adamlilith.github.io/enmSdmX/reference/trainESM.md)
  : Calibrate an ensemble of small models
- [`trainGAM()`](https://adamlilith.github.io/enmSdmX/reference/trainGam.md)
  : Calibrate a generalized additive model (GAM)
- [`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md)
  : Calibrate a generalized linear model (GLM)
- [`trainMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxEnt.md)
  : Calibrate a MaxEnt model using AICc
- [`trainMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxNet.md)
  : Calibrate a MaxNet model using AICc
- [`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md)
  : Calibrate a natural splines model
- [`trainRF()`](https://adamlilith.github.io/enmSdmX/reference/trainRf.md)
  : Calibrate a random forest model

## Model prediction and interpretation

Functions for generating and plotting model predictions and responses.

- [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md)
  : Generic predict function for SDMs/ENMs
- [`predictMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxEnt.md)
  : Predict a MaxEnt model object (with optional feature-level
  permutation)
- [`predictMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxNet.md)
  : Predictions from a MaxNet model
- [`compareResponse()`](https://adamlilith.github.io/enmSdmX/reference/compareResponse.md)
  : Compare two response curves along one or more predictors
- [`responseCurves()`](https://adamlilith.github.io/enmSdmX/reference/responseCurves.md)
  : Plot response curves for one or more models
- [`modelSize()`](https://adamlilith.github.io/enmSdmX/reference/modelSize.md)
  : Number of response data in a model object

## Model evaluation

Functions for evaluating model performance and setting thresholds.

- [`evalAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalAUC.md)
  : Weighted AUC
- [`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md)
  : Continuous Boyce Index (CBI) with weighting
- [`evalMultiAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalMultiAUC.md)
  : Calculate multivariate weighted AUC
- [`evalTSS()`](https://adamlilith.github.io/enmSdmX/reference/evalTSS.md)
  : Weighted True Skill Statistic (TSS)
- [`evalThreshold()`](https://adamlilith.github.io/enmSdmX/reference/evalThreshold.md)
  : Weighted thresholds for predictions
- [`evalThresholdStats()`](https://adamlilith.github.io/enmSdmX/reference/evalThresholdStats.md)
  : Thresholded evaluation statistics
- [`evalTjursR2()`](https://adamlilith.github.io/enmSdmX/reference/evalTjursR2.md)
  : Weighted Tjur's R2
- [`nicheOverlapMetrics()`](https://adamlilith.github.io/enmSdmX/reference/nicheOverlapMetrics.md)
  : Metrics of niche overlap

## Example spatial data

Spatial objects and rasters included with the package.

- [`canada`](https://adamlilith.github.io/enmSdmX/reference/canada.md) :
  Vector outline of Canada
- [`crss`](https://adamlilith.github.io/enmSdmX/reference/crss.md) :
  Coordinate reference systems (CRSs) and nicknames
- [`lemurs`](https://adamlilith.github.io/enmSdmX/reference/lemurs.md) :
  Lemur occurrences from GBIF
- [`mad0`](https://adamlilith.github.io/enmSdmX/reference/mad0.md) :
  Madagascar spatial object
- [`mad1`](https://adamlilith.github.io/enmSdmX/reference/mad1.md) :
  Madagascar spatial object
- [`madClim`](https://adamlilith.github.io/enmSdmX/reference/madClim.md)
  : Present-day climate rasters for Madagascar
- [`madClim2030`](https://adamlilith.github.io/enmSdmX/reference/madClim2030.md)
  : Future climate rasters for Madagascar
- [`madClim2050`](https://adamlilith.github.io/enmSdmX/reference/madClim2050.md)
  : Future climate rasters for Madagascar
- [`madClim2070`](https://adamlilith.github.io/enmSdmX/reference/madClim2070.md)
  : Future climate rasters for Madagascar
- [`madClim2090`](https://adamlilith.github.io/enmSdmX/reference/madClim2090.md)
  : Future climate rasters for Madagascar

## Notes

Notes.

- [`troubleshooting_parallel_operations`](https://adamlilith.github.io/enmSdmX/reference/troubleshooting_parallel_operations.md)
  : Troubleshooting parallel operations

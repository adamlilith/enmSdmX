# enmSdmX: Species distribution modeling and ecological niche modeling

Tools for implementing species distribution models and ecological niche
models, including: bias correction, spatial cross-validation, model
evaluation, raster interpolation, biotic "velocity" (speed and direction
of movement of a "mass" represented by a raster), and tools for using
spatially imprecise records. The heart of the package is a set of
"training" functions which automatically optimize model complexity based
number of available occurrences. These algorithms include MaxEnt,
MaxNet, boosted regression trees/gradient boosting machines, generalized
additive models, generalized linear models, natural splines, and random
forests. To enhance interoperability to and from other packages, the
package does not create any new classes. The package works with PROJ6
geodetic objects and coordinate reference systems.  
  

## Details

Create an issue on
[GitHub](https://github.com/adamlilith/enmSdmX/issues).

## Using imprecisely-georeferenced occurrences

[`coordImprecision()`](https://adamlilith.github.io/enmSdmX/reference/coordImprecision.md):
Coordinate imprecision  
[`nearestEnvPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestEnvPoints.md):
Extract "most conservative" environments from points and/or polygons  
[`nearestGeogPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestGeogPoints.md):
Create a minimum convex polygon from a set of spatial polygons and/or
points  

## Data preparation

[`geoFold()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md):
Assign geographically-distinct k-folds  
[`geoFoldBalanced()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md):
Assign geographically-distinct equal-size k-folds  
[`geoFoldContrast()`](https://adamlilith.github.io/enmSdmX/reference/geoFoldContrast.md):
Assign geographically-distinct k-folds to background or absence sites  
[`elimCellDuplicates()`](https://adamlilith.github.io/enmSdmX/reference/elimCellDuplicates.md):
Eliminate duplicate points in each cell of a raster  

## Bias correction

[`geoThin()`](https://adamlilith.github.io/enmSdmX/reference/geoThin.md):
Thin geographic points deterministically or randomly  
[`weightByDist()`](https://adamlilith.github.io/enmSdmX/reference/weightByDist.md):
Proximity-based weighting for occurrences (points) to correct for
spatial bias  

## Model calibration

[`trainByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/trainByCrossValid.md):
and
[`summaryByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/summaryByCrossValid.md):
Implement a trainXYZ function across calibration folds (which are
distinct from evaluation folds).  
[`trainBRT()`](https://adamlilith.github.io/enmSdmX/reference/trainBrt.md):
Boosted regression trees (BRTs)  
[`trainESM()`](https://adamlilith.github.io/enmSdmX/reference/trainESM.md):
Ensembles of small models (ESMs)  
[`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md):
Generalized linear models (GLMs)  
[`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md):
Generalized linear models (GLMs)  
[`trainMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxEnt.md):
MaxEnt models  
[`trainMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxNet.md):
MaxNet models
[`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md):
Natural spline (NS) models  
[`trainRF()`](https://adamlilith.github.io/enmSdmX/reference/trainRf.md):
Random forest (RF) models  

## Model prediction

[`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md):
Predict most model types using default settings  
[`predictMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxEnt.md):
Predict MaxEnt model  
[`predictMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxNet.md):
Predict MaxNet model  

## Model evaluation

[`evalAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalAUC.md):
AUC (with/out site weights)  
[`evalMultiAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalMultiAUC.md):
Multivariate version of AUC (with/out site weight)  
[`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md):
Continuous Boyce Index (with/out site weights)  
[`evalThreshold()`](https://adamlilith.github.io/enmSdmX/reference/evalThreshold.md):
Thresholds to convert continuous predictions to binary predictions
(with/out site weights)  
[`evalThresholdStats()`](https://adamlilith.github.io/enmSdmX/reference/evalThresholdStats.md):
Model performance statistics based on thresholded predictions (with/out
site weights)  
[`evalTjursR2()`](https://adamlilith.github.io/enmSdmX/reference/evalTjursR2.md):
Tjur's R2 (with/out site weights)  
[`evalTSS()`](https://adamlilith.github.io/enmSdmX/reference/evalTSS.md):
True Skill Statistic (TSS) (with/out site weights)  
[`modelSize()`](https://adamlilith.github.io/enmSdmX/reference/modelSize.md):
Number of response values in a model object  

## Response curves and niche overlap

[`compareResponse()`](https://adamlilith.github.io/enmSdmX/reference/compareResponse.md):
Compare model responses to a single variable  
[`nicheOverlapMetrics()`](https://adamlilith.github.io/enmSdmX/reference/nicheOverlapMetrics.md):
Niche overlap metrics  
[`responseCurves()`](https://adamlilith.github.io/enmSdmX/reference/responseCurves.md):
Create plots of response curves for one or more models  

## Functions for rasters

[`bioticVelocity()`](https://adamlilith.github.io/enmSdmX/reference/bioticVelocity.md):
Velocity of movement across a series of rasters  
[`getValueByCell()`](https://adamlilith.github.io/enmSdmX/reference/getValueByCell.md):
Get value(s) in raster cell(s) by cell number  
[`globalx()`](https://adamlilith.github.io/enmSdmX/reference/globalx.md):
"Friendly" wrapper for terra::global() for calculating raster
statistics  
[`interpolateRasts()`](https://adamlilith.github.io/enmSdmX/reference/interpolateRasts.md):
Interpolate a stack of rasters  
[`longLatRasts()`](https://adamlilith.github.io/enmSdmX/reference/longLatRasts.md):
Generate rasters with values of longitude/latitude for cell values  
[`sampleRast()`](https://adamlilith.github.io/enmSdmX/reference/sampleRast.md):
Sample raster with/out replacement  
[`setValueByCell()`](https://adamlilith.github.io/enmSdmX/reference/getValueByCell.md):
Set value(s) in raster cell(s) by cell number  
[`squareCellRast()`](https://adamlilith.github.io/enmSdmX/reference/squareCellRast.md):
Create a raster with square cells  

## Coordinate reference systems

[`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md):
Return a WKT2 string (coordinate reference system string) using a
nickname  
[`crss()`](https://adamlilith.github.io/enmSdmX/reference/crss.md):
Table of coordinate reference systems and nicknames  
[`customAlbers()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md):
Create a custom Albers conic equal-area projection  
[`customLambert()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md):
Create a custom Lambert azimuthal equal-area projection  
[`customVNS()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md):
Create a custom "vertical near-side" projection  

## Geographic utility functions

[`countPoints()`](https://adamlilith.github.io/enmSdmX/reference/countPoints.md):
Number of points in a "spatial points" object  
[`decimalToDms()`](https://adamlilith.github.io/enmSdmX/reference/decimalToDms.md):
Convert decimal coordinate to degrees-minutes-seconds  
[`dmsToDecimal()`](https://adamlilith.github.io/enmSdmX/reference/dmsToDecimal.md):
Convert degrees-minutes-seconds coordinate to decimal  
[`extentToVect()`](https://adamlilith.github.io/enmSdmX/reference/extentToVect.md):
Convert extent to polygon  
[`plotExtent()`](https://adamlilith.github.io/enmSdmX/reference/plotExtent.md):
Create a `SpatialPolygon` the same size as a plot region  
[`spatVectorToSpatial()`](https://adamlilith.github.io/enmSdmX/reference/spatVectorToSpatial.md):
Convert SpatVector object to a Spatial\* object.  

## Data

[`canada()`](https://adamlilith.github.io/enmSdmX/reference/canada.md):
Outline of Canada  
[`lemurs()`](https://adamlilith.github.io/enmSdmX/reference/lemurs.md):
Lemur occurrences  
[`mad0()`](https://adamlilith.github.io/enmSdmX/reference/mad0.md):
Madagascar spatial object  
[`mad1()`](https://adamlilith.github.io/enmSdmX/reference/mad1.md):
Madagascar spatial object  
[`madClim()`](https://adamlilith.github.io/enmSdmX/reference/madClim.md):
Madagascar climate rasters for the present  
[`madClim2030()`](https://adamlilith.github.io/enmSdmX/reference/madClim2030.md):
Madagascar climate rasters for the 2030s  
[`madClim2050()`](https://adamlilith.github.io/enmSdmX/reference/madClim2050.md):
Madagascar climate rasters for the 2050s  
[`madClim2070()`](https://adamlilith.github.io/enmSdmX/reference/madClim2070.md):
Madagascar climate rasters for the 2070s  
[`madClim2090()`](https://adamlilith.github.io/enmSdmX/reference/madClim2090.md):
Madagascar climate rasters for the 2090s  

## See also

Useful links:

- <https://adamlilith.github.io/enmSdmX/>

- <https://github.com/adamlilith/enmSdmX>

- Report bugs at <https://github.com/adamlilith/enmSdmX/issues>

## Author

Adam B. Smith

# enmSdmX

**Tools for modeling niches and distributions of species**

[![enmSdmX
logo](reference/figures/logo.png)](https://adamlilith.github.io/enmSdmX/index.html)

`enmSdmX` is a set of tools in **R** for implementing species
distribution models (SDMs) and ecological niche models (ENMs),
including: bias correction, spatial cross-validation, model evaluation,
raster interpolation, biotic velocity (speed and direction of movement
of a “mass” represented by a raster), and tools for using spatially
imprecise records. The heart of the package is a set of “training”
functions which automatically optimize model complexity based number of
available occurrences. These algorithms include MaxEnt, MaxNet, boosted
regression trees/gradient boosting machines (BRT), generalized additive
models (GAM), generalized linear models (GLM), natural splines (NS), and
random forests (RF). To enhance interoperability with other packages,
the package does not create any new classes. The package works with
PROJ6 geodetic objects and coordinate reference systems.

## Installation

You can install this package from CRAN using:

`install.packages('enmSdmX', dependencies = TRUE)`

Alternatively, you can install the development version of this package
using:

`remotes::install_github('adamlilith/enmSdmX', dependencies = TRUE)`

You may need to install the `remotes` package first.

# Functions

### Using spatially imprecise records

- [`coordImprecision()`](https://adamlilith.github.io/enmSdmX/reference/coordImprecision.md):
  Coordinate imprecision
- [`nearestGeogPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestGeogPoints.md):
  Minimum convex polygon from a set of spatial polygons and/or points
  (“nearest geographic point” method)
- [`nearestEnvPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestEnvPoints.md):
  Extract “most conservative” environments from points and/or polygons
  (“nearest environmental point” method)

### Data preparation

- [`elimCellDuplicates()`](https://adamlilith.github.io/enmSdmX/reference/elimCellDuplicates.md):
  Eliminate duplicate points in each cell of a raster
- [`geoFold()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md):
  Assign geographically-distinct k-folds
- `geoFoldBalance()`: Assign geographically-distinct k-folds of equal
  size
- [`geoFoldContrast()`](https://adamlilith.github.io/enmSdmX/reference/geoFoldContrast.md):
  Assign geographically-distinct k-folds to background or contrast sites

### Bias correction

- [`geoThin()`](https://adamlilith.github.io/enmSdmX/reference/geoThin.md):
  Thin geographic points deterministically or randomly
- [`weightByDist()`](https://adamlilith.github.io/enmSdmX/reference/weightByDist.md):
  Proximity-based weighting for occurrences for correcting spatial bias

### Model training

- `trainByCrossValid` and
  [`summaryByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/summaryByCrossValid.md):
  Calibrate a distribution/niche model using cross-validation
- [`trainBRT()`](https://adamlilith.github.io/enmSdmX/reference/trainBrt.md):
  Boosted regression trees (BRTs)
- [`trainESM()`](https://adamlilith.github.io/enmSdmX/reference/trainESM.md):
  Ensembles of small models (ESMs)
- [`trainGAM()`](https://adamlilith.github.io/enmSdmX/reference/trainGam.md):
  Generalized additive models (GAMs)
- [`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md):
  Generalized linear models (GLMs)
- [`trainMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxEnt.md):
  MaxEnt models
- [`trainMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxNet.md):
  MaxNet models
- [`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md):
  Natural splines (NSs)
- [`trainRF()`](https://adamlilith.github.io/enmSdmX/reference/trainRf.md):
  Random forests (RFs)

### Model prediction

- [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md):
  Predict most model types using default settings; parallelized
- [`predictMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxEnt.md):
  Predict MaxEnt model
- [`predictMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxNet.md):
  Predict MaxNet model

### Model evaluation

- [`evalAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalAUC.md):
  AUC (with/out site weights)
- [`evalMultiAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalMultiAUC.md):
  Multivariate version of AUC (with/out site weight)
- [`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md):
  Continuous Boyce Index (with/out site weights)
- [`evalThreshold()`](https://adamlilith.github.io/enmSdmX/reference/evalThreshold.md):
  Thresholds to convert continuous predictions to binary predictions
  (with/out site weights)
- [`evalThresholdStats()`](https://adamlilith.github.io/enmSdmX/reference/evalThresholdStats.md):
  Model accuracy based on thresholded predictions (with/out site
  weights)
- [`evalTjursR2()`](https://adamlilith.github.io/enmSdmX/reference/evalTjursR2.md):
  Tjur’s R2 (with/out site weights)
- [`evalTSS()`](https://adamlilith.github.io/enmSdmX/reference/evalTSS.md):
  True Skill Statistic (TSS) (with/out site weights)
- [`modelSize()`](https://adamlilith.github.io/enmSdmX/reference/modelSize.md):
  Number of response values in a model object

### Response curves and niche overlap

- [`compareResponse()`](https://adamlilith.github.io/enmSdmX/reference/compareResponse.md):
  Compare different niche model responses along an environmental
  variable
- [`nicheOverlapMetrics()`](https://adamlilith.github.io/enmSdmX/reference/nicheOverlapMetrics.md):
  Niche overlap metrics
- [`responseCurves()`](https://adamlilith.github.io/enmSdmX/reference/responseCurves.md):
  Plot response curves for one or more models

### Functions for rasters

- [`bioticVelocity()`](https://adamlilith.github.io/enmSdmX/reference/bioticVelocity.md):
  Velocity of a “mass” across a time series of rasters
- `getValueByCell` and
  [`setValueByCell()`](https://adamlilith.github.io/enmSdmX/reference/getValueByCell.md):
  Retrieve or get raster values(s) by cell number
- [`globalx()`](https://adamlilith.github.io/enmSdmX/reference/globalx.md):
  “Friendly” wrapper for terra::global() for calculating raster
  statistics
- [`interpolateRasts()`](https://adamlilith.github.io/enmSdmX/reference/interpolateRasts.md):
  Interpolate a stack of rasters
- [`longLatRasts()`](https://adamlilith.github.io/enmSdmX/reference/longLatRasts.md):
  Generate rasters with values of longitude/latitude for cell values
- `sampleRast` : Sample raster with/out replacement
- [`squareCellRast()`](https://adamlilith.github.io/enmSdmX/reference/squareCellRast.md):
  Create a raster with square cells from an object with an extent

### Coordinate reference systems

- [`crss()`](https://adamlilith.github.io/enmSdmX/reference/crss.md):
  Coordinate reference systems and their nicknames
- [`customAlbers()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md):
  Create a custom Albers conic equal-area projection
- [`customLambert()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md):
  Create a custom Lambert azimuthal equal-area projection
- [`customVNS()`](https://adamlilith.github.io/enmSdmX/reference/customAlbers.md):
  Create a custom vertical near-side projection
- [`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md):
  Return a WKT2 (well-known text) string using a nickname

### Geographic utility functions

- [`countPoints()`](https://adamlilith.github.io/enmSdmX/reference/countPoints.md):
  Number of points in a “spatial points” object
- [`decimalToDms()`](https://adamlilith.github.io/enmSdmX/reference/decimalToDms.md):
  Convert decimal coordinate to degrees-minutes-seconds
- [`dmsToDecimal()`](https://adamlilith.github.io/enmSdmX/reference/dmsToDecimal.md):
  Convert degrees-minutes-seconds coordinate to decimal
- [`extentToVect()`](https://adamlilith.github.io/enmSdmX/reference/extentToVect.md):
  Convert extent to a spatial polygon
- [`plotExtent()`](https://adamlilith.github.io/enmSdmX/reference/plotExtent.md):
  Create a spatial polygon the same size as a plot region
- [`spatVectorToSpatial()`](https://adamlilith.github.io/enmSdmX/reference/spatVectorToSpatial.md):
  Convert SpatVector object to a Spatial\* object

### Data

- `lemurs`: Lemur occurrences
- `mad0`: Madagascar spatial object
- `mad1`: Madagascar spatial object
- `madClim`: Madagascar climate rasters for the present
- `madClim2030`: Madagascar climate rasters for the 2030s
- `madClim2050`: Madagascar climate rasters for the 2050s
- `madClim2070`: Madagascar climate rasters for the 2070s
- `madClim2090`: Madagascar climate rasters for the 2090s

# Citation

Smith, A.B., Murphy, S.J., Henderson, D., and Erickson, K.D. 2023.
Including imprecisely georeferenced specimens improves accuracy of
species distribution models and estimates of niche breadth. *Global
Ecology and Biogeography* In press. \[**[open access
pre-print](http://dx.doi.org/10.1101/2021.06.10.447988)** \| [published
article](https://doi.org/10.1111/geb.13628)\]

**Abstract**

**Aim** Museum and herbarium specimen records are frequently used to
assess the conservation status of species and their responses to climate
change. Typically, occurrences with imprecise geolocality information
are discarded because they cannot be matched confidently to
environmental conditions and are thus expected to increase uncertainty
in downstream analyses. However, using only precisely georeferenced
records risks undersampling of the environmental and geographical
distributions of species. We present two related methods to allow the
use of imprecisely georeferenced occurrences in biogeographical
analysis.

**Innovation** Our two procedures assign imprecise records to the (1)
locations or (2) climates that are closest to the geographical or
environmental centroid of the precise records of a species. For virtual
species, including imprecise records alongside precise records improved
the accuracy of ecological niche models projected to the present and the
future, especially for species with c. 20 or fewer precise occurrences.
Using only precise records underestimated loss of suitable habitat and
overestimated the amount of suitable habitat in both the present and the
future. Including imprecise records also improves estimates of niche
breadth and extent of occurrence. An analysis of 44 species of North
American *Asclepias* (Apocynaceae) yielded similar results.

**Main conclusions** Existing studies examining the effects of spatial
imprecision typically compare outcomes based on precise records against
the same records with spatial error added to them. However, in
real-world cases, analysts possess a mix of precise and imprecise
records and must decide whether to retain or discard the latter.
Discarding imprecise records can undersample the geographical and
environmental distributions of species and lead to mis-estimation of
responses to past and future climate change. Our method, for which we
provide a software implementation in the `enmSdmX` package for **R**, is
simple to use and can help leverage the large number of specimen records
that are typically deemed “unusable” because of spatial imprecision in
their geolocation.

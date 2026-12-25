# Changelog

## enmSdmX 1.2.14 2026-12-03

CRAN release: 2026-12-12

- New function
  [`geoFoldBalanced()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md)
  created geographically-distinct crossvalidation folds of equal size.  
- Added WKT string “Equal Earth Greenwich” to data object `crss`
  (available through
  [`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md)).  
- Create `pkgdown` website.  
- `roxygen2`’ized documentation and other minor updates to help.

## enmSdmX 1.2.13 2025-04-10

- Fixed bug in
  [`responseCurves()`](https://adamlilith.github.io/enmSdmX/reference/responseCurves.md)
  that disallowed plotting with \>2 predictors (thank you, JC!).

## enmSdmX 1.2.12 2025-03-13

CRAN release: 2025-03-29

- Fixed bug that sometimes appeared in
  [`coordImprecision()`](https://adamlilith.github.io/enmSdmX/reference/coordImprecision.md)
  because output included units :(.

## enmSdmX 1.2.11 2025-02-19

- Added
  [`responseCurves()`](https://adamlilith.github.io/enmSdmX/reference/responseCurves.md)
  for easy plotting of model response curves.  
- Bug fix:
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md)
  no longer fails for GLMs when `newdata` has more columns than
  necessary.  
- Bug fix:
  [`trainMaxEnt()`](https://adamlilith.github.io/enmSdmX/reference/trainMaxEnt.md)
  now removes over-parameterized models (thank you, ML!).  
- Bug fix:
  [`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md)
  correctly records the `scale` statistics when argument
  `scale = TRUE`.  
- Bug fix:
  [`trainByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/trainByCrossValid.md)
  no longer crashes when trying to train MaxEnt models (thank you, ML!).

## enmSdmX 1.1.9 2024-11-01

CRAN release: 2024-11-03

- [`trainGAM()`](https://adamlilith.github.io/enmSdmX/reference/trainGam.md)
  does not include interaction terms if `interaction` is `NULL`, and
  does not fail when interactions are included and the number of
  predictors is \>2 (thank you, P.T.!).

## enmSdmX 1.1.8 2024-10-02

- [`modelSize()`](https://adamlilith.github.io/enmSdmX/reference/modelSize.md)
  can now tell size of a `ranger` random forest.

## enmSdmX 1.1.7 2024-08-02

- Clarified mis-leading help in several functions, including all the
  `trainXYZ()` functions (thank you, PT!).

## enmSdmX 1.1.6 2024-06-06

CRAN release: 2024-06-14

- Replaced dependency on **MuMIn** with one one **AICcmodavg** for
  calculation of AICc. Received warning that **MuMIn** was going to be
  archived on CRAN.

## enmSdmX 1.1.5 2024-05-16

CRAN release: 2024-05-16

- Added function
  [`trainESM()`](https://adamlilith.github.io/enmSdmX/reference/trainESM.md)
  for ensembles of small models.
- Added several UTM coordinate reference systems accessible through
  [`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md).
- Fixed bug in
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md)
  for predicting kernel density models from the **ks** package.

## enmSdmX 1.1.3 2023-03-06

- [`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md),
  [`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md),
  and
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md)
  now have options to automatically center and scale predictors. If a
  GLM or NS model created using
  [`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md)
  or `trainSN()` is provided to
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md),
  it will automatically scale the predictors properly.

## enmSdmX 1.1.3 2023-02-02

- Removed dependency on `dismo`, replaced where possible by `predicts`;
  copied `gbm.step()` and
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  method for MaxEnt to `enmSdmX` as a momentary fix; would love a
  professional solution!
- Added European Datum 1950 (ED50) to coordinate reference systems table
- Added ability to export intermediate values for plotting in
  [`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md)
- Fixed spelling errors in `crss` data table (coordinate reference
  system names)

## enmSdmX 1.1.2 2023-09-07

CRAN release: 2023-09-08

- Minor issue fixes with undocumented arguments for non-exported
  functions
- Bug fix in
  [`squareCellRast()`](https://adamlilith.github.io/enmSdmX/reference/squareCellRast.md)
  that occurred on Linux/Fedora

## enmSdmX 1.1.1 2023-06-11

- Backwards incompatible:
  [`trainRF()`](https://adamlilith.github.io/enmSdmX/reference/trainRf.md)
  uses `ranger` package for random forests (changed from `randomForest`
  package)
- Backwards incompatible:
  [`geoFold()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md)
  uses `complete` clustering method by default (changed from `single`)
- New feature:
  [`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md)
  and
  [`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md)
  can automatically scale predictors
- New feature: Reworked
  [`trainGLM()`](https://adamlilith.github.io/enmSdmX/reference/trainGlm.md)
  to handle cases with large numbers of predictors
- New feature: Added
  [`geoFoldContrast()`](https://adamlilith.github.io/enmSdmX/reference/geoFoldContrast.md)
  for assigning geo-folds to background or absence sites
- Better functionality:
  [`trainRF()`](https://adamlilith.github.io/enmSdmX/reference/trainRf.md)
  now indicates if the response is binary using a `binary` argument
  (vs. `family`, which falsely implied more functionality than RFs have)

## enmSdmX 1.0.6 2023-05-22

CRAN release: 2023-05-22

- Better functionality: Expanded capacity of .calcWeights() (a hidden
  function) to handle different values for `family`

## enmSdmX 1.0.5 2023-05-12

- new feature: Added help page for troubleshooting running functions
  that support parallel operation
- Bug fix:
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md)
  when using a BRT model and predicting to a `SpatRaster` (thank you,
  Nikki C!)

## enmSdmX 1.0.4 2023-04-10

CRAN release: 2023-04-19

- New feature: Users can select clustering method in
  [`geoThin()`](https://adamlilith.github.io/enmSdmX/reference/geoThin.md)
  and
  [`geoFold()`](https://adamlilith.github.io/enmSdmX/reference/geoFold.md)
  (thank you, Pascal T!)
- Bug fix: Example in `customCRS()` when GADM server is down
- Bug
  fix:[`geoThin()`](https://adamlilith.github.io/enmSdmX/reference/geoThin.md)
  which returned input if it was a `data.frame`\*
- Bug
  fix:[`geoThin()`](https://adamlilith.github.io/enmSdmX/reference/geoThin.md)
  which returned a `data.frame` lacking coordinates if input was a
  `data.frame` (thank you, Pascal T!)

## enmSdmX 1.0.3 2023-03-07

CRAN release: 2023-03-10

- Bug fix: Removed Fedora issue with external link to `raster` package
- Bug fix: Added `rJava` dependency

## enmSdmX 1.0.2 2023-03-04

CRAN release: 2023-03-04

- New feature:
  [`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md)
  (no arguments) now displays `shiny` table of all available CRSs
- Bug fix: Fixed issue in
  [`nearestGeogPoints()`](https://adamlilith.github.io/enmSdmX/reference/nearestGeogPoints.md)
  when polygon lay under centroid
- Bug fix: Fixed bug with “table” call of
  [`getCRS()`](https://adamlilith.github.io/enmSdmX/reference/getCRS.md)

## enmSdmX 1.0.1

CRAN release: 2023-01-25

- New feature: `summarizeByCrossValid()` now summarizes natural spline
  (NS) models
- Bug fix: Bug experienced by some users using
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md)
  and
  [`predictMaxNet()`](https://adamlilith.github.io/enmSdmX/reference/predictMaxNet.md)
  (Thank you, Nikki!)
- Bug fix:
  [`trainByCrossValid()`](https://adamlilith.github.io/enmSdmX/reference/trainByCrossValid.md)
  using improper call to
  [`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md)
- Bug fix:
  [`extract()`](https://rspatial.github.io/terra/reference/extract.html)
  bug in some examples

## enmSdmX 1.0.0

CRAN release: 2022-12-12

- First release on CRAN

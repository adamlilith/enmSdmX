# Convert SpatVector to Spatial\*

This function converts a SpatVector object from the **terra** package to
a Spatial object of the appropriate class (SpatialPoints,
SpatialPointsDataFrame, SpatialPolygons, or SpatialPolygonsDataFrame)
from the **sp** package. Note that **sp** is to be retired in 2023, so
this function is to be come useful only for legacy applications.

## Usage

``` r
spatVectorToSpatial(x)
```

## Arguments

- x:

  SpatVector object.

## Value

Object of class Spatial.

## Examples

``` r

library(terra)
f <- system.file('ex/lux.shp', package='terra')
v <- vect(f)
spat <- spatVectorToSpatial(v)
class(spat)
#> [1] "SpatialPolygonsDataFrame"
#> attr(,"package")
#> [1] "sp"
```

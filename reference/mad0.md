# Madagascar spatial object

Outline of Madagascar from GADM. The geometry has been simplified from
the version available in GADM, so pleased do not use this for "official"
analyses.

## Usage

``` r
data(mad0, package='enmSdmX')
```

## Format

An object of class sf.

## Source

[GADM](https://gadm.org)

## Examples

``` r

library(sf)
data(mad0)
mad0
#> Simple feature collection with 1 feature and 2 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 43.18847 ymin: -25.60625 xmax: 50.48653 ymax: -11.94903
#> Geodetic CRS:  +proj=longlat +datum=WGS84 +no_defs +ellps=WGS84 +towgs84=0,0,0
#>   GID_0     NAME_0                       geometry
#> 1   MDG Madagascar MULTIPOLYGON (((44.02875 -2...
plot(st_geometry(mad0), main='Madagascar')

```

# Madagascar spatial object

Outlines of regions ("Faritra") of Madagascar from GADM. The geometry
has been simplified from the version available in GADM, so pleased do
not use this for "official" analyses.

## Usage

``` r
data(mad1, package='enmSdmX')
```

## Format

An object of class sf.

## Source

[GADM](https://gadm.org)

## Examples

``` r

library(sf)
data(mad1)
mad1
#> Simple feature collection with 22 features and 3 fields
#> Geometry type: MULTIPOLYGON
#> Dimension:     XY
#> Bounding box:  xmin: 43.18847 ymin: -25.60625 xmax: 50.48653 ymax: -11.94903
#> Geodetic CRS:  +proj=longlat +datum=WGS84 +no_defs
#> First 10 features:
#>        NAME_0       NAME_1          NAME_2                       geometry
#> 1  Madagascar Antananarivo      Analamanga MULTIPOLYGON (((47.88228 -1...
#> 2  Madagascar Antananarivo       Bongolava MULTIPOLYGON (((46.31952 -1...
#> 3  Madagascar Antananarivo           Itasy MULTIPOLYGON (((46.32007 -1...
#> 4  Madagascar Antananarivo  Vakinankaratra MULTIPOLYGON (((46.94452 -2...
#> 5  Madagascar  Antsiranana           Diana MULTIPOLYGON (((48.19181 -1...
#> 6  Madagascar  Antsiranana            Sava MULTIPOLYGON (((50.15208 -1...
#> 7  Madagascar Fianarantsoa  Amoron'i mania MULTIPOLYGON (((46.57355 -2...
#> 8  Madagascar Fianarantsoa Atsimo-Atsinana MULTIPOLYGON (((47.7007 -23...
#> 9  Madagascar Fianarantsoa Haute matsiatra MULTIPOLYGON (((47.15594 -2...
#> 10 Madagascar Fianarantsoa        Ihorombe MULTIPOLYGON (((45.57601 -2...
plot(st_geometry(mad1), main='Madagascar')

```

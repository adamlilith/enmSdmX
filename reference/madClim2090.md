# Future climate rasters for Madagascar

Rasters representing average climate across 2081-2100 modeled with
CanESM5 for SSP 585 for Madagascar from WorldClim version 2.1. Values of
these rasters have been rounded to one digit, so *please do not use
these for "official" work*. Please also note that CanESM5 in CMIP6 is
known to run "too hot", but is useful here to aid illustration.

## Format

An object of class 'SpatRaster'.

## Source

[WorldClim](https://worldclim.org)

## Examples

``` r

library(terra)
rastFile <- system.file('extdata', 'madClim2090.tif', package='enmSdmX')
madClimFut <- rast(rastFile)
plot(madClimFut)

```

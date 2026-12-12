# Convert geographic coordinates in decimal format to degrees-minutes-second

This function converts geographic coordinates in decimal format to
degrees-minutes-seconds (DD-MM-SS) format.

## Usage

``` r
decimalToDms(x)
```

## Arguments

- x:

  Numeric or vector of numeric values, longitude or latitude in decimal
  format.

## Value

A numeric matrix with three columns: degrees, seconds, and seconds. Note
that the hemisphere (i.e., indicated by the sign of x) is not returned
since it could be either north/south or east/west.

## Examples

``` r

decimalToDms(38.56123) # latitude of St. Louis, Missouri, USA
#>      dd mm     ss
#> [1,] 38 33 40.428
decimalToDms(90.06521) # longitude of St. Louis, Missouri, USA
#>      dd mm     ss
#> [1,] 90  3 54.756
```

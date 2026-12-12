# Convert geographic coordinates in degrees-minutes-second to decimal format

This function converts geographic coordinates in degrees-minutes-seconds
(DD-MM-SS) format to decimal format.

## Usage

``` r
dmsToDecimal(dd, mm, ss, hemis = NULL)
```

## Arguments

- dd:

  Numeric. Degrees longitude or latitude. Can be a decimal value.

- mm:

  Numeric. Minutes longitude or latitude. Can be a decimal value.

- ss:

  Numeric. Second longitude or latitude. Can be a decimal value.

- hemis:

  Character or NULL (default). "N" (north), "S" (south), "E" (east), or
  "W" (west). If left as NULL, then the value returned will always be
  positive, even if it is in the western or southern hemisphere.

## Value

Numeric.

## Examples

``` r
dmsToDecimal(38, 37, 38) # latitude of St. Louis, Missouri, USA
#> Warning: Hemisphere not specified. Assuming northern/eastern hemisphere.
#> [1] 38.62722
dmsToDecimal(38, 37, 38, 'N') # latitude of St. Louis, Missouri, USA
#> [1] 38.62722
dmsToDecimal(90, 11, 52.1) # longitude of St. Louis, Missouri, USA
#> Warning: Hemisphere not specified. Assuming northern/eastern hemisphere.
#> [1] 90.19781
dmsToDecimal(90, 11, 52.1, 'W') # longitude of St. Louis, Missouri, USA
#> [1] -90.19781
```

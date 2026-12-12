# Get or assign values to cells in a raster

These functions get values from a raster at specific cells, or values to
specific cells.

## Usage

``` r
getValueByCell(x, cell, format = "raster")

setValueByCell(x, val, cell, format = "raster")
```

## Arguments

- x:

  A SpatRaster.

- cell:

  Cell indices. There must be one per value in val.

- format:

  The type of cell indexing used. This can be either "raster" for row
  indexing (default) or "matrix" for column indexing. Row indexing (the
  default for rasters), starts with cell "1" in the upper left, cell "2"
  is to its right, and so on. Numbering then wraps around to the next
  row. Column indexing (the default for matrices) has the cell "1" in
  the upper left corner of the matrix. The cell "2" is below it, and so
  on. The numbering then wraps around to the top of the next column.

- val:

  One or more values. If more the number of cells specified is greater
  than the number of values in val, then values in val will be recycled.

## Value

A data frame (getValueByCell) with cell numbers (in row format), or a
SpatRaster (setValueByCell).

## See also

[`terra::setValues()`](https://rspatial.github.io/terra/reference/setValues.html),
[`terra::values()`](https://rspatial.github.io/terra/reference/values.html)

## Examples

``` r

library(terra)
x <- rast(nrow=10, ncol=10)
x[] <- round(10 * runif(100))

cell <- c(1, 20, 40, 80)
getValueByCell(x, cell = cell)
#>    cell lyr.1
#> 1     1     9
#> 20   20     5
#> 40   40     2
#> 80   80    10
getValueByCell(x, cell = cell, format = 'matrix')
#>    cell lyr.1
#> 1     1     9
#> 92   92     5
#> 94   94     6
#> 98   98     5

y <- setValueByCell(x, val = 20, cell = cell)
plot(y)

z <- setValueByCell(x, val = 30, cell = cell, format = 'matrix')

plot(c(x, y, z))

```

# Interpolate values from a series of rasters

This function returns a series of rasters interpolated from another
series of rasters. For example, the input might represent rasters of a
process measured at times t, t + 1, and t + 4. The rasters at t + 2 and
t + 3 could be interpolated based on the values in the other rasters.
Note that this function can take a lot of time and memory, even for
relatively small rasters.

## Usage

``` r
interpolateRasts(
  rasts,
  interpFrom,
  interpTo,
  type = "linear",
  onFail = NA,
  useRasts = FALSE,
  na.rm = TRUE,
  verbose = TRUE,
  ...
)
```

## Arguments

- rasts:

  A "stack" of SpatRasterss.

- interpFrom:

  Numeric vector, one value per raster in rasts. Values represent
  "distance" along the set of rasters rasters (e.g., time).

- interpTo:

  Numeric vector, values of "distances" at which to interpolate the
  rasters.

- type:

  Character. The type of model used to do the interpolation. Note that
  some of these (the first few) are guaranteed to go through every point
  being interpolated from. The second set, however, are effectively
  regressions so are not guaranteed to do through *any* of the points.
  Note that some methods cannot handle cases where at least some series
  of cells have \< a given number of non-NA values (e.g., smooth splines
  will not work if there are \< 4 cells with non-NA values).

  - linear: A model based on linear segments "fastened" at each value of
    interpFrom. The segments will intersect each value being
    interpolated from.

  - spline: A natural splines-based model. Splines will intersect each
    value being interpolated from.

  - gam: A generalized additive model. Note that the GAM is *not*
    guaranteed to intersect each value being interpolated from.
    Arguments to [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)
    can be supplied via .... Especially note the family argument! You
    can use the onFail argument with this method since in some cases
    [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html) if there are
    too few data points.

  - glm: A generalized linear model. Note that the GLM is *not*
    guaranteed to intersect each value being interpolated from.
    Arguments to [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html)
    can be supplied via .... Especially note the family argument (the
    main reason for why you would use a GLM versus just linear
    interpolation)! You can use the onFail argument with this method
    since in some cases
    [`stats::glm()`](https://rdrr.io/r/stats/glm.html) if there are too
    few data points.

  - ns: A natural splines model. Note that the NS is *not* guaranteed to
    intersect each value being interpolated from. Arguments to
    [`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md)
    can be supplied via .... Especially note the family argument and the
    df argument! If df is not supplied, then the number of splines
    attempted will be equal to 1:(length(interpFrom) - 1). You can use
    the onFail argument with this method.

  - poly: A polynomial model. This method constructs an *n*-degree
    polynomial where *n* = length(interpFrom) - 1. The most parsimonious
    model is then selected from all possible subsets of models
    (including an intercept-only model) using AICc. This method is *not*
    guaranteed to intersect each value being interpolated from.
    Arguments to [`glm()`](https://rdrr.io/r/stats/glm.html) can be
    supplied via .... Especially note the family argument! If family is
    not supplied, then the response is assumed to have a Gaussian
    distribution. You can use the onFail argument with this method.

  - bs: A basis-spline model. This method constructs a series of models
    with *n*-degree basis-spline model where *n* ranges from 3 to
    length(interpFrom) - 1. The most parsimonious model is then selected
    from all possible subsets of models (including an intercept-only
    model) using AICc. This method is *not* guaranteed to intersect each
    value being interpolated from. Arguments to
    [`glm()`](https://rdrr.io/r/stats/glm.html) can be supplied via ....
    Especially note the family argument! If family is not supplied, then
    the response is assumed to have a Gaussian distribution. You can use
    the onFail argument with this method.

  - smooth.spline: A smooth-spline model (see
    [`smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html)).
    This method is *not* guaranteed to intersect each value being
    interpolated from. Arguments to
    [`smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html) can
    be supplied via .... Unlike some other methods, a family cannot be
    specified (Gaussian is assumed)! You can use the onFail argument
    with this method.

- onFail:

  Either NA (default) or any one of 'linear', 'spline', or 'poly'. If a
  method specified by type fails (i.e., because there are fewer than the
  required number of values to interpolate from), this method is used in
  its place. If this is NA and the method fails, then an error occurs.

- useRasts:

  Logical. If FALSE (default), then the calculations are done using
  arrays. This can be substantially faster than using rasters (when
  useRasts = TRUE), but also run into memory issues.

- na.rm:

  Logical, if TRUE (default) then ignore cases where all values in the
  same cells across rasters from which interpolations are made are NA
  (i.e., do not throw an error). If FALSE, then throw an error when this
  occurs.

- verbose:

  Logical. If TRUE (default), display progress.

- ...:

  Other arguments passed to approx or spline (*do not* include any of
  these arguments: x, y, or xout), or to
  [`glm()`](https://rdrr.io/r/stats/glm.html),
  [`mgcv::gam()`](https://rdrr.io/pkg/mgcv/man/gam.html), or
  [`smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html).

## Value

A SpatRaster "stack" with one layer per element in interpTo.

## Details

This function can be very memory-intensive for large rasters. It may
speed things up (and make them possible) to do interpolations piece by
piece (e.g., instead of interpolating between times t0, t1, t2, t3, ...,
interpolate between t0 and t1, then t1 and t2, etc. This may give
results that differ from using the entire set, however, depending on
what type of interpolation is used. Note that using linear and splines
will often yield very similar results, except that in a small number of
cases splines may produce very extreme interpolated values.

## See also

[`terra::approximate()`](https://rspatial.github.io/terra/reference/approximate.html),
[`stats::approxfun()`](https://rdrr.io/r/stats/approxfun.html),
[`stats::splinefun()`](https://rdrr.io/r/stats/splinefun.html),
[`trainNS()`](https://adamlilith.github.io/enmSdmX/reference/trainNs.md),
[`glm()`](https://rdrr.io/r/stats/glm.html), ,
[`splines::bs()`](https://rdrr.io/r/splines/bs.html),
[`stats::smooth.spline()`](https://rdrr.io/r/stats/smooth.spline.html).

## Examples

``` r

# \donttest{
# NB: The example below can take a few minutes to run.

library(terra)

interpFrom <- c(1, 3, 4, 8, 10, 11, 15)
interpTo <- 1:15
rx <- rast(nrows=10, ncols=10)
r1 <- setValues(rx, rnorm(100, 1))
r3 <- setValues(rx, rnorm(100, 3))
r4 <- setValues(rx, rnorm(100, 5))
r8 <- setValues(rx, rnorm(100, 11))
r10 <- setValues(rx, rnorm(100, 3))
r11 <- setValues(rx, rnorm(100, 5))
r15 <- setValues(rx, rnorm(100, 13))
rasts <- c(r1, r3, r4, r8, r10, r11, r15)
names(rasts) <- paste0('rasts', interpFrom)

linear <- interpolateRasts(rasts, interpFrom, interpTo)
#> 
  |                                                                      
  |=                                                               |   1%
  |                                                                      
  |=                                                               |   2%
  |                                                                      
  |==                                                              |   3%
  |                                                                      
  |===                                                             |   4%
  |                                                                      
  |===                                                             |   5%
  |                                                                      
  |====                                                            |   6%
  |                                                                      
  |=====                                                           |   7%
  |                                                                      
  |=====                                                           |   8%
  |                                                                      
  |======                                                          |   9%
  |                                                                      
  |======                                                          |  10%
  |                                                                      
  |=======                                                         |  11%
  |                                                                      
  |========                                                        |  12%
  |                                                                      
  |========                                                        |  13%
  |                                                                      
  |=========                                                       |  14%
  |                                                                      
  |==========                                                      |  15%
  |                                                                      
  |==========                                                      |  16%
  |                                                                      
  |===========                                                     |  17%
  |                                                                      
  |============                                                    |  18%
  |                                                                      
  |============                                                    |  19%
  |                                                                      
  |=============                                                   |  20%
  |                                                                      
  |==============                                                  |  21%
  |                                                                      
  |==============                                                  |  22%
  |                                                                      
  |===============                                                 |  23%
  |                                                                      
  |================                                                |  24%
  |                                                                      
  |================                                                |  25%
  |                                                                      
  |=================                                               |  26%
  |                                                                      
  |=================                                               |  27%
  |                                                                      
  |==================                                              |  28%
  |                                                                      
  |===================                                             |  29%
  |                                                                      
  |===================                                             |  30%
  |                                                                      
  |====================                                            |  31%
  |                                                                      
  |=====================                                           |  32%
  |                                                                      
  |=====================                                           |  33%
  |                                                                      
  |======================                                          |  34%
  |                                                                      
  |=======================                                         |  35%
  |                                                                      
  |=======================                                         |  36%
  |                                                                      
  |========================                                        |  37%
  |                                                                      
  |=========================                                       |  38%
  |                                                                      
  |=========================                                       |  39%
  |                                                                      
  |==========================                                      |  40%
  |                                                                      
  |===========================                                     |  41%
  |                                                                      
  |===========================                                     |  42%
  |                                                                      
  |============================                                    |  43%
  |                                                                      
  |============================                                    |  44%
  |                                                                      
  |=============================                                   |  45%
  |                                                                      
  |==============================                                  |  46%
  |                                                                      
  |==============================                                  |  47%
  |                                                                      
  |===============================                                 |  48%
  |                                                                      
  |================================                                |  49%
  |                                                                      
  |================================                                |  51%
  |                                                                      
  |=================================                               |  52%
  |                                                                      
  |==================================                              |  53%
  |                                                                      
  |==================================                              |  54%
  |                                                                      
  |===================================                             |  55%
  |                                                                      
  |====================================                            |  56%
  |                                                                      
  |====================================                            |  57%
  |                                                                      
  |=====================================                           |  58%
  |                                                                      
  |=====================================                           |  59%
  |                                                                      
  |======================================                          |  60%
  |                                                                      
  |=======================================                         |  61%
  |                                                                      
  |=======================================                         |  62%
  |                                                                      
  |========================================                        |  63%
  |                                                                      
  |=========================================                       |  64%
  |                                                                      
  |=========================================                       |  65%
  |                                                                      
  |==========================================                      |  66%
  |                                                                      
  |===========================================                     |  67%
  |                                                                      
  |===========================================                     |  68%
  |                                                                      
  |============================================                    |  69%
  |                                                                      
  |=============================================                   |  70%
  |                                                                      
  |=============================================                   |  71%
  |                                                                      
  |==============================================                  |  72%
  |                                                                      
  |===============================================                 |  73%
  |                                                                      
  |===============================================                 |  74%
  |                                                                      
  |================================================                |  75%
  |                                                                      
  |================================================                |  76%
  |                                                                      
  |=================================================               |  77%
  |                                                                      
  |==================================================              |  78%
  |                                                                      
  |==================================================              |  79%
  |                                                                      
  |===================================================             |  80%
  |                                                                      
  |====================================================            |  81%
  |                                                                      
  |====================================================            |  82%
  |                                                                      
  |=====================================================           |  83%
  |                                                                      
  |======================================================          |  84%
  |                                                                      
  |======================================================          |  85%
  |                                                                      
  |=======================================================         |  86%
  |                                                                      
  |========================================================        |  87%
  |                                                                      
  |========================================================        |  88%
  |                                                                      
  |=========================================================       |  89%
  |                                                                      
  |==========================================================      |  90%
  |                                                                      
  |==========================================================      |  91%
  |                                                                      
  |===========================================================     |  92%
  |                                                                      
  |===========================================================     |  93%
  |                                                                      
  |============================================================    |  94%
  |                                                                      
  |=============================================================   |  95%
  |                                                                      
  |=============================================================   |  96%
  |                                                                      
  |==============================================================  |  97%
  |                                                                      
  |=============================================================== |  98%
  |                                                                      
  |=============================================================== |  99%
  |                                                                      
  |================================================================| 100%
#>  Compiling rasters...
spline <- interpolateRasts(rasts, interpFrom, interpTo, type='spline')
#> 
  |                                                                      
  |=                                                               |   1%
  |                                                                      
  |=                                                               |   2%
  |                                                                      
  |==                                                              |   3%
  |                                                                      
  |===                                                             |   4%
  |                                                                      
  |===                                                             |   5%
  |                                                                      
  |====                                                            |   6%
  |                                                                      
  |=====                                                           |   7%
  |                                                                      
  |=====                                                           |   8%
  |                                                                      
  |======                                                          |   9%
  |                                                                      
  |======                                                          |  10%
  |                                                                      
  |=======                                                         |  11%
  |                                                                      
  |========                                                        |  12%
  |                                                                      
  |========                                                        |  13%
  |                                                                      
  |=========                                                       |  14%
  |                                                                      
  |==========                                                      |  15%
  |                                                                      
  |==========                                                      |  16%
  |                                                                      
  |===========                                                     |  17%
  |                                                                      
  |============                                                    |  18%
  |                                                                      
  |============                                                    |  19%
  |                                                                      
  |=============                                                   |  20%
  |                                                                      
  |==============                                                  |  21%
  |                                                                      
  |==============                                                  |  22%
  |                                                                      
  |===============                                                 |  23%
  |                                                                      
  |================                                                |  24%
  |                                                                      
  |================                                                |  25%
  |                                                                      
  |=================                                               |  26%
  |                                                                      
  |=================                                               |  27%
  |                                                                      
  |==================                                              |  28%
  |                                                                      
  |===================                                             |  29%
  |                                                                      
  |===================                                             |  30%
  |                                                                      
  |====================                                            |  31%
  |                                                                      
  |=====================                                           |  32%
  |                                                                      
  |=====================                                           |  33%
  |                                                                      
  |======================                                          |  34%
  |                                                                      
  |=======================                                         |  35%
  |                                                                      
  |=======================                                         |  36%
  |                                                                      
  |========================                                        |  37%
  |                                                                      
  |=========================                                       |  38%
  |                                                                      
  |=========================                                       |  39%
  |                                                                      
  |==========================                                      |  40%
  |                                                                      
  |===========================                                     |  41%
  |                                                                      
  |===========================                                     |  42%
  |                                                                      
  |============================                                    |  43%
  |                                                                      
  |============================                                    |  44%
  |                                                                      
  |=============================                                   |  45%
  |                                                                      
  |==============================                                  |  46%
  |                                                                      
  |==============================                                  |  47%
  |                                                                      
  |===============================                                 |  48%
  |                                                                      
  |================================                                |  49%
  |                                                                      
  |================================                                |  51%
  |                                                                      
  |=================================                               |  52%
  |                                                                      
  |==================================                              |  53%
  |                                                                      
  |==================================                              |  54%
  |                                                                      
  |===================================                             |  55%
  |                                                                      
  |====================================                            |  56%
  |                                                                      
  |====================================                            |  57%
  |                                                                      
  |=====================================                           |  58%
  |                                                                      
  |=====================================                           |  59%
  |                                                                      
  |======================================                          |  60%
  |                                                                      
  |=======================================                         |  61%
  |                                                                      
  |=======================================                         |  62%
  |                                                                      
  |========================================                        |  63%
  |                                                                      
  |=========================================                       |  64%
  |                                                                      
  |=========================================                       |  65%
  |                                                                      
  |==========================================                      |  66%
  |                                                                      
  |===========================================                     |  67%
  |                                                                      
  |===========================================                     |  68%
  |                                                                      
  |============================================                    |  69%
  |                                                                      
  |=============================================                   |  70%
  |                                                                      
  |=============================================                   |  71%
  |                                                                      
  |==============================================                  |  72%
  |                                                                      
  |===============================================                 |  73%
  |                                                                      
  |===============================================                 |  74%
  |                                                                      
  |================================================                |  75%
  |                                                                      
  |================================================                |  76%
  |                                                                      
  |=================================================               |  77%
  |                                                                      
  |==================================================              |  78%
  |                                                                      
  |==================================================              |  79%
  |                                                                      
  |===================================================             |  80%
  |                                                                      
  |====================================================            |  81%
  |                                                                      
  |====================================================            |  82%
  |                                                                      
  |=====================================================           |  83%
  |                                                                      
  |======================================================          |  84%
  |                                                                      
  |======================================================          |  85%
  |                                                                      
  |=======================================================         |  86%
  |                                                                      
  |========================================================        |  87%
  |                                                                      
  |========================================================        |  88%
  |                                                                      
  |=========================================================       |  89%
  |                                                                      
  |==========================================================      |  90%
  |                                                                      
  |==========================================================      |  91%
  |                                                                      
  |===========================================================     |  92%
  |                                                                      
  |===========================================================     |  93%
  |                                                                      
  |============================================================    |  94%
  |                                                                      
  |=============================================================   |  95%
  |                                                                      
  |=============================================================   |  96%
  |                                                                      
  |==============================================================  |  97%
  |                                                                      
  |=============================================================== |  98%
  |                                                                      
  |=============================================================== |  99%
  |                                                                      
  |================================================================| 100%
#>  Compiling rasters...
gam <- interpolateRasts(rasts, interpFrom, interpTo, type='gam', onFail='linear')
#> 
  |                                                                      
  |=                                                               |   1%
  |                                                                      
  |=                                                               |   2%
  |                                                                      
  |==                                                              |   3%
  |                                                                      
  |===                                                             |   4%
  |                                                                      
  |===                                                             |   5%
  |                                                                      
  |====                                                            |   6%
  |                                                                      
  |=====                                                           |   7%
  |                                                                      
  |=====                                                           |   8%
  |                                                                      
  |======                                                          |   9%
  |                                                                      
  |======                                                          |  10%
  |                                                                      
  |=======                                                         |  11%
  |                                                                      
  |========                                                        |  12%
  |                                                                      
  |========                                                        |  13%
  |                                                                      
  |=========                                                       |  14%
  |                                                                      
  |==========                                                      |  15%
  |                                                                      
  |==========                                                      |  16%
  |                                                                      
  |===========                                                     |  17%
  |                                                                      
  |============                                                    |  18%
  |                                                                      
  |============                                                    |  19%
  |                                                                      
  |=============                                                   |  20%
  |                                                                      
  |==============                                                  |  21%
  |                                                                      
  |==============                                                  |  22%
  |                                                                      
  |===============                                                 |  23%
  |                                                                      
  |================                                                |  24%
  |                                                                      
  |================                                                |  25%
  |                                                                      
  |=================                                               |  26%
  |                                                                      
  |=================                                               |  27%
  |                                                                      
  |==================                                              |  28%
  |                                                                      
  |===================                                             |  29%
  |                                                                      
  |===================                                             |  30%
  |                                                                      
  |====================                                            |  31%
  |                                                                      
  |=====================                                           |  32%
  |                                                                      
  |=====================                                           |  33%
  |                                                                      
  |======================                                          |  34%
  |                                                                      
  |=======================                                         |  35%
  |                                                                      
  |=======================                                         |  36%
  |                                                                      
  |========================                                        |  37%
  |                                                                      
  |=========================                                       |  38%
  |                                                                      
  |=========================                                       |  39%
  |                                                                      
  |==========================                                      |  40%
  |                                                                      
  |===========================                                     |  41%
  |                                                                      
  |===========================                                     |  42%
  |                                                                      
  |============================                                    |  43%
  |                                                                      
  |============================                                    |  44%
  |                                                                      
  |=============================                                   |  45%
  |                                                                      
  |==============================                                  |  46%
  |                                                                      
  |==============================                                  |  47%
  |                                                                      
  |===============================                                 |  48%
  |                                                                      
  |================================                                |  49%
  |                                                                      
  |================================                                |  51%
  |                                                                      
  |=================================                               |  52%
  |                                                                      
  |==================================                              |  53%
  |                                                                      
  |==================================                              |  54%
  |                                                                      
  |===================================                             |  55%
  |                                                                      
  |====================================                            |  56%
  |                                                                      
  |====================================                            |  57%
  |                                                                      
  |=====================================                           |  58%
  |                                                                      
  |=====================================                           |  59%
  |                                                                      
  |======================================                          |  60%
  |                                                                      
  |=======================================                         |  61%
  |                                                                      
  |=======================================                         |  62%
  |                                                                      
  |========================================                        |  63%
  |                                                                      
  |=========================================                       |  64%
  |                                                                      
  |=========================================                       |  65%
  |                                                                      
  |==========================================                      |  66%
  |                                                                      
  |===========================================                     |  67%
  |                                                                      
  |===========================================                     |  68%
  |                                                                      
  |============================================                    |  69%
  |                                                                      
  |=============================================                   |  70%
  |                                                                      
  |=============================================                   |  71%
  |                                                                      
  |==============================================                  |  72%
  |                                                                      
  |===============================================                 |  73%
  |                                                                      
  |===============================================                 |  74%
  |                                                                      
  |================================================                |  75%
  |                                                                      
  |================================================                |  76%
  |                                                                      
  |=================================================               |  77%
  |                                                                      
  |==================================================              |  78%
  |                                                                      
  |==================================================              |  79%
  |                                                                      
  |===================================================             |  80%
  |                                                                      
  |====================================================            |  81%
  |                                                                      
  |====================================================            |  82%
  |                                                                      
  |=====================================================           |  83%
  |                                                                      
  |======================================================          |  84%
  |                                                                      
  |======================================================          |  85%
  |                                                                      
  |=======================================================         |  86%
  |                                                                      
  |========================================================        |  87%
  |                                                                      
  |========================================================        |  88%
  |                                                                      
  |=========================================================       |  89%
  |                                                                      
  |==========================================================      |  90%
  |                                                                      
  |==========================================================      |  91%
  |                                                                      
  |===========================================================     |  92%
  |                                                                      
  |===========================================================     |  93%
  |                                                                      
  |============================================================    |  94%
  |                                                                      
  |=============================================================   |  95%
  |                                                                      
  |=============================================================   |  96%
  |                                                                      
  |==============================================================  |  97%
  |                                                                      
  |=============================================================== |  98%
  |                                                                      
  |=============================================================== |  99%
  |                                                                      
  |================================================================| 100%
#>  Compiling rasters...
ns <- interpolateRasts(rasts, interpFrom, interpTo, type='ns', onFail='linear', verbose=FALSE)
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
#> Warning: Predictors do not seem to be centered and scaled. Model may be unstable.
poly <- interpolateRasts(rasts, interpFrom, interpTo, type='poly', onFail='linear')
#> 
  |                                                                      
  |=                                                               |   1%
  |                                                                      
  |=                                                               |   2%
  |                                                                      
  |==                                                              |   3%
  |                                                                      
  |===                                                             |   4%
  |                                                                      
  |===                                                             |   5%
  |                                                                      
  |====                                                            |   6%
  |                                                                      
  |=====                                                           |   7%
  |                                                                      
  |=====                                                           |   8%
  |                                                                      
  |======                                                          |   9%
  |                                                                      
  |======                                                          |  10%
  |                                                                      
  |=======                                                         |  11%
  |                                                                      
  |========                                                        |  12%
  |                                                                      
  |========                                                        |  13%
  |                                                                      
  |=========                                                       |  14%
  |                                                                      
  |==========                                                      |  15%
  |                                                                      
  |==========                                                      |  16%
  |                                                                      
  |===========                                                     |  17%
  |                                                                      
  |============                                                    |  18%
  |                                                                      
  |============                                                    |  19%
  |                                                                      
  |=============                                                   |  20%
  |                                                                      
  |==============                                                  |  21%
  |                                                                      
  |==============                                                  |  22%
  |                                                                      
  |===============                                                 |  23%
  |                                                                      
  |================                                                |  24%
  |                                                                      
  |================                                                |  25%
  |                                                                      
  |=================                                               |  26%
  |                                                                      
  |=================                                               |  27%
  |                                                                      
  |==================                                              |  28%
  |                                                                      
  |===================                                             |  29%
  |                                                                      
  |===================                                             |  30%
  |                                                                      
  |====================                                            |  31%
  |                                                                      
  |=====================                                           |  32%
  |                                                                      
  |=====================                                           |  33%
  |                                                                      
  |======================                                          |  34%
  |                                                                      
  |=======================                                         |  35%
  |                                                                      
  |=======================                                         |  36%
  |                                                                      
  |========================                                        |  37%
  |                                                                      
  |=========================                                       |  38%
  |                                                                      
  |=========================                                       |  39%
  |                                                                      
  |==========================                                      |  40%
  |                                                                      
  |===========================                                     |  41%
  |                                                                      
  |===========================                                     |  42%
  |                                                                      
  |============================                                    |  43%
  |                                                                      
  |============================                                    |  44%
  |                                                                      
  |=============================                                   |  45%
  |                                                                      
  |==============================                                  |  46%
  |                                                                      
  |==============================                                  |  47%
  |                                                                      
  |===============================                                 |  48%
  |                                                                      
  |================================                                |  49%
  |                                                                      
  |================================                                |  51%
  |                                                                      
  |=================================                               |  52%
  |                                                                      
  |==================================                              |  53%
  |                                                                      
  |==================================                              |  54%
  |                                                                      
  |===================================                             |  55%
  |                                                                      
  |====================================                            |  56%
  |                                                                      
  |====================================                            |  57%
  |                                                                      
  |=====================================                           |  58%
  |                                                                      
  |=====================================                           |  59%
  |                                                                      
  |======================================                          |  60%
  |                                                                      
  |=======================================                         |  61%
  |                                                                      
  |=======================================                         |  62%
  |                                                                      
  |========================================                        |  63%
  |                                                                      
  |=========================================                       |  64%
  |                                                                      
  |=========================================                       |  65%
  |                                                                      
  |==========================================                      |  66%
  |                                                                      
  |===========================================                     |  67%
  |                                                                      
  |===========================================                     |  68%
  |                                                                      
  |============================================                    |  69%
  |                                                                      
  |=============================================                   |  70%
  |                                                                      
  |=============================================                   |  71%
  |                                                                      
  |==============================================                  |  72%
  |                                                                      
  |===============================================                 |  73%
  |                                                                      
  |===============================================                 |  74%
  |                                                                      
  |================================================                |  75%
  |                                                                      
  |================================================                |  76%
  |                                                                      
  |=================================================               |  77%
  |                                                                      
  |==================================================              |  78%
  |                                                                      
  |==================================================              |  79%
  |                                                                      
  |===================================================             |  80%
  |                                                                      
  |====================================================            |  81%
  |                                                                      
  |====================================================            |  82%
  |                                                                      
  |=====================================================           |  83%
  |                                                                      
  |======================================================          |  84%
  |                                                                      
  |======================================================          |  85%
  |                                                                      
  |=======================================================         |  86%
  |                                                                      
  |========================================================        |  87%
  |                                                                      
  |========================================================        |  88%
  |                                                                      
  |=========================================================       |  89%
  |                                                                      
  |==========================================================      |  90%
  |                                                                      
  |==========================================================      |  91%
  |                                                                      
  |===========================================================     |  92%
  |                                                                      
  |===========================================================     |  93%
  |                                                                      
  |============================================================    |  94%
  |                                                                      
  |=============================================================   |  95%
  |                                                                      
  |=============================================================   |  96%
  |                                                                      
  |==============================================================  |  97%
  |                                                                      
  |=============================================================== |  98%
  |                                                                      
  |=============================================================== |  99%
  |                                                                      
  |================================================================| 100%
#>  Compiling rasters...
bs <- interpolateRasts(rasts, interpFrom, interpTo, type='bs', onFail='linear')
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=                                                               |   1%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=                                                               |   2%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==                                                              |   3%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===                                                             |   4%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===                                                             |   5%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |====                                                            |   6%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=====                                                           |   7%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=====                                                           |   8%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |======                                                          |   9%
  |                                                                      
  |======                                                          |  10%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=======                                                         |  11%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |========                                                        |  12%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |========                                                        |  13%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=========                                                       |  14%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==========                                                      |  15%
  |                                                                      
  |==========                                                      |  16%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========                                                     |  17%
  |                                                                      
  |============                                                    |  18%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |============                                                    |  19%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=============                                                   |  20%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==============                                                  |  21%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==============                                                  |  22%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===============                                                 |  23%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |================                                                |  24%
  |                                                                      
  |================                                                |  25%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=================                                               |  26%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=================                                               |  27%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==================                                              |  28%
  |                                                                      
  |===================                                             |  29%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===================                                             |  30%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |====================                                            |  31%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=====================                                           |  32%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=====================                                           |  33%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |======================                                          |  34%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=======================                                         |  35%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=======================                                         |  36%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |========================                                        |  37%
  |                                                                      
  |=========================                                       |  38%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=========================                                       |  39%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==========================                                      |  40%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========================                                     |  41%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========================                                     |  42%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |============================                                    |  43%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |============================                                    |  44%
  |                                                                      
  |=============================                                   |  45%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==============================                                  |  46%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==============================                                  |  47%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===============================                                 |  48%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |================================                                |  49%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |================================                                |  51%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=================================                               |  52%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==================================                              |  53%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==================================                              |  54%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===================================                             |  55%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |====================================                            |  56%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |====================================                            |  57%
  |                                                                      
  |=====================================                           |  58%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=====================================                           |  59%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |======================================                          |  60%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=======================================                         |  61%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=======================================                         |  62%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |========================================                        |  63%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=========================================                       |  64%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=========================================                       |  65%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==========================================                      |  66%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========================================                     |  67%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========================================                     |  68%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |============================================                    |  69%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=============================================                   |  70%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=============================================                   |  71%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==============================================                  |  72%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===============================================                 |  73%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===============================================                 |  74%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |================================================                |  75%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |================================================                |  76%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=================================================               |  77%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==================================================              |  78%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==================================================              |  79%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===================================================             |  80%
  |                                                                      
  |====================================================            |  81%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |====================================================            |  82%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=====================================================           |  83%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |======================================================          |  84%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |======================================================          |  85%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=======================================================         |  86%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |========================================================        |  87%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |========================================================        |  88%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=========================================================       |  89%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==========================================================      |  90%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==========================================================      |  91%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========================================================     |  92%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |===========================================================     |  93%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |============================================================    |  94%
  |                                                                      
  |=============================================================   |  95%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=============================================================   |  96%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |==============================================================  |  97%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=============================================================== |  98%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |=============================================================== |  99%
#> Warning: prediction from rank-deficient fit; attr(*, "non-estim") has doubtful cases
#> 
  |                                                                      
  |================================================================| 100%
#>  Compiling rasters...
ss <- interpolateRasts(rasts, interpFrom, interpTo, type='smooth.spline', onFail='linear',
verbose=FALSE)

# examine trends for a particular point on the landscape
pts <- matrix(c(-9, 13), ncol = 2)
pts <- vect(pts)
linearExt <- unlist(terra::extract(linear, pts, ID=FALSE))
splineExt <- unlist(terra::extract(spline, pts, ID=FALSE))
gamExt <- unlist(terra::extract(gam, pts, ID=FALSE))
nsExt <- unlist(terra::extract(ns, pts, ID=FALSE))
polyExt <- unlist(terra::extract(poly, pts, ID=FALSE))
bsExt <- unlist(terra::extract(bs, pts, ID=FALSE))
ssExt <- unlist(terra::extract(ss, pts, ID=FALSE))

mins <- min(linearExt, splineExt, gamExt, nsExt, polyExt, bsExt, ssExt)
maxs <- max(linearExt, splineExt, gamExt, nsExt, polyExt, bsExt, ssExt)

plot(interpTo, linearExt, type='l', lwd=2, ylim=c(mins, maxs), ylab='Value')
lines(interpTo, splineExt, col='blue')
lines(interpTo, gamExt, col='green')
lines(interpTo, nsExt, col='orange')
lines(interpTo, polyExt, col='gray')
lines(interpTo, bsExt, col='magenta')
lines(interpTo, ssExt, col='cyan')

ext <- unlist(extract(rasts, pts, ID = FALSE))
points(interpFrom, ext)

legend('topleft', inset=0.01, lty=c(rep(1, 7), NA),
legend=c('linear', 'spline', 'GAM', 'NS', 'polynomial', 'B-spline',
'Smooth spline', 'Observed'), col=c('black', 'blue', 'green',
'orange', 'gray', 'magenta', 'cyan'), pch=c(rep(NA, 7), 1))


# }
```

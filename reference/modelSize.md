# Number of response data in a model object

This function returns the number of response data used in a model (i.e.,
the sample size). If the data are binary it can return the number of 1s
and 0s.

## Usage

``` r
modelSize(x, binary = TRUE, graceful = TRUE)
```

## Arguments

- x:

  A model object. This can be of many classes, including "gbm", "glm",
  "gam", "MaxEnt", and so on.

- binary:

  If TRUE (default) then the number of 1s and 0s in the response data is
  returned. If FALSE then the returned values is the total number of
  response data.

- graceful:

  If TRUE (default), then the function returns NA if the function cannot
  determine the sample size from the model object. If FALSE, then the
  function exits with an error.

## Value

One or two named integers.

## Examples

``` r

set.seed(123)
y <- runif(1:101)^2
yBinary <- as.integer(y > 0.6)
x <- data.frame(x1=1:101, x2=rnorm(101))
model <- lm(y ~ x1 + x2, data=x)
modelBinary <- glm(yBinary ~ x1 + x2, data=x, family='binomial')
modelSize(model, FALSE)
#> sampleSize 
#>        101 
modelSize(model, TRUE) # not binary input... notice warning
#> Warning: Model does not seem to be using a binary response.TRUE
#> num1s num0s 
#>     0     0 
modelSize(modelBinary)
#> num1s num0s 
#>    24    77 
modelSize(modelBinary, FALSE)
#> sampleSize 
#>        101 
```

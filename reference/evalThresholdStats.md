# Thresholded evaluation statistics

This function calculates a series of evaluation statistics based on a
threshold or thresholds used to convert continuous predictions to binary
predictions.

## Usage

``` r
evalThresholdStats(
  thresholds,
  pres,
  contrast,
  presWeight = rep(1, length(pres)),
  contrastWeight = rep(1, length(contrast)),
  delta = 0.001,
  na.rm = FALSE,
  bg = NULL,
  bgWeight = NULL,
  ...
)
```

## Arguments

- thresholds:

  Numeric or numeric vector. Threshold(s) at which to calculate
  sensitivity and specificity.

- pres:

  Numeric vector. Predicted values at test presences

- contrast:

  Numeric vector. Predicted values at background/absence sites.

- presWeight:

  Numeric vector same length as pres. Relative weights of presence
  sites. The default is to assign each presence a weight of 1.

- contrastWeight:

  Numeric vector same length as contrast. Relative weights of background
  sites. The default is to assign each presence a weight of 1.

- delta:

  Positive numeric \>0 in the range `[0, 1]` and usually very small.
  This value is used only if calculating the SEDI threshold when any
  true positive rate or false negative rate is 0 or the false negative
  rate is 1. Since SEDI uses log(x) and log(1 - x), values of 0 and 1
  will produce NAs. To obviate this, a small amount can be added to
  rates that equal 0 and subtracted from rates that equal 1.

- na.rm:

  Logical. If TRUE then remove any presences and associated weights and
  background predictions and associated weights with NAs.

- bg:

  Same as contrast. Included for backwards compatibility. Ignored if
  contrast is not NULL.

- bgWeight:

  Same as contrastWeight. Included for backwards compatibility. Ignored
  if contrastWeight is not NULL.

- ...:

  Other arguments (unused).

## Value

8-column matrix with the following named columns. *a* = weight of
presences \>= threshold, *b* = weight of backgrounds \>= threshold, *c*
= weight of presences \< threshold, *d* = weight of backgrounds \<
threshold, and *N* = sum of presence and background weights.

- 'threshold': Threshold

- 'sensitivity': Sensitivity (*a* / (*a* + *c*))

- 'specificity': Specificity (*d* / (*d* + *b*))

- 'ccr': Correct classification rate ((*a* + *d*) / *N*)

- 'ppp': Positive predictive power (*a* / (*a* + *b*))

- 'npp': Negative predictive power (*d* / (*c* + *d*))

- 'mr': Misclassification rate ((*b* + *c*) / *N*) Fielding, A.H. and
  J.F. Bell. 1997. A review of methods for the assessment of prediction
  errors in conservation presence/absence models. *Environmental
  Conservation* 24:38-49.
  [doi:10.1017/S0376892997000088](https://doi.org/10.1017/S0376892997000088)

## See also

[`predicts::threshold()`](https://rdrr.io/pkg/predicts/man/threshold.html),
[`predicts::pa_evaluate()`](https://rdrr.io/pkg/predicts/man/pa_evaluate.html),
[`evalAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalAUC.md),
[`evalMultiAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalMultiAUC.md),
[`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md),
[`evalThreshold()`](https://adamlilith.github.io/enmSdmX/reference/evalThreshold.md),
[`evalTjursR2()`](https://adamlilith.github.io/enmSdmX/reference/evalTjursR2.md),
[`evalTSS()`](https://adamlilith.github.io/enmSdmX/reference/evalTSS.md)

## Examples

``` r
set.seed(123)

# set of bad and good predictions at presences
bad <- runif(100)^2
good <- runif(100)^0.1
hist(good, breaks=seq(0, 1, by=0.1), border='green', main='Presences')
hist(bad, breaks=seq(0, 1, by=0.1), border='red', add=TRUE)

pres <- c(bad, good)
contrast <- runif(1000)
thresholds <- c(0.1, 0.5, 0.9)
evalThresholdStats(thresholds, pres, contrast)
#>      threshold sensitivity specificity       ccr       ppp       npp        mr
#> [1,]       0.1       0.850       0.104 0.2283333 0.1594747 0.7761194 0.7716667
#> [2,]       0.5       0.645       0.506 0.5291667 0.2070626 0.8769497 0.4708333
#> [3,]       0.9       0.370       0.913 0.8225000 0.4596273 0.8787295 0.1775000

# upweight bad predictions
presWeight <- c(rep(1, 100), rep(0.1, 100))
evalThresholdStats(thresholds, pres, contrast, presWeight=presWeight)
#>      threshold sensitivity specificity       ccr        ppp       npp        mr
#> [1,]       0.1   0.7272727       0.104 0.1657658 0.08196721 0.7761194 0.8342342
#> [2,]       0.5   0.3545455       0.506 0.4909910 0.07317073 0.8769497 0.5090090
#> [3,]       0.9   0.1081818       0.913 0.8332432 0.12032356 0.9029770 0.1667568

# upweight good predictions
presWeight <- c(rep(0.1, 100), rep(1, 100))
evalThresholdStats(thresholds, pres, contrast, presWeight=presWeight)
#>      threshold sensitivity specificity       ccr       ppp       npp        mr
#> [1,]       0.1   0.9727273       0.104 0.1900901 0.1066800 0.9719626 0.8099099
#> [2,]       0.5   0.9354545       0.506 0.5485586 0.1723907 0.9861625 0.4514414
#> [3,]       0.9   0.6318182       0.913 0.8851351 0.4440895 0.9575249 0.1148649
```

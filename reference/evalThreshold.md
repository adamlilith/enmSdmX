# Weighted thresholds for predictions

This function is similar to the
[`predicts::threshold()`](https://rdrr.io/pkg/predicts/man/threshold.html)
function in the **predicts** package, which calculates thresholds to
create binary predictions from continuous values. However, unlike that
function, it allows the user to specify weights for presences and
absence/background predictions. The output will thus be the threshold
that best matches the specified criterion taking into account the
relative weights of the input values.

## Usage

``` r
evalThreshold(
  pres,
  contrast,
  presWeight = rep(1, length(pres)),
  contrastWeight = rep(1, length(contrast)),
  at = c("msss", "mdss", "minPres", "prevalence", "sensitivity"),
  sensitivity = 0.9,
  thresholds = seq(0, 1, by = 0.001),
  na.rm = FALSE,
  ...
)
```

## Arguments

- pres:

  Numeric vector. Predicted values at test presences.

- contrast:

  Numeric vector. Predicted values at background/absence sites.

- presWeight:

  Numeric vector same length as pres. Relative weights of presence
  sites. The default is to assign each presence a weight of 1.

- contrastWeight:

  Numeric vector same length as contrast. Relative weights of background
  sites. The default is to assign each presence a weight of 1.

- at:

  Character or character vector, name(s) of threshold(s) to calculate.
  The default is to calculate them all.

  - 'msss': Threshold that the maximizes the sum of sensitivity and
    specificity.

  - 'mdss': Threshold that minimizes the difference between sensitivity
    and specificity.

  - 'minPres': Minimum prediction across presences. This threshold is
    not weighted.

  - 'prevalence': Prevalence of presences (sum(presence weights) /
    sum(presence weights + background weights))'

  - 'sensitivity': Threshold that most closely returns the sensitivity
    specified by sensitivity.

- sensitivity:

  Value of specificity to match (used only if at contains
  'sensitivity').

- thresholds:

  Numeric vector. Thresholds at which to calculate the sum of
  sensitivity and specificity. The default evaluates all values from 0
  to 1 in steps of 0.01.

- na.rm:

  Logical. If TRUE then remove any presences and associated weights and
  background predictions and associated weights with NAs.

- ...:

  Other arguments (unused).

## Value

Named numeric vector. Fielding, A.H. and J.F. Bell. 1997. A review of
methods for the assessment of prediction errors in conservation
presence/absence models. *Environmental Conservation* 24:38-49.
[doi:10.1017/S0376892997000088](https://doi.org/10.1017/S0376892997000088)

## See also

[`predicts::threshold()`](https://rdrr.io/pkg/predicts/man/threshold.html),
[`predicts::pa_evaluate()`](https://rdrr.io/pkg/predicts/man/pa_evaluate.html),
[`evalAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalAUC.md),
[`evalMultiAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalMultiAUC.md),
[`evalContBoyce()`](https://adamlilith.github.io/enmSdmX/reference/evalContBoyce.md),
[`evalThresholdStats()`](https://adamlilith.github.io/enmSdmX/reference/evalThresholdStats.md),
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
evalThreshold(pres, contrast)
#>         msss         mdss      minPres   prevalence  sensitivity 
#> 8.210000e-01 6.080000e-01 3.903417e-07 1.666667e-01 4.265521e-02 

# upweight bad predictions
presWeight <- c(rep(1, 100), rep(0.1, 100))
evalThreshold(pres, contrast, presWeight=presWeight)
#>         msss         mdss      minPres   prevalence  sensitivity 
#> 9.100000e-01 4.170000e-01 3.903417e-07 9.909910e-02 1.485943e-02 

# upweight good predictions
presWeight <- c(rep(0.1, 100), rep(1, 100))
evalThreshold(pres, contrast, presWeight=presWeight)
#>         msss         mdss      minPres   prevalence  sensitivity 
#> 8.210000e-01 8.260000e-01 3.903417e-07 9.909910e-02 7.556724e-01 
```

# Continuous Boyce Index (CBI) with weighting

This function calculates the continuous Boyce index (CBI), a measure of
model accuracy for presence-only test data.

## Usage

``` r
evalContBoyce(
  pres,
  contrast,
  numBins = 101,
  binWidth = 0.1,
  presWeight = rep(1, length(pres)),
  contrastWeight = rep(1, length(contrast)),
  autoWindow = TRUE,
  method = "spearman",
  dropZeros = TRUE,
  graph = FALSE,
  table = FALSE,
  na.rm = FALSE,
  ...
)
```

## Arguments

- pres:

  Numeric vector. Predicted values at presence sites.

- contrast:

  Numeric vector. Predicted values at background sites.

- numBins:

  Positive integer. Number of (overlapping) bins into which to divide
  predictions.

- binWidth:

  Positive numeric value \< 1. Size of a bin. Each bin will be binWidth
  \* (max - min). If autoWindow is FALSE (the default) then min is 0 and
  max is 1. If autoWindow is TRUE then min and max are the maximum and
  minimum value of all predictions in the background and presence sets
  (i.e., not necessarily 0 and 1).

- presWeight:

  Numeric vector same length as pres. Relative weights of presence
  sites. The default is to assign each presence a weight of 1.

- contrastWeight:

  Numeric vector same length as contrast. Relative weights of background
  sites. The default is to assign each presence a weight of 1.

- autoWindow:

  Logical. If FALSE calculate bin boundaries starting at 0 and ending at
  1 + epsilon (where epsilon is a very small number to assure inclusion
  of cases that equal 1 exactly). If TRUE (default) then calculate bin
  boundaries starting at minimum predicted value and ending at maximum
  predicted value.

- method:

  Character. Type of correlation to calculate. The default is
  'spearman', the Spearman rank correlation coefficient used by Boyce et
  al. (2002) and Hirzel et al. (2006), which is the "traditional" CBI.
  In contrast, 'pearson' or 'kendall' can be used instead. See
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) for more details.

- dropZeros:

  Logical. If TRUE then drop all bins in which the frequency of
  presences is 0.

- graph:

  Logical. If TRUE then plot P vs E and P/E versus bin.

- table:

  Logical. If TRUE, the function will also return a table of P
  (proportion of presence weights per bin), E (expected proportion of
  presence weights per bin–from contrast sites), and the ratio of the
  two.

- na.rm:

  Logical. If TRUE then remove any presences and associated weights and
  background predictions and associated weights with NAs.

- ...:

  Other arguments (not used).

## Value

Numeric value, or if table is TRUE, then a list object with CBI plus a
data frame with P (proportion of presence weights per bin), E (expected
proportion of presence weights per bin–from contrast sites), and the
ratio of the two.

## Details

CBI is the Spearman rank correlation coefficient between the proportion
of sites in each prediction class and the expected proportion of
predictions in each prediction class based on the proportion of the
landscape that is in that class. The index ranges from -1 to 1. Values
\>0 indicate the model's output is positively correlated with the true
probability of presence. Values \<0 indicate it is negatively correlated
with the true probability of presence.

## References

Boyce, M.S., Vernier, P.R., Nielsen, S.E., and Schmiegelow, F.K.A. 2002.
Evaluating resource selection functions. *Ecological Modeling*
157:281-300.
[doi:10.1016/S0304-3800(02)00200-4](https://doi.org/10.1016/S0304-3800%2802%2900200-4)

Hirzel, A.H., Le Lay, G., Helfer, V., Randon, C., and Guisan, A. 2006.
Evaluating the ability of habitat suitability models to predict species
presences. *Ecological Modeling* 199:142-152.
[doi:10.1016/j.ecolmodel.2006.05.017](https://doi.org/10.1016/j.ecolmodel.2006.05.017)

## See also

[`stats::cor()`](https://rdrr.io/r/stats/cor.html),
[`predicts::pa_evaluate()`](https://rdrr.io/pkg/predicts/man/pa_evaluate.html),
[`evalAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalAUC.md),
[`evalMultiAUC()`](https://adamlilith.github.io/enmSdmX/reference/evalMultiAUC.md),
`evalContBoyce()`,
[`evalThreshold()`](https://adamlilith.github.io/enmSdmX/reference/evalThreshold.md),
[`evalThresholdStats()`](https://adamlilith.github.io/enmSdmX/reference/evalThresholdStats.md),
[`evalTjursR2()`](https://adamlilith.github.io/enmSdmX/reference/evalTjursR2.md),
[`evalTSS()`](https://adamlilith.github.io/enmSdmX/reference/evalTSS.md)

## Examples

``` r

set.seed(123)
pres <- sqrt(runif(100))
contrast <- runif(1000)
evalContBoyce(pres, contrast)
#> [1] 0.9236808

presWeight <- c(rep(1, 10), rep(0.5, 90))
evalContBoyce(pres, contrast, presWeight=presWeight)
#> [1] 0.9338462
```

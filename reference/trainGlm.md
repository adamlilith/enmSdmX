# Calibrate a generalized linear model (GLM)

This function constructs a generalized linear model. By default, the
model is constructed in a two-stage process. First, the "construct"
phase generates a series of simple models with univariate, quadratic, or
2-way-interaction terms. These simple models are then ranked based on
their AICc. Second, the "select" phase creates a "full" model from the
simple models such that there is at least presPerTermInitial presences
(if the response is binary) or data rows (if not) for each coefficient
to be estimated (not counting the intercept). Finally, it selects the
best model using AICc from all possible subsets of this "full" model,
while respecting marginality (i.e., all lower-order terms of
higher-order terms appear in the model).

The function outputs any or all of: a table with AICc for all evaluated
models; all models evaluated in the "selection" phase; and/or the single
model with the lowest AICc.

## Usage

``` r
trainGLM(
  data,
  resp = names(data)[1],
  preds = names(data)[2:ncol(data)],
  scale = NA,
  construct = TRUE,
  select = TRUE,
  quadratic = TRUE,
  interaction = TRUE,
  interceptOnly = TRUE,
  method = "glm.fit",
  presPerTermInitial = 10,
  presPerTermFinal = 10,
  maxTerms = 8,
  w = TRUE,
  family = stats::binomial(),
  removeInvalid = TRUE,
  failIfNoValid = TRUE,
  out = "model",
  cores = 1,
  verbose = FALSE,
  ...
)
```

## Arguments

- data:

  Data frame.

- resp:

  Response variable. This is either the name of the column in data or an
  integer indicating the column in data that has the response variable.
  The default is to use the first column in data as the response.

- preds:

  Character vector or integer vector. Names of columns or column indices
  of predictors. The default is to use the second and subsequent columns
  in data.

- scale:

  Either NA (default), or TRUE or FALSE. If TRUE, the predictors will be
  centered and scaled by dividing by subtracting their means then
  dividing by their standard deviations. The means and standard
  deviations will be returned in the model object under an element named
  "scales". For example, if you do something like model \<-
  trainGLM(data, scale=TRUE), then you can get the means and standard
  deviations using model\$scales\$mean and model\$scales\$sd. If FALSE,
  no scaling is done. If NA (default), then the function will check to
  see if non-factor predictors have means ~0 and standard deviations ~1.
  If not, then a warning will be printed, but the function will continue
  to do its operations.

- construct:

  Logical. If TRUE (default) then construct model from individual terms
  entered in order from lowest to highest AICc up to limits set by
  presPerTermInitial or maxTerms is met. If FALSE then the "full" model
  consists of all terms allowed by quadratic and interaction.

- select:

  Logical. If TRUE (default) then calculate AICc for all possible
  subsets of models and return the model with the lowest AICc of these.
  This step if performed *after* model construction (if any).

- quadratic:

  Logical. Used only if construct is TRUE. If TRUE (default) then
  include quadratic terms in model construction stage for non-factor
  predictors.

- interaction:

  Logical. Used only if construct is TRUE. If TRUE (default) then
  include 2-way interaction terms (including interactions between factor
  predictors).

- interceptOnly:

  If TRUE (default) and model selection is enabled, then include an
  intercept-only model.

- method:

  Character: Name of function used to solve the GLM. For "normal" GLMs,
  this can be 'glm.fit' (default), 'brglmFit' (from the **brglm2**
  package), or another function.

- presPerTermInitial:

  Positive integer. Minimum number of presences needed per model term
  for a term to be included in the model construction stage. Used only
  is construct is TRUE.

- presPerTermFinal:

  Positive integer. Minimum number of presence sites per term in initial
  starting model. Used only if select is TRUE.

- maxTerms:

  Maximum number of terms to be used in any model, not including the
  intercept (default is 8). Used only if construct is TRUE.

- w:

  Weights. Any of:

  - TRUE: Causes the total weight of presences to equal the total weight
    of absences (if family='binomial')

  - FALSE: Each datum is assigned a weight of 1.

  - A numeric vector of weights, one per row in data.

  - The name of the column in data that contains site weights.

- family:

  Name of family for data error structure (see
  [`stats::family()`](https://rdrr.io/r/stats/family.html)). Default is
  to use the 'binomial' family.

- removeInvalid:

  Logical. If TRUE (default), remove models that either did not converge
  or have parameter estimates near the boundaries (usually negative or
  positive infinity). If you run this function with `construct = TRUE`
  (i.e., construct a "full" model from the best "small" models), then
  any small model that either did not converge or had parameters that
  are near the boundary (usually negative or positive infinity) are
  removed from consideration as terms in "full" model.

- failIfNoValid:

  Logical. If TRUE (default), and the "full" model either does not
  converge or has parameters near the boundary, then the function will
  fail. If FALSE, then return NULL in this case.

- out:

  Character vector. One or more values:

  - 'model': Model with the lowest AICc.

  - 'models': All models evaluated, sorted from lowest to highest AICc
    (lowest is best).

  - 'tuning': Data frame with tuning parameters, one row per model,
    sorted by AICc.

- cores:

  Integer \>= 1. Number of cores to use when calculating multiple
  models. Default is 1. If you have issues when cores \> 1, please see
  the
  [`troubleshooting_parallel_operations()`](https://adamlilith.github.io/enmSdmX/reference/troubleshooting_parallel_operations.md)
  guide.

- verbose:

  Logical. If TRUE then display progress.

- ...:

  Arguments to pass to glm.

## Value

The object that is returned depends on the value of the out argument. It
can be a model object, a data frame, a list of models, or a list of all
two or more of these. If scale is TRUE, any model object will also have
an element named \$scale, which contains the means and standard
deviations for predictors that are not factors. The data frame reports
the AICc for all of the models evaluated, sorted by best to worst. The
converged column indicates whether the model converged ("TRUE" is good),
and the boundary column whether the model parameters are near the
boundary (usually, negative or positive infinity; "FALSE" is good).

## Details

This function is designed to find the most parsimonious model given the
amount of calibration data that is available to it. `trainGLM()` can
work with any data, but has been designed to work specifically as a
species distribution model where the response is either binary (default)
or abundance. Specifically, it 1) identifies the most parsimonious model
(lowest AICc) with 2) optimal flexibility (optimal degrees of freedom in
splines) and 3) allows for (but does not require) interaction terms
between predictors (if desired). If the defaults are used, the following
procedure is applied:

- Constructing a set of simple model terms, each with 1 to 4 degrees of
  freedom. Terms can be univariate or bilabiate (two-way interactions).
  Predictors can be continuous or factors. If any simple models has
  convergence issues or boundary issues (coefficients that approach
  negative or positive infinity), it is removed.

- Constructing a series of models, each with one of the terms, then
  using the models to rank terms by AICc.

- From the top set of terms, creating a "full" model. The full model
  will ensure the maximum number of terms is \<= `maxTerms`, and that
  for each term, there are at least `presPerTermFinal` data points.

- All possible submodels, plus the full model, are evaluated and ranked
  by AICc. If a model has convergence or boundary issues, it is removed
  from the set. The most parsimonious model (lowest AICc) is returned.

## See also

[`stats::glm()`](https://rdrr.io/r/stats/glm.html)

## Examples

``` r
# \donttest{

# NB: The examples below show a very basic modeling workflow. They have been 
# designed to work fast, not produce accurate, defensible models. They can
# take a few minutes to run.

library(mgcv)
library(sf)
library(terra)
set.seed(123)

### setup data
##############

# environmental rasters
rastFile <- system.file('extdata/madClim.tif', package='enmSdmX')
madClim <- rast(rastFile)

# coordinate reference system
wgs84 <- getCRS('WGS84')

# lemur occurrence data
data(lemurs)
occs <- lemurs[lemurs$species == 'Eulemur fulvus', ]
occs <- vect(occs, geom=c('longitude', 'latitude'), crs=wgs84)

occs <- elimCellDuplicates(occs, madClim)

occEnv <- extract(madClim, occs, ID = FALSE)
occEnv <- occEnv[complete.cases(occEnv), ]
  
# create 10000 background sites (or as many as raster can support)
bgEnv <- terra::spatSample(madClim, 20000)
bgEnv <- bgEnv[complete.cases(bgEnv), ]
bgEnv <- bgEnv[1:min(10000, nrow(bgEnv)), ]

# collate occurrences and background sites
presBg <- data.frame(
  presBg = c(
    rep(1, nrow(occEnv)),
    rep(0, nrow(bgEnv))
  )
)

env <- rbind(occEnv, bgEnv)
env <- cbind(presBg, env)

predictors <- c('bio1', 'bio12')

### calibrate models
####################

# Note that all of the trainXYZ functions can made to go faster using the
# "cores" argument (set to just 1, by default). The examples below will not
# go too much faster using more cores because they are simplified, but
# you can try!
cores <- 1

# MaxEnt
mx <- trainMaxEnt(
  data = env,
  resp = 'presBg',
  preds = predictors,
  regMult = 1, # too few values for reliable model, but fast
  verbose = TRUE,
  cores = cores
)
#>  
#>   regMult classes numClasses numCoeff logLik AICc deltaAICc relLike aicWeight
#> 1       1      lq          2        3   -310  627      0.00   1.000     0.271
#> 2       1     lpq          3        3   -310  627      0.00   1.000     0.271
#> 3       1       l          1        2   -312  628      0.34   0.843     0.229
#> 4       1      lp          2        2   -312  628      0.34   0.843     0.229
#> 5       1     lqh          3       35   -277  Inf       Inf   0.000     0.000
#> 6       1    lpqh          4       35   -277  Inf       Inf   0.000     0.000
#>  

# MaxNet
mn <- trainMaxNet(
  data = env,
  resp = 'presBg',
  preds = predictors,
  regMult = 1, # too few values for reliable model, but fast
  verbose = TRUE,
  cores = cores
)
#>  
#>   regMult classes numClasses numCoeff logLik AICc deltaAICc  relLike aicWeight
#> 1       1     lqh          3        9   -278  580      0.00 1.00e+00  5.19e-01
#> 2       1     lph          3        9   -279  582      2.03 3.62e-01  1.88e-01
#> 3       1    lpqh          4        9   -279  582      2.03 3.62e-01  1.88e-01
#> 4       1      lh          2       10   -277  584      3.19 2.03e-01  1.05e-01
#> 5       1      lq          2        3   -310  628     47.43 5.03e-11  2.61e-11
#> 6       1       l          1        2   -312  628     47.52 4.80e-11  2.49e-11
#> 7       1      lp          2        2   -312  628     48.02 3.73e-11  1.94e-11
#> 8       1     lpq          3        2   -312  628     48.02 3.73e-11  1.94e-11
#>  

# generalized linear model (GLM)
gl <- trainGLM(
  data = env,
  resp = 'presBg',
  preds = predictors,
  scale = TRUE, # automatic scaling of predictors
  verbose = TRUE,
  cores = cores
)
#> 
#>  Term-by-term evaluation:
#>                         formula converged boundary     AICc
#> 1                     1 + bio12      TRUE    FALSE 43.31170
#> 2        1 + bio12 + I(bio12^2)      TRUE    FALSE 43.97135
#> 3 1 + bio1 + bio12 + bio1:bio12      TRUE    FALSE 45.28183
#> 4                      1 + bio1      TRUE    FALSE 51.96250
#> 5          1 + bio1 + I(bio1^2)      TRUE    FALSE 53.44858
#> 
#>  Model-by-model evaluation:
#>                                        model converged boundary     AICc
#> 1                                  1 + bio12      TRUE    FALSE 43.31170
#> 2                     1 + I(bio12^2) + bio12      TRUE    FALSE 43.97135
#> 3 1 + I(bio12^2) + bio1 + bio12 + bio12:bio1      TRUE    FALSE 44.36380
#> 4              1 + bio1 + bio12 + bio12:bio1      TRUE    FALSE 45.28183
#> 5                           1 + bio1 + bio12      TRUE    FALSE 45.83882
#> 6              1 + I(bio12^2) + bio1 + bio12      TRUE    FALSE 46.27653
#> 7                                          1      TRUE    FALSE 51.90700
#> 8                                   1 + bio1      TRUE    FALSE 51.96250

# generalized additive model (GAM)
ga <- trainGAM(
  data = env,
  resp = 'presBg',
  preds = predictors,
  verbose = TRUE,
  cores = cores
)
#> 
#>     ### Term-by-term evaluation ###
#>     ############################### 
#> 
#>                    formula     AICc
#> 1        s(bio12, bs='cs') 44.30334
#> 2 te(bio1, bio12, bs='cs') 45.64427
#> 3         s(bio1, bs='cs') 51.71220
#> 
#>     ### Model selection ###
#>     ####################### 
#> 
#>                                                                 model     AICc
#> 1                                               1 + s(bio12, bs='cs') 44.30334
#> 2                            1 + s(bio1, bs='cs') + s(bio12, bs='cs') 44.50831
#> 3 1 + s(bio1, bs='cs') + s(bio12, bs='cs') + te(bio1, bio12, bs='cs') 44.54315
#> 4                     1 + s(bio1, bs='cs') + te(bio1, bio12, bs='cs') 44.98775
#> 5                    1 + s(bio12, bs='cs') + te(bio1, bio12, bs='cs') 45.35973
#> 6                                        1 + te(bio1, bio12, bs='cs') 45.64427
#> 7                                                1 + s(bio1, bs='cs') 51.71220
#> 8                                                                   1 51.90700

# natural splines
ns <- trainNS(
  data = env,
  resp = 'presBg',
  preds = predictors,
  scale = TRUE, # automatic scaling of predictors
  df = 1:2, # too few values for reliable model(?)
  verbose = TRUE,
  cores = cores
)
#>  Evaluating simple models with each candidate term...
#> 
#>  Term-by-term evaluation:
#>                              term converged boundary     AICc
#> 1        splines::ns(bio12, df=1)      TRUE    FALSE 43.31170
#> 2        splines::ns(bio12, df=2)      TRUE    FALSE 44.13713
#> 3 splines::ns(bio1 * bio12, df=2)      TRUE    FALSE 46.77657
#> 4 splines::ns(bio1 * bio12, df=1)      TRUE    FALSE 47.92041
#> 5         splines::ns(bio1, df=1)      TRUE    FALSE 51.96250
#> 6         splines::ns(bio1, df=2)      TRUE    FALSE 53.03373
#> 
#>  Evaluating all possible models constructed from full model...

# boosted regression trees
envSub <- env[1:1049, ] # subsetting data to run faster
brt <- trainBRT(
  data = envSub,
  resp = 'presBg',
  preds = predictors,
  learningRate = 0.001, # too few values for reliable model(?)
  treeComplexity = c(2, 3), # too few values for reliable model, but fast
  minTrees = 1200, # minimum trees for reliable model(?), but fast
  maxTrees = 1200, # too small for reliable model(?), but fast
  tryBy = 'treeComplexity',
  anyway = TRUE, # return models that did not converge
  verbose = TRUE,
  cores = cores
)
#> Warning: glm.fit: algorithm did not converge
#> Warning: glm.fit: fitted probabilities numerically 0 or 1 occurred
#>  
#>   learningRate treeComplexity bagFraction maxTrees stepSize nTrees converged
#> 1        0.001              3         0.6     1200       50   1200      TRUE
#> 2        0.001              2         0.6     1200       50   1200      TRUE
#>   deviance
#> 1   0.2068
#> 2   0.2177
#>  

# random forests
rf <- trainRF(
  data = env,
  resp = 'presBg',
  preds = predictors,
  numTrees = c(100, 500), # using at least 500 recommended, but fast!
  verbose = TRUE,
  cores = cores
)
#> 
#>  Model selection:
#>   numTrees mtry oobError
#> 1      500    1   0.0045
#> 2      100    1   0.0046
#> 3      500    2   0.0054
#> 4      100    2   0.0057

### make maps of models
#######################

# NB We do not have to scale rasters before predicting GLMs and NSs because we
# used the `scale = TRUE` argument in trainGLM() and trainNS().

mxMap <- predictEnmSdm(mx, madClim)
mnMap <- predictEnmSdm(mn, madClim) 
glMap <- predictEnmSdm(gl, madClim)
gaMap <- predictEnmSdm(ga, madClim)
nsMap <- predictEnmSdm(ns, madClim)
brtMap <- predictEnmSdm(brt, madClim)
rfMap <- predictEnmSdm(rf, madClim)

maps <- c(
  mxMap,
  mnMap,
  glMap,
  gaMap,
  nsMap,
  brtMap,
  rfMap
)

names(maps) <- c('MaxEnt', 'MaxNet', 'GLM', 'GAM', 'NSs', 'BRTs', 'RFs')
fun <- function() plot(occs, col='black', pch=3, add=TRUE)
plot(maps, fun = fun, nc = 4)


### compare response curves ###
###############################

modelNames <- c('MaxEnt', 'MaxNet', 'GLM', 'GAM', 'NS', 'BRT', 'RF')

responses <- responseCurves(
  models = list(mx, mn, gl, ga, ns, brt, rf),
  env = bgEnv,
  ref = occEnv,
  vars = predictors,
  modelNames = modelNames
)

print(responses)


# }
```

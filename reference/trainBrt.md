# Calibrate a boosted regression tree (generalized boosting machine) model

This function calibrates a boosted regression tree (or gradient boosting
machine) model, and is a wrapper for
[`gbm::gbm()`](https://gbm-developers.github.io/gbm/reference/gbm.html).
The function uses a grid search to assess the best combination of
learning rate, tree depth, and bag fraction based on cross-validated
deviance. If a particular combination of parameters leads to an
unconverged model, the script attempts again using slightly different
parameters. Its output is any or all of: a table with deviance of
evaluated models; all evaluated models; and/or the single model with the
lowest deviance.

## Usage

``` r
trainBRT(
  data,
  resp = names(data)[1],
  preds = names(data)[2:ncol(data)],
  learningRate = c(1e-04, 0.001, 0.01),
  treeComplexity = c(5, 3, 1),
  bagFraction = 0.6,
  minTrees = 1000,
  maxTrees = 8000,
  tries = 5,
  tryBy = c("learningRate", "treeComplexity", "maxTrees", "stepSize"),
  w = TRUE,
  anyway = FALSE,
  family = "bernoulli",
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

- learningRate:

  Numeric. Learning rate at which model learns from successive trees
  (Elith et al. 2008 recommend 0.0001 to 0.1).

- treeComplexity:

  Positive integer. Tree complexity: depth of branches in a single tree
  (1 to 16).

- bagFraction:

  Numeric in the range `[0, 1]`. Bag fraction: proportion of data used
  for training in cross-validation (Elith et al. 2008 recommend 0.5 to
  0.7).

- minTrees:

  Positive integer. Minimum number of trees to be scored as a "usable"
  model (Elith et al. 2008 recommend at least 1000). Default is 1000.

- maxTrees:

  Positive integer. Maximum number of trees in model set.

- tries:

  Integer \> 0. Number of times to try to train a model with a
  particular set of tuning parameters. The function will stop training
  the first time a model converges (usually on the first attempt).
  Non-convergence seems to be related to the number of trees tried in
  each step. So if non-convergence occurs then the function
  automatically increases the number of trees in the step size until
  tries is reached.

- tryBy:

  Character vector. A list that contains one or more of 'learningRate',
  'treeComplexity', numTrees, and/or 'stepSize'. If a given combination
  of learningRate, treeComplexity, numTrees, stepSize, and bagFraction
  do not allow model convergence then then the function tries again but
  with alterations to any of the arguments named in tryBy:

  - learningRate: Decrease the learning rate by a factor of 10.

  - treeComplexity: Randomly increase/decrease tree complexity by 1
    (minimum of 1).

  - maxTrees: Increase number of trees by 20%.

  - stepSize: Increase step size (argument n.trees in gbm.step()) by
    50%. If tryBy is NULL then the function attempts to train the model
    with the same parameters up to tries times.

- w:

  Weights. Any of:

  - TRUE: Causes the total weight of presences to equal the total weight
    of absences (if family='binomial')

  - FALSE: Each datum is assigned a weight of 1.

  - A numeric vector of weights, one per row in data.

  - The name of the column in data that contains site weights.

- anyway:

  Logical. If FALSE (default), it is possible for no models to be
  returned if none converge and/or none had a number of trees is \>=
  minTrees). If TRUE then all models are returned but with a warning.

- family:

  Character. Name of error family.

- out:

  Character vector. One or more values:

  - 'model': Model with the lowest deviance.

  - 'models': All models evaluated, sorted from lowest to highest
    deviance.

  - 'tuning': Data frame with tuning parameters, one row per model,
    sorted by deviance.

- cores:

  Integer \>= 1. Number of cores to use when calculating multiple
  models. Default is 1. If you have issues when cores \> 1, please see
  the
  [`troubleshooting_parallel_operations()`](https://adamlilith.github.io/enmSdmX/reference/troubleshooting_parallel_operations.md)
  guide.

- verbose:

  Logical. If TRUE display progress.

- ...:

  Additional arguments (not used).

## Value

The object that is returned depends on the value of the out argument. It
can be a model object, a data frame, a list of models, or a list of two
or more of these.

## References

Elith, J., J.R. Leathwick, & T. Hastie. 2008. A working guide to boosted
regression trees. *Journal of Animal Ecology* 77:802-813.
[doi:10.1111/j.1365-2656.2008.01390.x](https://doi.org/10.1111/j.1365-2656.2008.01390.x)

## See also

[`gbm::gbm()`](https://gbm-developers.github.io/gbm/reference/gbm.html)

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

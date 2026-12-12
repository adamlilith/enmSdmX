# Plot response curves for one or more models

This function creates plots of response curves for one or more models.
Response curves show how model predictions change as a particular
predictor is changed, while holding all other predictors constant. The
function can plot response curves for a single model or for multiple
models, and can plot response curves for multiple predictors across
multiple models.

## Usage

``` r
responseCurves(
  models,
  env,
  ref = NULL,
  vars = NULL,
  modelNames = NULL,
  constantFx = mean,
  combine = TRUE,
  ncol = NULL,
  n = 200
)
```

## Arguments

- models:

  Either a model object (like glm, gam, etc. – any model produced by a
  trainXYZ() function), or a list of such model objects. If a single
  model object is passed, the function will create response curves for
  that model. If a list of model objects is passed, the function will
  create response curves for each model in the list. The models must be
  able to be passed to
  [`predictEnmSdm()`](https://adamlilith.github.io/enmSdmX/reference/predictEnmSdm.md).

- env:

  A data.frame containing environmental data. Typically, this data
  represents the range of environmental conditions over which
  predictions will be made. The data must contain one column for each
  predictor variable in the model(s) for which response curves will be
  plotted. Values do not need to be in a particular order.

- ref:

  Either NULL (default), a data.frame, or a named vector of number ic
  values. These are used for setting the value of non-focal variables.

  - NULL: The function will use the mean value of each predictor in env
    as the "constant" value for each predictor.

  - data.frame: Mean values across each predictor are used as their
    "constant" values.

  - named vector: The names of the vector should correspond to the names
    of the predictors in env. The values of the vector should be the
    "constant" values for each predictor.

- vars:

  Either NULL (default) or a character vector of predictor names. If
  NULL, response curves will be plotted for all predictors in env. If a
  character vector, response curves will be plotted for the predictors
  specified in vars.

- modelNames:

  Either NULL or a character vector of model names. If NULL (default),
  the names of the models will be set to 'Model 1', 'Model 2', etc. If a
  character vector, the names of the models will be set to the values in
  modelNames. The length of modelNames must be equal to the number of
  models passed to models.

- constantFx:

  Function used to calculate the constant value for each predictor. The
  default is mean. The function must take a numeric vector as input and
  return a single numeric value. The function is applied to each column
  of ref to "calculate" the constant value for each predictor.

- combine:

  Logical. If TRUE (default), graphs will be combined using
  [`cowplot::plot_grid()`](https://wilkelab.org/cowplot/reference/plot_grid.html).
  If FALSE, the output will be a list object, with one plot per element.

- ncol:

  Number of columns to use when combining plots. If combine = FALSE,
  this argument is ignored. Default is NULL, in which case the function
  will use the square root of the number of plots as the number of
  columns.

- n:

  Number of points to use for each variable in the response curve.
  Default is 200.

## Value

Either a **ggplot** grob object or a list of **ggplot** grob objects.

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

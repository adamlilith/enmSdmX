# Predict a MaxEnt model object (with optional feature-level permutation)

Takes a MaxEnt lambda object or a MaxEnt object and returns raw or
logistic predictions. Its output is the same as the
[`terra::predict()`](https://rspatial.github.io/terra/reference/predict.html)
function from the **terra** package, and in fact, is slower than the
function from **terra**. However, this function does allow custom
manipulations that those functions do not allow (e.g., permuting product
features while leaving other features with the same variables intact).
This function does *not* clamp predictions–beyond the range of the
training data, it extends the prediction in the direction it was going
(up/down/no change). The function is based on Peter D. Wilson's document
"Guidelines for computing MaxEnt model output values from a lambdas
file". The function has a special feature in that it allows you to
permute single variables or combinations of variables in specific
features before making predictions. This is potentially useful, for
example, if you wanted to determine the relative importance of a
quadratic feature for a particular variable in a Maxent model relative
to the other features in the model. You can also permute values of a
variable regardless of which features they appear in. For product
features, you can implement the permutation before or after the values
are multiplied together (before often makes for bigger differences in
predictions).

## Usage

``` r
predictMaxEnt(
  x,
  data,
  type = "cloglog",
  perm = NULL,
  permLinear = NULL,
  permQuad = NULL,
  permHinge = NULL,
  permThresh = NULL,
  permProd = NULL,
  permProdRule = NULL,
  ...
)
```

## Arguments

- x:

  Either a MaxEnt lambda object or a MaxEnt model object

- data:

  Data frame. Data to which to make predictions

- type:

  Character. One of:

  - 'raw': Maxent "raw" values

  - 'logistic': Maxent logistic values

  - 'cloglog' (default): Complementary log-log output

- perm:

  Character vector. Name(s) of variable to permute before calculating
  predictions. This permutes the variables for *all* features in which
  they occur. If a variable is named here, it overrides permutation
  settings for each feature featType. Note that for product features the
  variable is permuted before the product is taken. This permutation is
  performed before any subsequent permutations (i.e., so if both
  variables in a product feature are included in perms, then this is
  equivalent to using the 'before' rule for permProdRule). Ignored if
  NULL.

- permLinear:

  Character vector. Names(s) of variables to permute in linear features
  before calculating predictions. Ignored if NULL.

- permQuad:

  Names(s) of variables to permute in quadratic features before
  calculating predictions. Ignored if NULL.

- permHinge:

  Character vector. Names(s) of variables to permute in forward/reverse
  hinge features before calculating predictions. Ignored if NULL.

- permThresh:

  Character vector. Names(s) of variables to permute in threshold
  features before calculating predictions. Ignored if NULL.

- permProd:

  Character list. A list object of n elements, each of which has two
  character elements naming the variables to permute if they occur in a
  product feature. Depending on the value of permProdRule, the function
  will either permute the individual variables then calculate their
  product or calculate their product, then permute the product across
  observations. Any other features containing the variables will produce
  values as normal. Example: permProd=list(c('precipWinter',
  'tempWinter'), c('tempSummer', 'precipFall')). The order of the
  variables in each element of permProd doesn't matter, so
  permProd=list(c('temp', 'precip')) is the same as
  permProd=list(c('precip', 'temp')). Ignored if NULL.

- permProdRule:

  Character. Rule for how permutation of product features is applied:
  'before' ==\> Permute individual variable values then calculate
  product; 'after' ==\> calculate product then permute across these
  values. Ignored if permProd is NULL.

- ...:

  Extra arguments (not used).

## Value

Numeric.

## See also

[`predicts::MaxEnt()`](https://rdrr.io/pkg/predicts/man/maxent.html)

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

library(sf)
library(terra)

# lemur occurrence data
data(mad0)
data(lemurs)
crs <- getCRS('WGS84')
ll <- c('longitude', 'latitude')

# use occurrences of all species... easier to see on map
occs <- st_as_sf(lemurs, coords = ll, crs = getCRS('WGS84'))

# create 100 background points
mad0 <- vect(mad0)
bg <- spatSample(mad0, 1000)

### assign 3 folds to occurrences and to background sites
k <- 3
minIn <- 20 # maximally spread between folds

presFolds <- geoFold(occs, k = k, minIn = minIn)
bgFolds <- geoFoldContrast(bg, pres = occs, presFolds = presFolds)

presFoldsBal <- geoFoldBalanced(occs, k = k)
bgFoldsBal <- geoFoldContrast(bg, pres = occs, presFolds = presFoldsBal)

# number of sites per fold
table(presFolds)
table(bgFolds)

table(presFoldsBal)
table(bgFoldsBal)

# map
oldpar <- par()
par(mfrow = c(1, 2))

plot(mad0, border = 'gray', main = paste(k, 'geo-folds'))
plot(bg, pch = 16, cex = 0.2, col = bgFolds + 1, add = TRUE)
plot(st_geometry(occs), pch = 20 + presFolds, bg = presFolds + 1, add = TRUE)

legend(
	'bottomright',
	legend = c(
		'presence fold 1',
		'presence fold 2',
		'presence fold 3',
		'background fold 1',
		'background fold 2',
		'background fold 3'
	),
	pch = c(21, 22, 23, 16, 16, 16),
	col = c(rep('black', 3), 2, 3),
	pt.cex = c(1, 1, 1, 0.2, 0.2, 0.2),
	pt.bg = c(2, 3, 4, NA, NA)
)

plot(mad0, border = 'gray', main = paste(k, 'balanced geo-folds'))
plot(bg, pch = 16, cex = 0.2, col = bgFoldsBal + 1, add = TRUE)
plot(st_geometry(occs), pch = 20 + presFoldsBal, bg = presFoldsBal + 1,
  add = TRUE)

legend(
	'bottomright',
	legend = c(
		'presence fold 1',
		'presence fold 2',
		'presence fold 3',
		'background fold 1',
		'background fold 2',
		'background fold 3'
	),
	pch = c(21, 22, 23, 16, 16, 16),
	col = c(rep('black', 3), 2, 3),
	pt.cex = c(1, 1, 1, 0.2, 0.2, 0.2),
	pt.bg = c(2, 3, 4, NA, NA)
)

par(oldpar)

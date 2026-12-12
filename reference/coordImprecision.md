# Calculate the precision of a geographic coordinate

This function calculates the imprecision of geographic coordinates due
to rounded coordinate values. See *Details* for an explanation of how
this is calculated.

## Usage

``` r
coordImprecision(x, dms = FALSE, epsilon = 2)
```

## Arguments

- x:

  Spatial points represented as a SpatVector or sf object.
  Alternatively, this can also be a data frame or matrix, in which the
  first two columns must represent longitude and latitude (in that
  order). If x is a matrix or data frame, the coordinates are assumed to
  be unprojected (WGS84).

- dms:

  Logical, if FALSE (default), it is assumed that the original format in
  which coordinate were reported is in decimal notation. If TRUE, then
  it will be calculated assuming the coordinate were originally in
  degrees-minutes-seconds format. If you do not know the original
  format, the less presumptive approach is to calculate coordinate
  imprecision twice with or without dm = TRUE, and use the larger of the
  two values.

- epsilon:

  Zero or positive integer, number of digits to which to round seconds
  value if dms is TRUE. Ignored if dms is FALSE. This is used to
  accommodate inexact integer values when converting from DMS to
  decimal. For example, -108.932222 converted to DMS format is 108deg
  55min 7.9992sec, but if epsilon = 2 then it would be converted to
  108deg 55min 08sec.

## Value

Numeric values (by default in units of meters).

## Details

For coordinates originally reported in decimal notation, coordinate
imprecision is *half* the distance between the two opposing corners on a
bounding box whose size is based on the number of significant digits in
the coordinates. This box is defined by 1) finding the maximum number of
significant digits after the decimal in the longitude/latitude pair; 2)
adding/subtracting 5 to the decimal place that falls just after this;
and 3) calculating the distance between these points then dividing by 2.
For example, if longitude is 82.37 and latitude 45.8 then the number of
significant digits after the decimal place is 2 and 1, respectively so 2
is used on the assumption that latitude is measured to the nearest 100th
of a degree. The precision is then the distance between the point pairs
(82.37 - 0.005 = 82.365, 45.8 - 0.005 = 45.795) and (82.37 + 0.005 =
82.375, 45.8 + 0.005 = 45.805).

For coordinates originally reported in degree-minus-second (DMS) format,
the bounding box is defined by adding/subtracting 0.5 units (degrees,
minutes, or seconds, depending on the smallest non-zero unit reported)
from the coordinate. For example, if longitude is 90deg 00min 00sec and
latitude is 37deg 37min 37sec, then the bounding box will be defined by
adding/subtracting 0.5 arcsec to the coordinates.

## Examples

``` r

# coarse-precision cases
long <-  c(45, 45.1, 45.1)
lat <-  c(45, 45.1, 45)
ll <- cbind(long, lat)
precision_m <- coordImprecision(ll)
cbind(ll, precision_m)
#>      long  lat precision_m
#> [1,] 45.0 45.0   68091.519
#> [2,] 45.1 45.1    6805.318
#> [3,] 45.1 45.0    6809.280

# fine-precision cases
long <-  rep(45, 8)
lat <-  c(45, 45.1, 45.11, 45.111, 45.1111, 45.11111, 45.111111, 45.1111111)
ll <- cbind(long, lat)
precision_m <- coordImprecision(ll)
cbind(ll, precision_m)
#>      long      lat  precision_m
#> [1,]   45 45.00000 6.809152e+04
#> [2,]   45 45.10000 6.805318e+03
#> [3,]   45 45.11000 6.804922e+02
#> [4,]   45 45.11100 6.804883e+01
#> [5,]   45 45.11110 6.804879e+00
#> [6,]   45 45.11111 6.804878e-01
#> [7,]   45 45.11111 6.804878e-02
#> [8,]   45 45.11111 6.804878e-03

# precision varies with latitude
long <- rep(45, 181)
lat <- seq(-90, 90)
ll <- cbind(long, lat)
precision_m <- coordImprecision(ll)
cbind(ll, precision_m)
#>        long lat precision_m
#>   [1,]   45 -90    55597.55
#>   [2,]   45 -89    55603.90
#>   [3,]   45 -88    55629.28
#>   [4,]   45 -87    55671.53
#>   [5,]   45 -86    55730.55
#>   [6,]   45 -85    55806.21
#>   [7,]   45 -84    55898.36
#>   [8,]   45 -83    56006.81
#>   [9,]   45 -82    56131.32
#>  [10,]   45 -81    56271.65
#>  [11,]   45 -80    56427.50
#>  [12,]   45 -79    56598.55
#>  [13,]   45 -78    56784.46
#>  [14,]   45 -77    56984.86
#>  [15,]   45 -76    57199.36
#>  [16,]   45 -75    57427.53
#>  [17,]   45 -74    57668.94
#>  [18,]   45 -73    57923.13
#>  [19,]   45 -72    58189.63
#>  [20,]   45 -71    58467.94
#>  [21,]   45 -70    58757.56
#>  [22,]   45 -69    59057.98
#>  [23,]   45 -68    59368.66
#>  [24,]   45 -67    59689.07
#>  [25,]   45 -66    60018.67
#>  [26,]   45 -65    60356.91
#>  [27,]   45 -64    60703.23
#>  [28,]   45 -63    61057.09
#>  [29,]   45 -62    61417.91
#>  [30,]   45 -61    61785.16
#>  [31,]   45 -60    62158.25
#>  [32,]   45 -59    62536.66
#>  [33,]   45 -58    62919.81
#>  [34,]   45 -57    63307.16
#>  [35,]   45 -56    63698.17
#>  [36,]   45 -55    64092.30
#>  [37,]   45 -54    64489.02
#>  [38,]   45 -53    64887.79
#>  [39,]   45 -52    65288.10
#>  [40,]   45 -51    65689.44
#>  [41,]   45 -50    66091.31
#>  [42,]   45 -49    66493.20
#>  [43,]   45 -48    66894.65
#>  [44,]   45 -47    67295.15
#>  [45,]   45 -46    67694.26
#>  [46,]   45 -45    68091.52
#>  [47,]   45 -44    68486.47
#>  [48,]   45 -43    68878.68
#>  [49,]   45 -42    69267.72
#>  [50,]   45 -41    69653.17
#>  [51,]   45 -40    70034.63
#>  [52,]   45 -39    70411.71
#>  [53,]   45 -38    70784.01
#>  [54,]   45 -37    71151.16
#>  [55,]   45 -36    71512.80
#>  [56,]   45 -35    71868.57
#>  [57,]   45 -34    72218.13
#>  [58,]   45 -33    72561.14
#>  [59,]   45 -32    72897.29
#>  [60,]   45 -31    73226.26
#>  [61,]   45 -30    73547.75
#>  [62,]   45 -29    73861.46
#>  [63,]   45 -28    74167.12
#>  [64,]   45 -27    74464.46
#>  [65,]   45 -26    74753.21
#>  [66,]   45 -25    75033.13
#>  [67,]   45 -24    75303.96
#>  [68,]   45 -23    75565.49
#>  [69,]   45 -22    75817.50
#>  [70,]   45 -21    76059.76
#>  [71,]   45 -20    76292.08
#>  [72,]   45 -19    76514.27
#>  [73,]   45 -18    76726.15
#>  [74,]   45 -17    76927.55
#>  [75,]   45 -16    77118.29
#>  [76,]   45 -15    77298.24
#>  [77,]   45 -14    77467.24
#>  [78,]   45 -13    77625.17
#>  [79,]   45 -12    77771.89
#>  [80,]   45 -11    77907.30
#>  [81,]   45 -10    78031.29
#>  [82,]   45  -9    78143.76
#>  [83,]   45  -8    78244.62
#>  [84,]   45  -7    78333.80
#>  [85,]   45  -6    78411.23
#>  [86,]   45  -5    78476.84
#>  [87,]   45  -4    78530.60
#>  [88,]   45  -3    78572.45
#>  [89,]   45  -2    78602.36
#>  [90,]   45  -1    78620.32
#>  [91,]   45   0    78626.31
#>  [92,]   45   1    78620.32
#>  [93,]   45   2    78602.36
#>  [94,]   45   3    78572.45
#>  [95,]   45   4    78530.60
#>  [96,]   45   5    78476.84
#>  [97,]   45   6    78411.23
#>  [98,]   45   7    78333.80
#>  [99,]   45   8    78244.62
#> [100,]   45   9    78143.76
#> [101,]   45  10    78031.29
#> [102,]   45  11    77907.30
#> [103,]   45  12    77771.89
#> [104,]   45  13    77625.17
#> [105,]   45  14    77467.24
#> [106,]   45  15    77298.24
#> [107,]   45  16    77118.29
#> [108,]   45  17    76927.55
#> [109,]   45  18    76726.15
#> [110,]   45  19    76514.27
#> [111,]   45  20    76292.08
#> [112,]   45  21    76059.76
#> [113,]   45  22    75817.50
#> [114,]   45  23    75565.49
#> [115,]   45  24    75303.96
#> [116,]   45  25    75033.13
#> [117,]   45  26    74753.21
#> [118,]   45  27    74464.46
#> [119,]   45  28    74167.12
#> [120,]   45  29    73861.46
#> [121,]   45  30    73547.75
#> [122,]   45  31    73226.26
#> [123,]   45  32    72897.29
#> [124,]   45  33    72561.14
#> [125,]   45  34    72218.13
#> [126,]   45  35    71868.57
#> [127,]   45  36    71512.80
#> [128,]   45  37    71151.16
#> [129,]   45  38    70784.01
#> [130,]   45  39    70411.71
#> [131,]   45  40    70034.63
#> [132,]   45  41    69653.17
#> [133,]   45  42    69267.72
#> [134,]   45  43    68878.68
#> [135,]   45  44    68486.47
#> [136,]   45  45    68091.52
#> [137,]   45  46    67694.26
#> [138,]   45  47    67295.15
#> [139,]   45  48    66894.65
#> [140,]   45  49    66493.20
#> [141,]   45  50    66091.31
#> [142,]   45  51    65689.44
#> [143,]   45  52    65288.10
#> [144,]   45  53    64887.79
#> [145,]   45  54    64489.02
#> [146,]   45  55    64092.30
#> [147,]   45  56    63698.17
#> [148,]   45  57    63307.16
#> [149,]   45  58    62919.81
#> [150,]   45  59    62536.66
#> [151,]   45  60    62158.25
#> [152,]   45  61    61785.16
#> [153,]   45  62    61417.91
#> [154,]   45  63    61057.09
#> [155,]   45  64    60703.23
#> [156,]   45  65    60356.91
#> [157,]   45  66    60018.67
#> [158,]   45  67    59689.07
#> [159,]   45  68    59368.66
#> [160,]   45  69    59057.98
#> [161,]   45  70    58757.56
#> [162,]   45  71    58467.94
#> [163,]   45  72    58189.63
#> [164,]   45  73    57923.13
#> [165,]   45  74    57668.94
#> [166,]   45  75    57427.53
#> [167,]   45  76    57199.36
#> [168,]   45  77    56984.86
#> [169,]   45  78    56784.46
#> [170,]   45  79    56598.55
#> [171,]   45  80    56427.50
#> [172,]   45  81    56271.65
#> [173,]   45  82    56131.32
#> [174,]   45  83    56006.81
#> [175,]   45  84    55898.36
#> [176,]   45  85    55806.21
#> [177,]   45  86    55730.55
#> [178,]   45  87    55671.53
#> [179,]   45  88    55629.28
#> [180,]   45  89    55603.90
#> [181,]   45  90    55597.55
plot(lat, precision_m / 1000, xlab='Latitude', ylab='Precision (km)')


# dateline/polar cases
long <-  c(0, 180, 45, 45)
lat <-  c(45, 45, 90, -90)
ll <- cbind(long, lat)
precision_m <- coordImprecision(ll)
cbind(ll, precision_m)
#>      long lat precision_m
#> [1,]    0  45    68091.52
#> [2,]  180  45    68091.52
#> [3,]   45  90    55597.55
#> [4,]   45 -90    55597.55

# original coordinates in degrees-minutes-seconds format
longDD <- c(90, 90, 90, 90, 90, 90)
longMM <- c(0, 0, 0, 11, 11, 0)
longSS <- c(0, 0, 0, 0, 52, 52)
latDD <- c(38, 38, 38, 38, 38, 38)
latMM <- c(0, 37, 37, 37, 37, 0)
latSS <- c(0, 0, 38, 38, 38, 0)
longHemis <- rep('W', 6)
latHemis <- rep('N', 6)
longDec <- dmsToDecimal(longDD, longMM, longSS, longHemis)
latDec <- dmsToDecimal(latDD, latMM, latSS, latHemis)
decimal <- cbind(longDec, latDec)
(decImp <- coordImprecision(decimal))
#> [1] 7.078401e+04 7.272027e-09 7.433139e-09 7.082363e-09 7.441574e-09
#> [6] 7.462668e-09
(dmsImp <- coordImprecision(decimal, dms=TRUE))
#> [1] 70784.00889  1175.93550    19.59783    19.59783    19.59783    19.66253

# What if we do not know if coordinates were originally reported in
# decimal or degrees-minutes-seconds format? Most conservative option
# is to use maximum:
pmax(decImp, dmsImp)
#> [1] 70784.00889  1175.93550    19.59783    19.59783    19.59783    19.66253

# when longitude is negative and latitude is -90
long <- -45
lat <- -90
ll <- cbind(long, lat)
coordImprecision(ll)
#> [1] 55597.55
```

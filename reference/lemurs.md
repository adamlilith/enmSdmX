# Lemur occurrences from GBIF

Data frame of lemur occurrences

## Usage

``` r
data(lemurs)
```

## Format

An object of class 'data.frame'.

## Source

[GBIF](https://gbif.org)

## Examples

``` r
data(lemurs)
lemurs
#>                 species longitude  latitude     gbifID      license year
#> 1        Eulemur fulvus  48.41172 -18.89301 1933597233 CC_BY_NC_4_0 2018
#> 2        Eulemur fulvus  48.46757 -18.89491 1932318296 CC_BY_NC_4_0 2016
#> 3        Eulemur fulvus  48.54665 -18.88021 1931522956 CC_BY_NC_4_0 2018
#> 4     Eulemur rufifrons  45.20815 -22.44690 1931475740 CC_BY_NC_4_0 2017
#> 5   Eulemur rubriventer  48.56946 -18.76842 1920840455 CC_BY_NC_4_0 2018
#> 6     Eulemur rufifrons  44.61901 -20.03523 1920820886 CC_BY_NC_4_0 2018
#> 7        Eulemur fulvus  48.54841 -18.95367 1914342816 CC_BY_NC_4_0 2018
#> 8        Eulemur fulvus  48.47392 -18.84663 1914342773 CC_BY_NC_4_0 2018
#> 9        Eulemur fulvus  48.42309 -18.97797 1914334940 CC_BY_NC_4_0 2018
#> 10  Eulemur rubriventer  47.35530 -21.39986 1914328843 CC_BY_NC_4_0 2018
#> 11       Eulemur fulvus  48.51882 -18.81977 1914319695 CC_BY_NC_4_0 2018
#> 12       Eulemur fulvus  47.15777 -16.17181 1913682549 CC_BY_NC_4_0 2018
#> 13       Eulemur fulvus  48.41781 -18.86314 1901029449 CC_BY_NC_4_0 2015
#> 14       Eulemur fulvus  48.53273 -18.96453 1898789723 CC_BY_NC_4_0 2018
#> 15    Eulemur rufifrons  47.50787 -21.34741 1847637785 CC_BY_NC_4_0 2015
#> 16    Eulemur rufifrons  47.48797 -21.31248 1847625991 CC_BY_NC_4_0 2010
#> 17    Eulemur rufifrons  44.56165 -20.06668 1847625889 CC_BY_NC_4_0 2010
#> 18    Eulemur rufifrons  44.58866 -20.14055 1847625888 CC_BY_NC_4_0 2010
#> 19    Eulemur rufifrons  45.20732 -22.45402 1847599661 CC_BY_NC_4_0 2007
#> 20       Eulemur fulvus  48.44294 -18.93954 1847518949 CC_BY_NC_4_0 2017
#> 21  Eulemur rubriventer  48.48490 -18.77545 1847473298 CC_BY_NC_4_0 2018
#> 22       Eulemur fulvus  48.59590 -18.93126 1841246066 CC_BY_NC_4_0 2017
#> 23    Eulemur rufifrons  44.75605 -22.81493 1841245986 CC_BY_NC_4_0 2018
#> 24    Eulemur rufifrons  44.67628 -20.02613 1838064245 CC_BY_NC_4_0 2016
#> 25    Eulemur rufifrons  44.78926 -20.06910 1838064181 CC_BY_NC_4_0 2016
#> 26    Eulemur rufifrons  44.73208 -20.05273 1838064171 CC_BY_NC_4_0 2016
#> 27    Eulemur rufifrons  44.77064 -20.13235 1838064161 CC_BY_NC_4_0 2016
#> 28    Eulemur rufifrons  44.66548 -20.10789 1838064109 CC_BY_NC_4_0 2016
#> 29    Eulemur rufifrons  44.69127 -20.16443 1838064099 CC_BY_NC_4_0 2016
#> 30       Eulemur fulvus  48.46762 -18.82234 1836633607 CC_BY_NC_4_0 2017
#> 31  Eulemur rubriventer  48.41364 -18.83596 1831238311 CC_BY_NC_4_0 2007
#> 32    Eulemur rufifrons  45.25382 -22.41918 1831201755 CC_BY_NC_4_0 2018
#> 33       Eulemur fulvus  48.50563 -18.90323 1831196522 CC_BY_NC_4_0 2018
#> 34       Eulemur fulvus  48.46164 -18.96104 1831195304 CC_BY_NC_4_0 2018
#> 35    Eulemur rufifrons  45.23690 -22.50447 1831188156 CC_BY_NC_4_0 2018
#> 36       Eulemur fulvus  46.91591 -16.20294 1831158408 CC_BY_NC_4_0 2017
#> 37    Eulemur rufifrons  47.32272 -21.21624 1807331642 CC_BY_NC_4_0 2013
#> 38    Eulemur rufifrons  45.26598 -22.47921 1807331364 CC_BY_NC_4_0 2017
#> 39  Eulemur rubriventer  47.42204 -21.24465 1807331216 CC_BY_NC_4_0 2017
#> 40       Eulemur fulvus  47.83316 -18.45145 1807319501 CC_BY_NC_4_0 2018
#> 41       Eulemur fulvus  48.41357 -18.89645 1805386950 CC_BY_NC_4_0 2016
#> 42    Eulemur rufifrons  44.21041 -20.51650 1802717655 CC_BY_NC_4_0 2017
#> 43    Eulemur rufifrons  44.00710 -20.66188 1802717649 CC_BY_NC_4_0 2017
#> 44  Eulemur rubriventer  48.58040 -18.93489 1802716644 CC_BY_NC_4_0 2017
#> 45       Eulemur fulvus  48.40327 -18.94155 1802701150 CC_BY_NC_4_0 2017
#> 46    Eulemur rufifrons  47.54976 -21.38010 1802699450 CC_BY_NC_4_0 2017
#> 47  Eulemur rubriventer  47.37325 -21.31635 1802699248 CC_BY_NC_4_0 2017
#> 48    Eulemur rufifrons  47.57281 -21.27653 1703163910 CC_BY_NC_4_0 2017
#> 49       Eulemur fulvus  48.47388 -18.66322 1703122295 CC_BY_NC_4_0 2015
#> 50       Eulemur fulvus  48.49295 -18.84080 1699387400 CC_BY_NC_4_0 2017
#> 51       Eulemur fulvus  48.53073 -18.83802 1640063929 CC_BY_NC_4_0 2016
#> 52    Eulemur rufifrons  47.48374 -21.30360 1640060523 CC_BY_NC_4_0 2016
#> 53  Eulemur rubriventer  47.32171 -21.31731 1640060467 CC_BY_NC_4_0 2016
#> 54       Eulemur fulvus  48.59378 -18.89724 1586136180 CC_BY_NC_4_0 2016
#> 55       Eulemur fulvus  48.53336 -18.81845 1572401150 CC_BY_NC_4_0 2017
#> 56       Eulemur fulvus  48.57741 -18.85579 1572400679 CC_BY_NC_4_0 2017
#> 57       Eulemur fulvus  47.32430 -14.86981 1572395130 CC_BY_NC_4_0 2017
#> 58       Eulemur fulvus  48.49250 -18.89490 1572384705 CC_BY_NC_4_0 2017
#> 59       Eulemur fulvus  48.54987 -18.81724 1572381434 CC_BY_NC_4_0 2017
#> 60       Eulemur fulvus  48.54111 -18.84557 1572381325 CC_BY_NC_4_0 2017
#> 61    Eulemur rufifrons  47.54008 -21.32332 1571070110 CC_BY_NC_4_0 2011
#> 62       Eulemur fulvus  48.43333 -18.88498 1571066065 CC_BY_NC_4_0 2016
#> 63    Eulemur rufifrons  47.26480 -21.32813 1457582415 CC_BY_NC_4_0 2016
#> 64  Eulemur rubriventer  48.45636 -18.91906 1453409832 CC_BY_NC_4_0 2016
#> 65       Eulemur fulvus  48.43091 -18.87058 1453402962 CC_BY_NC_4_0 2016
#> 66  Eulemur rubriventer  47.25349 -21.29726 1453398351 CC_BY_NC_4_0 2016
#> 67    Eulemur rufifrons  45.24911 -22.44657 1453394577 CC_BY_NC_4_0 2016
#> 68  Eulemur rubriventer  47.24105 -21.28018 1453111511 CC_BY_NC_4_0 2016
#> 69       Eulemur fulvus  48.57188 -18.92828 1453111504 CC_BY_NC_4_0 2016
#> 70       Eulemur fulvus  47.09404 -16.15852 1453105597 CC_BY_NC_4_0 2016
#> 71  Eulemur rubriventer  48.49358 -18.84917 1453105381 CC_BY_NC_4_0 2014
#> 72  Eulemur rubriventer  47.36564 -21.32637 1453105206 CC_BY_NC_4_0 2016
#> 73       Eulemur fulvus  47.28140 -14.83177 1453088313 CC_BY_NC_4_0 2016
#> 74  Eulemur rubriventer  47.26747 -21.30787 1453088005 CC_BY_NC_4_0 2007
#> 75  Eulemur rubriventer  47.39144 -21.38079 1453087985 CC_BY_NC_4_0 2007
#> 76  Eulemur rubriventer  47.22774 -21.04149 1453070357 CC_BY_NC_4_0 2015
#> 77       Eulemur fulvus  48.56074 -18.92471 1453064587 CC_BY_NC_4_0 2015
#> 78       Eulemur fulvus  48.41803 -18.81164 1453064550 CC_BY_NC_4_0 2015
#> 79       Eulemur fulvus  48.42660 -18.84586 1453064479 CC_BY_NC_4_0 2015
#> 80       Eulemur fulvus  47.34058 -15.11734 1453061126 CC_BY_NC_4_0 2015
#> 81       Eulemur fulvus  48.57444 -18.85776 1453052327 CC_BY_NC_4_0 2009
#> 82    Eulemur rufifrons  49.29342 -18.42457 1338663823    CC_BY_4_0 2014
#> 83       Eulemur fulvus  49.29342 -18.42457 1338663780    CC_BY_4_0 2014
#> 84       Eulemur fulvus  49.21646 -18.59403 1338634871    CC_BY_4_0 2008
#> 85       Eulemur fulvus  44.65733 -20.06705 1338613853    CC_BY_4_0 2014
#> 86       Eulemur fulvus  44.78851 -18.81987 1338592222    CC_BY_4_0 2014
#> 87    Eulemur rufifrons  45.34195 -22.56456 1338582675    CC_BY_4_0 2008
#> 88       Eulemur fulvus  47.21057 -14.86058 1305169855 CC_BY_NC_4_0 2016
#> 89       Eulemur fulvus  47.39449 -14.87687 1305143330 CC_BY_NC_4_0 2016
#> 90    Eulemur rufifrons  46.90450 -21.81040 1253300697 CC_BY_NC_4_0 2006
#> 91       Eulemur fulvus  46.89653 -16.20039 1249295791 CC_BY_NC_4_0 2007
#> 92       Eulemur fulvus  48.57428 -18.97605 1249295742 CC_BY_NC_4_0 2007
#> 93       Eulemur fulvus  48.52952 -18.97318 1144284386 CC_BY_NC_4_0 2015
#> 94       Eulemur fulvus  48.21979 -18.82768 1143519960 CC_BY_NC_4_0 2014
#> 95  Eulemur rubriventer  48.53744 -18.89225 1099956120 CC_BY_NC_4_0 2007
#> 96       Eulemur fulvus  48.48830 -18.87621 1099956119 CC_BY_NC_4_0 2007
#> 97  Eulemur rubriventer  49.75124 -14.55350 1098902379 CC_BY_NC_4_0 2014
#> 98    Eulemur rufifrons  45.34195 -22.56456  921652299    CC_BY_4_0 2007
#> 99    Eulemur rufifrons  45.34195 -22.56456  921650883    CC_BY_4_0 2007
#> 100 Eulemur rubriventer  47.41047 -21.26490  921649432    CC_BY_4_0 2007
#> 101 Eulemur rubriventer  47.39409 -21.21686  911491042 CC_BY_NC_4_0 2007
#> 102      Eulemur fulvus  47.29641 -15.01195  911491028 CC_BY_NC_4_0 2007
#>     coordinateUncertaintyInMeters
#> 1                           30615
#> 2                           30615
#> 3                           30615
#> 4                           30278
#> 5                           30632
#> 6                           30508
#> 7                           30615
#> 8                           30615
#> 9                           30615
#> 10                          30396
#> 11                          30615
#> 12                          30841
#> 13                          30615
#> 14                          30615
#> 15                          30396
#> 16                          30396
#> 17                          30508
#> 18                          30508
#> 19                          30278
#> 20                          30615
#> 21                          30632
#> 22                          30615
#> 23                          30237
#> 24                          30508
#> 25                          30508
#> 26                          30508
#> 27                          30508
#> 28                          30508
#> 29                          30508
#> 30                          30615
#> 31                          30615
#> 32                          30278
#> 33                          30615
#> 34                          30615
#> 35                          30278
#> 36                          30826
#> 37                          30396
#> 38                          30278
#> 39                          30396
#> 40                          30649
#> 41                          30615
#> 42                          30472
#> 43                          30453
#> 44                          30615
#> 45                          30615
#> 46                          30396
#> 47                          30396
#> 48                          30406
#> 49                          30641
#> 50                          30624
#> 51                          30624
#> 52                          30406
#> 53                          30396
#> 54                          30624
#> 55                          30624
#> 56                          30624
#> 57                          30934
#> 58                          30615
#> 59                          30624
#> 60                          30624
#> 61                          30406
#> 62                          30624
#> 63                          30406
#> 64                          30624
#> 65                          30624
#> 66                          30406
#> 67                          30288
#> 68                          30396
#> 69                          30624
#> 70                          30848
#> 71                          30615
#> 72                          30406
#> 73                          30934
#> 74                          30396
#> 75                          30406
#> 76                          30415
#> 77                          30624
#> 78                          30624
#> 79                          30615
#> 80                          67108
#> 81                          30624
#> 82                            250
#> 83                            250
#> 84                            250
#> 85                            250
#> 86                            250
#> 87                            250
#> 88                          30934
#> 89                          30934
#> 90                          30347
#> 91                          30833
#> 92                          30624
#> 93                          10000
#> 94                          34421
#> 95                          30615
#> 96                          10000
#> 97                          10000
#> 98                            250
#> 99                            250
#> 100                           250
#> 101                         23747
#> 102                         30920
```

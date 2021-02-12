-   [Making variables](#making-variables)
    -   [The makeAgeVars function](#the-makeagevars-function)
    -   [The makeMigrVars and addMigrVars
        functions](#the-makemigrvars-and-addmigrvars-functions)
    -   [The makePropRes function](#the-makepropres-function)
-   [Getting variables](#getting-variables)
    -   [The getBSMax function](#the-getbsmax-function)
    -   [The getDates function](#the-getdates-function)
    -   [Antiretroviral (ART) functions](#antiretroviral-art-functions)
    -   [Circumcision functions](#circumcision-functions)

In this document I discuss a range of functions for making new variables
or getting variables from existing datasets.

# Making variables

## The makeAgeVars function

We have seen with the `setData` function that an `Age` variable will be
created if one doesn’t exist. Under the hood, `setData` is calling a
function called `makeAgeVars`. This function will also create an age
category variable called `AgeCat`.

``` r
Args <- setArgs(Years=c(2005:2018), Age=list(All=c(15, 49)))
hiv <- setHIV(Args)
levels(hiv$AgeCat)
[1] "[15,20)" "[20,25)" "[25,30)" "[30,35)" "[35,40)" "[40,45)" "[45,50)"
```

The length of the categories is determined by an argument to
`setArgs$AgeBy`, with a default length of 5 years. You can change this
length. For example, let’s say we want 10 year age categories.

``` r
Args <- setArgs(Years=c(2005:2018), Age=list(All=c(15, 49)), AgeBy=10)
hiv <- setHIV(Args)
levels(hiv$AgeCat)
[1] "[15,25)" "[25,35)" "[35,45)" "[45,55)"
```

Or you could create custom age categories using the `AgeCat` argument:

``` r
Args <- setArgs(Years=c(2005:2018), 
  Age=list(All=c(15, 49)), AgeCat=c(15, 20, 25, 30, 40, 50))
hiv <- setHIV(Args)
levels(hiv$AgeCat)
[1] "[15,20)" "[20,25)" "[25,30)" "[30,40)" "[40,50)"
```

We can generate an `AgeCat` variable for any dataset so long as we have
an `Age` or `time2` variable.

``` r
Args <- setArgs(Years=c(2005:2018), 
  Age=list(All=c(15, 49)), AgeCat=c(15, 20, 25, 30, 40, 50))
hiv <- getHIV() 
# Age is an existing variable in hiv
hiv <- setAge(hiv, Args)
hiv <- makeAgeVars(hiv, age_cut=Args$AgeCat)
levels(hiv$AgeCat)
[1] "[15,20)" "[20,25)" "[25,30)" "[30,40)" "[40,50)"
```

## The makeMigrVars and addMigrVars functions

This function creates two migration related variables from the Episodes
dataset: a variable that measures the cumulative time spent outside the
PIP surveillance area, and the number of in and out migration events of
the PIP surveillance in a year.

``` r
Args <- setArgs(Year=c(2010:2018))
mdat <- makeMigrVars(Args)
mdat
# A tibble: 892,502 x 8
   IIntID  Year DaysIn DaysOut InMigr OutMigr MigrCount CumTimeOut
    <int> <int>  <dbl>   <dbl>  <dbl>   <dbl>     <dbl>      <dbl>
 1     15  2012    185     181      1       0         1       0.49
 2     15  2013    365       1      0       0         0       0.25
 3     15  2014    365       1      0       0         0       0.17
 4     15  2015    365       1      0       0         0       0.13
 5     15  2016    366       0      0       0         0       0.1 
 6     15  2017      2     364      0       1         1       0.25
 7     16  2010    365       1      0       0         0       0   
 8     16  2011    365       1      0       0         0       0   
 9     16  2012    366       0      0       0         0       0   
10     16  2013     18     348      0       0         0       0.24
# … with 892,492 more rows
```

The `addMigrVars` function then merges (left-join) these variables with
an existing dataset, which must have the `IIntID` and `Year` variables.
By default, the function will carry any missing values from the
`MigrCount` and `CumTimeOut` variables forwards and backwards.

``` r
epi <- setEpisodes(Args)
epi2 <- addMigrVars(epi, mdat, carry=TRUE)
epi2
# A tibble: 2,918,680 x 24
   IIntID BSIntID Female   Age DoB        DoD         Year ExpDays
    <int>   <int>  <int> <dbl> <date>     <date>     <int>   <dbl>
 1     15    8507      0    34 1977-08-05 NA          2012      36
 2     15    8507      0    35 1977-08-05 NA          2012     149
 3     15    8507      0    35 1977-08-05 NA          2013      59
 4     15    8507      0    35 1977-08-05 NA          2013     157
 5     15    8507      0    36 1977-08-05 NA          2013     149
 6     15    8507      0    36 1977-08-05 NA          2014     216
 7     15    8507      0    37 1977-08-05 NA          2014      20
 8     15    8507      0    37 1977-08-05 NA          2014     129
 9     15    8507      0    37 1977-08-05 NA          2015     216
10     15    8507      0    38 1977-08-05 NA          2015      20
# … with 2,918,670 more rows, and 16 more variables: ObservationStart <date>,
#   ObservationEnd <date>, InMigration <dbl+lbl>, OutMigration <dbl+lbl>,
#   Resident <dbl+lbl>, AssetIndex <dbl>, OnART <dbl+lbl>,
#   EarliestARTInitDate <date>, PIPSA <chr>, AgeCat <fct>, DaysIn <dbl>,
#   DaysOut <dbl>, InMigr <dbl>, OutMigr <dbl>, MigrCount <dbl>,
#   CumTimeOut <dbl>
```

## The makePropRes function

This function will make a variable called `PropRes`, which measures the
proportion of time (in days) that a participant spent in the PIP
surveillance area for each year under observation. This variable is
useful if you want to include only observations in your analysis where
the participant spent more than, for example, 50% of the year in the PIP
surveillance area.

``` r
Args <- setArgs(Years=c(2012:2018), Age=list(All=c(15, 49)))
adat <- makePropRes(Args)
adat 
# A tibble: 390,051 x 3
   IIntID  Year PropRes
    <int> <int>   <dbl>
 1     15  2012   0.505
 2     15  2013   0.997
 3     15  2014   0.997
 4     15  2015   0.997
 5     15  2016   1    
 6     15  2017   0.005
 7     17  2012   1    
 8     17  2013   0.997
 9     17  2014   0.997
10     17  2015   0.997
# … with 390,041 more rows
dat <- setEpisodes(Args) 
dat <- dplyr::left_join(dat, adat, by=c("IIntID", "Year"))
dat <- dplyr::select(dat, IIntID, Year, ExpDays, Resident, PropRes)
dat2 <- dplyr::filter(dat, PropRes >= 0.5)
dat2
# A tibble: 766,479 x 5
   IIntID  Year ExpDays  Resident PropRes
    <int> <int>   <dbl> <dbl+lbl>   <dbl>
 1     15  2012      36         1   0.505
 2     15  2012     149         1   0.505
 3     15  2013      59         1   0.997
 4     15  2013     157         1   0.997
 5     15  2013     149         1   0.997
 6     15  2014     216         1   0.997
 7     15  2014      20         1   0.997
 8     15  2014     129         1   0.997
 9     15  2015     216         1   0.997
10     15  2015      20         1   0.997
# … with 766,469 more rows
```

# Getting variables

We have aleady seen an example of this type of function with
`getBirthDate`; there are several others.

## The getBSMax function

This function gets the most time a participant spent in a bounded
structure (BS) in a given year. Note that a participant can reside in
multiple bounded structures (BS) throughout the year, but can only be
physically present at one BS at any point in time. This function is
often used to produce an input dataset for a geospatial analysis, where
only one physical location per participant per year is allowed.

``` r
bmax <- getBSMax()
bmax
# A tibble: 1,471,861 x 3
   IIntID  Year BSIntID
    <int> <int>   <int>
 1     11  2000    2830
 2     11  2001    2830
 3     11  2002    2830
 4     11  2003    2830
 5     11  2004    2830
 6     12  2000    2460
 7     12  2001    2460
 8     12  2002    2460
 9     12  2003    2460
10     12  2004    2460
# … with 1,471,851 more rows
```

## The getDates function

-   The `getDates` function gets the earliest and latest dates of a date
    variable by `IIntID`. This is useful for determining, for example,
    the latest HIV-negative or the earliest HIV-positive test or the
    last visit date.

-   Specifically, the `getDatesMin` function gets the earliest (minimum)
    date of a variable. The first argument is a data.frame, the second
    the name of the date variable, and the third argument is the name of
    the new variable.

-   The `getDateMax` does the same thing, but gets the latest (maximum)
    date from an existing variable.

``` r
hiv <- getHIV()
# Gets the earliest HIV-negative test date
getDatesMin(hiv, "HIVNegative", "early_neg")
# A tibble: 43,326 x 2
   IIntID early_neg 
    <int> <date>    
 1     16 2009-06-02
 2     17 2004-02-09
 3     19 2009-08-04
 4     22 2006-06-01
 5     28 2004-10-07
 6     29 2011-06-02
 7     30 2004-09-19
 8     34 2004-10-04
 9     36 2011-05-21
10     41 2011-05-22
# … with 43,316 more rows
# Gets the latest HIV-negative test date
getDatesMax(hiv, "HIVNegative", "late_neg")
# A tibble: 43,326 x 2
   IIntID late_neg  
    <int> <date>    
 1     16 2011-05-23
 2     17 2011-08-06
 3     19 2014-08-06
 4     22 2015-07-15
 5     28 2006-10-06
 6     29 2013-03-22
 7     30 2011-05-21
 8     34 2018-08-08
 9     36 2013-03-23
10     41 2011-05-22
# … with 43,316 more rows
# Gets the earliest HIV-positive test date
getDatesMin(hiv, "HIVPositive", "late_neg")
# A tibble: 16,063 x 2
   IIntID late_neg  
    <int> <date>    
 1     17 2017-10-17
 2     23 2004-10-07
 3     25 2004-10-19
 4     26 2016-07-13
 5     27 2011-07-06
 6     33 2009-05-13
 7     39 2009-01-30
 8     42 2004-10-24
 9     47 2016-11-24
10     72 2016-02-26
# … with 16,053 more rows
```

These functions are used with the HIV data and in the `getRTData`
function to determine the repeat-testers for HIV. Here is an example
with the Episodes dataset, which gets the earliest episode start date.

``` r
epi <- getEpisodes()
getDatesMin(epi, "ObservationStart", "obs_start")[140000:1400008, ]
# A tibble: 1,260,009 x 2
   IIntID obs_start 
    <int> <date>    
 1 152710 2010-01-06
 2 152711 2010-01-06
 3 152712 2008-09-28
 4 152714 2010-01-28
 5 152715 2009-01-11
 6 152716 2008-03-10
 7 152717 2009-12-22
 8 152718 2010-02-21
 9 152719 2009-01-17
10 152720 2009-01-17
# … with 1,259,999 more rows
```

## Antiretroviral (ART) functions

The `getARTDates` function extracts the dates of ART initiation from the
`getEpisodes` dataset.

``` r
getARTDates()
# A tibble: 11,124 x 4
   IIntID DateOfInitiation YearOfInitiation MonthART
    <int> <date>                      <int>    <int>
 1     17 2015-01-15                   2015        1
 2     23 2012-03-09                   2012        3
 3     25 2007-08-14                   2007        8
 4     33 2011-11-24                   2011       11
 5     39 2007-10-16                   2007       10
 6     41 2010-11-25                   2010       11
 7     42 2012-07-04                   2012        7
 8     72 2008-01-30                   2008        1
 9     84 2015-03-04                   2015        3
10     95 2006-11-01                   2006       11
# … with 11,114 more rows
```

The `getEverART` function determines if HIV-positive participants were
ever on ART. It takes the `getEpisodes` data as input.

``` r
getEverART(dat=getEpisodes())
# A tibble: 243,748 x 10
   IIntID  Year   Age Female DateOfInitiation EarliestHIVPos OnART YearPos
    <int> <int> <dbl>  <int> <date>           <date>         <dbl>   <int>
 1     17  2018    49      1 2015-01-15       2018-10-03         1    2018
 2     17  2018    49      1 2015-01-15       2018-10-03         1    2018
 3     17  2018    49      1 2015-01-15       2018-10-03         3    2018
 4     17  2018    49      1 2015-01-15       2018-10-03         1    2018
 5     17  2018    50      1 2015-01-15       2018-10-03         1    2018
 6     17  2019    50      1 2015-01-15       2018-10-03         1    2018
 7     17  2019    50      1 2015-01-15       2018-10-03         1    2018
 8     17  2019    51      1 2015-01-15       2018-10-03         1    2018
 9     23  2010    37      0 NA               2010-08-12        NA    2010
10     23  2010    37      0 NA               2010-08-12        NA    2010
# … with 243,738 more rows, and 2 more variables: YearOfInitiation <int>,
#   EverART <int>
```

We can use this function to get a crude estimate of ART coverage in the
study area. For this we use the `calcARTCov` function, which takes the
dataset from `getEverART` as well as a list of arguments from `setArgs`.

``` r
Args <- setArgs(Years=c(2010:2018), Age=list(All=c(15, 49)))
calcARTCov(dat=getEverART(), Args)
  Year     N crude.rate   lci   uci
1 2010  8630      13.42 12.71 14.16
2 2011  9692      18.44 17.67 19.22
3 2012  9578      23.43 22.58 24.29
4 2013 11056      30.31 29.45 31.18
5 2014 12031      32.63 31.79 33.48
6 2015 14981      39.19 38.41 39.98
7 2016 20541      46.82 46.13 47.50
8 2017 25146      48.20 47.58 48.82
9 2018 32889      48.85 48.31 49.39
```

Note that this is likely to be an overestimate of ART coverage given
that perfect adherence is assumed from the date of ART initiation. Also,
it uses the binomial exact method to calculate confidence intervals,
which seem narrow. Use this function with caution. As far as I know,
very little work has been spent on developing an accurate ART coverage
measure from the AHRI data.

## Circumcision functions

There are two basic functions for working with the male circumcision
data: `getCircumcisionData` and `addCircumVar`.

The `getCircumcisionData` extracts the date of circumcision variable
from the men’s general health dataset (see the `getMGH`).

``` r
getCircumcisionData()
# A tibble: 7,886 x 3
   IIntID YearCircum EverCircum
 *  <int>      <int>      <dbl>
 1     25       2018          1
 2     88       2018          1
 3    131       2016          1
 4    150       2010          1
 5    156       2019          1
 6    184       2014          1
 7    202       2016          1
 8    212       2019          1
 9    246       2016          1
10    265       2018          1
# … with 7,876 more rows
```

The dataset gives the year in which the `IIntID` was circumcised and an
`EverCircum` variable indicating that the `IIntID` was circumcised.

The `addCircumVar` function adds the dataset created by
`getCircumcisionData` to an existing dataset that must have an `IIntID`
variable. The function also carries forward values for `EverCircum`
(once circumcised, always circumcised?) All other values are given 0.

``` r
# Make an existing dataset
rtdat <- getRTData()
sdat <- splitAtEarlyPos(rtdat)
addCircumVar(sdat)
# A tibble: 196,555 x 10
# Groups:   IIntID [28,610]
   IIntID Female late_neg   early_pos  obs_start  obs_end    sero_event  Year
    <int>  <int> <date>     <date>     <date>     <date>          <dbl> <int>
 1     16      1 2011-05-23 NA         2009-06-02 2010-01-01          0  2009
 2     16      1 2011-05-23 NA         2010-01-01 2011-01-01          0  2010
 3     16      1 2011-05-23 NA         2011-01-01 2011-05-23          0  2011
 4     17      1 2011-08-06 2017-10-17 2004-02-09 2005-01-01          0  2004
 5     17      1 2011-08-06 2017-10-17 2005-01-01 2006-01-01          0  2005
 6     17      1 2011-08-06 2017-10-17 2006-01-01 2007-01-01          0  2006
 7     17      1 2011-08-06 2017-10-17 2007-01-01 2008-01-01          0  2007
 8     17      1 2011-08-06 2017-10-17 2008-01-01 2009-01-01          0  2008
 9     17      1 2011-08-06 2017-10-17 2009-01-01 2010-01-01          0  2009
10     17      1 2011-08-06 2017-10-17 2010-01-01 2011-01-01          0  2010
# … with 196,545 more rows, and 2 more variables: Time <dbl>,
#   EverCircum <dbl>
```

When the second argument is omitted, `addCircumVar` calls
`getCircumcisionData`.

(This document was compiled with `ahri` version 1.2.6 )

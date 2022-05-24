-   [Making variables](#making-variables)
    -   [The makeAgeVars function](#the-makeagevars-function)
    -   [The makePropRes function](#the-makepropres-function)
-   [Getting variables](#getting-variables)
    -   [The getBSMax function](#the-getbsmax-function)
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
# A tibble: 390,051 × 3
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
# A tibble: 766,479 × 5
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
# A tibble: 1,471,861 × 3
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

## Antiretroviral (ART) functions

The `getARTDates` function extracts the dates of ART initiation from the
`getEpisodes` dataset.

``` r
getARTDates()
# A tibble: 11,124 × 4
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
# A tibble: 243,748 × 10
   IIntID  Year   Age Female DateOfInitiation EarliestHIVPos     OnART YearPos
    <int> <int> <dbl>  <int> <date>           <date>         <dbl+lbl>   <int>
 1     17  2018    49      1 2015-01-15       2018-10-03             1    2018
 2     17  2018    49      1 2015-01-15       2018-10-03             1    2018
 3     17  2018    49      1 2015-01-15       2018-10-03             3    2018
 4     17  2018    49      1 2015-01-15       2018-10-03             1    2018
 5     17  2018    50      1 2015-01-15       2018-10-03             1    2018
 6     17  2019    50      1 2015-01-15       2018-10-03             1    2018
 7     17  2019    50      1 2015-01-15       2018-10-03             1    2018
 8     17  2019    51      1 2015-01-15       2018-10-03             1    2018
 9     23  2010    37      0 NA               2010-08-12            NA    2010
10     23  2010    37      0 NA               2010-08-12            NA    2010
# … with 243,738 more rows, and 2 more variables: YearOfInitiation <int>,
#   EverART <int>
```

## Circumcision functions

There are two basic functions for working with the male circumcision
data: `getCircumcisionData` and `addCircumVar`.

The `getCircumcisionData` extracts the date of circumcision variable
from the men’s general health dataset (see the `getMGH`).

``` r
getCircumcisionData()
# A tibble: 7,886 × 3
   IIntID YearCircum EverCircum
    <int>      <int>      <dbl>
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
# A tibble: 196,555 × 10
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

(This document was compiled with `ahri` version 1.4.0 )

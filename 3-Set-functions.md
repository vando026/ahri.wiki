-   [Setting the data](#setting-the-data)
    -   [The setArgs function](#the-setargs-function)
    -   [The setHIV and setEpisodes
        functions](#the-sethiv-and-setepisodes-functions)
    -   [The setAge function](#the-setage-function)
    -   [The makeAgeVars function](#the-makeagevars-function)
    -   [The getBirthDate function](#the-getbirthdate-function)
    -   [The setData function](#the-setdata-function)
    -   [The dropTasP function](#the-droptasp-function)

# Setting the data

In this vignette I describe some functions for simplifying the decisions
that you make about your analysis. For example, I you want to calculate
HIV incidence for women betweeen a specific age range, then you can pass
these parameters to a master function, which will then ensure that HIV
incidence is calculated for this sub-group.

## The setArgs function

An important and useful function for managing settings and parameters
throughout various `ahri` functions is the `setArgs` function. The
general idea is to set and keep paramaters in a single function called
`setArgs`, which is assigned to a name, and that name is passed as an
argument to other functions.

You can see the arguments in the help file if you type `?setArgs` or
print them to the console.

``` r
library(ahri)
getFiles <- setFiles("~/Seafile/AHRI_Data/2020")
Args <- setArgs()
# This will show default arguments
Args$Years
```

    ##  [1] 2000 2001 2002 2003 2004 2005 2006 2007 2008 2009 2010 2011 2012 2013
    ## [15] 2014 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024 2025

``` r
Args$Age
```

    ## $All
    ## [1]   0 100

`setArgs` is most useful when trying to set the data, for example, by
year, sex, and age. We just set the arguments once, and use them for the
relevant functions. Let’s say we only want to work with observations
from years 2010 to 2018 and for men and women aged 15 to 49 years. We
pass these conditions to the `Years` and `Age` arguments:

``` r
Args <- setArgs(
  Years=c(2010:2018), 
  Age=list(All=c(15, 49)))
```

## The setHIV and setEpisodes functions

The `setHIV` and `setEpisodes` are two functions that take `setArgs` as
an argument.

``` r
hiv <- setHIV(Args)
sort(unique(hiv$Year))
```

    ## [1] 2010 2011 2012 2013 2014 2015 2016 2017 2018

``` r
unique(hiv$Female)
```

    ## [1] 1 0

``` r
summary(hiv$Age)[c(1, 6)]
```

    ## Min. Max. 
    ##   15   49

The `hiv` dataset is now subset by year, age, and sex. We can restrict
the data to only men aged 15 to 25 years as follows.

``` r
Args <- setArgs(Years=c(2010:2018), 
  Age=list(Mal=c(15, 25)))
hiv <- setHIV(Args)
unique(hiv$Female)
```

    ## [1] 0

``` r
summary(hiv$Age)[c(1, 6)]
```

    ## Min. Max. 
    ##   15   25

We can set different ages for men and women:

``` r
Args <- setArgs(Years=c(2010:2018), 
  Age=list(Mal=c(15, 25), Fem=c(15, 35)))
hiv <- setHIV(Args)
summary(hiv$Age[hiv$Female==1])[c(1, 6)]
```

    ## Min. Max. 
    ##   15   35

``` r
summary(hiv$Age[hiv$Female==0])[c(1, 6)]
```

    ## Min. Max. 
    ##   15   25

This is the same for the `setEpisodes` function.

``` r
Args <- setArgs(
  Years=c(2005:2018),
  Age=list(All=c(25, 40)))
epi <- setEpisodes(Args)
sort(unique(epi$Year))
```

    ##  [1] 2005 2006 2007 2008 2009 2010 2011 2012 2013 2014 2015 2016 2017 2018

``` r
summary(epi$Age)[c(1, 6)]
```

    ## Min. Max. 
    ##   25   40

## The setAge function

`setHIV` and `setEpisodes` are high level functions that call the
`setAge` and `setData` functions, which I document below. I have made
these functions available in case you want to use them for specific
tasks, such as to subset any dataset by age and sex, providing it has
the required `Age` and `Female` variables.

``` r
hiv <- getHIV()
Args <- setArgs(Years=c(2005:2018), Age=list(Fem=c(15, 19), Mal=c(15, 25)))
hiv <- setAge(hiv, Args)
summary(hiv$Age[hiv$Female==1])[c(1, 6)]
```

    ## Min. Max. 
    ##   15   19

``` r
summary(hiv$Age[hiv$Female==0])[c(1, 6)]
```

    ## Min. Max. 
    ##   15   25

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

If an `Age` column does not exist, `makeAgeVars` can make it if you
provide a reference date with which to calculate the age. For example,
the `getRTData` function makes a dataset for repeat-testers but it does
not come with an `Age` variable because the test dates can span over
more than 1 year. We can use `makeAgeVars` to calculate the age at the
last HIV-negative test (`late_neg`) by subtracting it from the
participant’s birthdate.

``` r
Args <- setArgs(Years=c(2010:2018), Age=list(Fem=c(15, 30))) 
rtdat <- getRTData(dat = setHIV(Args))
rtdat <- makeAgeVars(rtdat, age_cut = Args$AgeCat, time2 = "late_neg")
rtdat
```

    ## # A tibble: 5,991 × 8
    ##    IIntID Female obs_start  late_neg   early_pos  sero_event   Age AgeCat 
    ##     <int>  <int> <date>     <date>     <date>          <dbl> <dbl> <fct>  
    ##  1     48      1 2016-04-08 2017-06-27 NA                  0    17 [15,20)
    ##  2     51      1 2011-10-20 2015-11-02 NA                  0    23 [20,25)
    ##  3     54      1 2013-11-12 2018-08-30 NA                  0    21 [20,25)
    ##  4    103      1 2014-07-23 2017-04-10 NA                  0    25 [25,30)
    ##  5    106      1 2013-07-09 2014-07-23 NA                  0    16 [15,20)
    ##  6    221      1 2010-02-16 2015-10-13 NA                  0    30 [30,35)
    ##  7    223      1 2010-02-23 2018-07-04 NA                  0    26 [25,30)
    ##  8    230      1 2015-10-13 2016-10-20 NA                  0    19 [15,20)
    ##  9    268      1 2010-03-17 2010-03-17 2013-02-28          1    18 [15,20)
    ## 10    271      1 2013-03-25 2018-05-16 NA                  0    21 [20,25)
    ## # … with 5,981 more rows

## The getBirthDate function

A useful function is `getBirthDate`, which extracts the `DoB` (Date of
Birth) variable from the `getEpisodes` dataset. This function is used by
`makeAgeVars` as demonstrated in the example above.

``` r
bdat <- getBirthDate()
bdat
```

    ## # A tibble: 178,452 × 2
    ##    IIntID DateOfBirth
    ##     <int> <date>     
    ##  1     11 1945-01-10 
    ##  2     12 1940-12-26 
    ##  3     13 1961-03-07 
    ##  4     14 1974-12-24 
    ##  5     15 1977-08-05 
    ##  6     16 1952-11-16 
    ##  7     17 1968-06-05 
    ##  8     18 1979-04-05 
    ##  9     19 1939-08-18 
    ## 10     20 1973-06-25 
    ## # … with 178,442 more rows

This is mainly a helper fuction used elsewhere, as demonstrated below.

## The setData function

For any dataset, the `setData` function will subset by the data by age,
sex (using `setAge` and by year. For this function, the `Year` and
`Female` columns are needed. If the `Age` column is not available, then
`setData` will create one for you.

For example, pretend you just created a dataset that doesnt have an age
variable, and all you have is the start or end date of the episode, and
the date of birth. This is typically the case when you split data into
episodes, and you need to recalculate the age by episode. Using the
`getBirthDate` function, we can get the birth dates and then pass that
data as an argument to `setData`.

``` r
epi <- getEpisodes()
# No Age variable
epi2 <- dplyr::select(epi, IIntID, Year, Female, ObservationStart, ObservationEnd)
names(epi2)
```

    ## [1] "IIntID"           "Year"             "Female"          
    ## [4] "ObservationStart" "ObservationEnd"

``` r
Args <- setArgs(Years=c(2005:2018), Age=list(All=c(15, 35)))
# Make age at the start of the episode
epi3 <- setData(epi2, Args, time2="ObservationStart", birthdate=getBirthDate())
summary(epi3$Age)[c(1, 6)]
```

    ## Min. Max. 
    ##   15   35

You can also pass on a custom function to `setData` through `setArgs` to
do further data processing. For example, let’s keep participants
according to some value defined in the custom function below.

``` r
dropID <- function(dat) {
  dat <- dplyr::mutate(dat, Val = rbinom(nrow(dat), 1, 0.4))
  # keep participants only if val==1
  dplyr::filter(dat, Val==1)
}
Args <- setArgs(Years=c(2005:2018), Age=list(All=c(15, 19)), setFun=dropID)
epi4 <- setData(epi2, Args, time2="ObservationStart", birthdate=getBirthDate())
epi4
```

    ## # A tibble: 227,766 × 8
    ##    IIntID  Year Female ObservationStart ObservationEnd   Age AgeCat    Val
    ##     <int> <int>  <int> <date>           <date>         <dbl> <fct>   <int>
    ##  1     21  2005      0 2005-05-19       2005-05-29        15 [15,20)     1
    ##  2     29  2009      0 2009-01-01       2009-03-28        15 [15,20)     1
    ##  3     29  2010      0 2010-01-01       2010-03-11        16 [15,20)     1
    ##  4     29  2010      0 2010-03-12       2010-09-05        16 [15,20)     1
    ##  5     29  2010      0 2010-09-25       2010-12-31        17 [15,20)     1
    ##  6     29  2011      0 2011-07-21       2011-09-05        17 [15,20)     1
    ##  7     29  2013      0 2013-03-23       2013-09-05        19 [15,20)     1
    ##  8     29  2013      0 2013-09-06       2013-10-23        19 [15,20)     1
    ##  9     32  2012      0 2012-01-01       2012-05-03        15 [15,20)     1
    ## 10     32  2013      0 2013-01-01       2013-01-05        16 [15,20)     1
    ## # … with 227,756 more rows

The `setFun` argument in `setArgs` becomes useful when you have to
process data in the ith iteration of i = 1,…K iterations.

## The dropTasP function

Earlier we saw the use of `dropTasP` as an argument in `readEpisodes`
and `readHIVData`. This is a standalone function that can be used for
any dataset so long as it has a `BSIntID` variable. For example, let’s
say we read in the data with TasP observations and later we want to drop
these observations.

``` r
hiv <- readHIVData(dropTasP=FALSE, write_rda=FALSE)
nrow(hiv)
```

    ## [1] 184985

``` r
hiv1 <- dropTasPData(hiv)
nrow(hiv1)
```

    ## [1] 168196

(This document was compiled with `ahri` version 1.4.4 )

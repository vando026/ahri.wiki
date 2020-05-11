-   [Preparing the HIV incidence
    data](#preparing-the-hiv-incidence-data)
    -   [The getRTData function](#the-getrtdata-function)
-   [Imputation](#imputation)
    -   [Seroconversion date
        imputation](#seroconversion-date-imputation)
-   [Censoring and splitting the
    data](#censoring-and-splitting-the-data)
    -   [The splitAtSeroDate function](#the-splitatserodate-function)
    -   [The splitAtEarlyPos function](#the-splitatearlypos-function)
-   [Combining the functions](#combining-the-functions)
    -   [The getIncData function](#the-getincdata-function)
-   [Calculating HIV incidence](#calculating-hiv-incidence)
    -   [The AggBy functions](#the-aggby-functions)
    -   [The AggFunc factory](#the-aggfunc-factory)
    -   [Crude incidence](#crude-incidence)
    -   [Age-adjusted incidence](#age-adjusted-incidence)

In Part A of this documentation, I will describe functions to work with
the HIV data, including imputation of the seroconversion date and
estimating the annual HIV incidence rate.

Preparing the HIV incidence data
================================

The getRTData function
----------------------

The `getRTData` functions creates a cohort of repeat-testers, defined as
any participant at least 15 years old with an earliest HIV-negative test
date followed by at least one (HIV-negative or HV-positive) test date.

You must pass the dataframe generated from `getHIV` as its first
argument. The repeat-testers dataset shows one row per participant with
an `obs_start` (earliest HIV-negative) date and either a latest
HIV-negative or earliest HIV-positive date. If the repeat-tester has an
earliest HIV-positive date, then `sero_event==1` is an indicator
variable for a recorded HIV-positive event.

``` r
Args <- setArgs(Years=c(2010:2018), 
  Age=list(All=c(15, 49)))
hiv  <- getHIV()
rtdat <- getRTData(hiv)
rtdat
# A tibble: 27,827 x 6
   IIntID Female obs_start  late_neg   early_pos  sero_event
    <int>  <int> <date>     <date>     <date>          <dbl>
 1     16      1 2009-06-02 2011-05-23 NA                  0
 2     17      1 2004-02-09 2011-08-06 2017-10-17          1
 3     19      1 2009-08-04 2014-08-06 NA                  0
 4     22      1 2006-06-01 2015-07-15 NA                  0
 5     28      0 2004-10-07 2006-10-06 NA                  0
 6     29      0 2011-06-02 2013-03-22 NA                  0
 7     30      0 2004-09-19 2011-05-21 NA                  0
 8     34      1 2004-10-04 2018-08-08 NA                  0
 9     36      0 2011-05-21 2013-03-23 NA                  0
10     45      0 2010-09-11 2011-09-06 NA                  0
# ... with 27,817 more rows
```

Imputation
==========

Seroconversion date imputation
------------------------------

A typical next step in working with the repeat-testers dataset is to
impute a seroconversion date. The `ahri` library provides three *ad hoc*
methods for doing this: mid-point, end-point, and single random-point
imputation.

The `imputeMidPoint` function takes a dataset from `getRTData`, which
must contain the variables `late_neg` and `early_pos`, and imputes a
seroconversion date at the mid-point of the latest HIV-negative and
earliest HIV-positive test dates.

``` r
mdat <- imputeMidPoint(rtdat)
ex_ids <- c(16, 17, 47, 236, 241, 259)
filter(mdat, IIntID %in% ex_ids)
# A tibble: 6 x 7
  IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
   <int>  <int> <date>     <date>     <date>          <dbl> <date>    
1     16      1 2009-06-02 2011-05-23 NA                  0 NA        
2     17      1 2004-02-09 2011-08-06 2017-10-17          1 2014-09-11
3     47      1 2004-03-25 2005-08-23 2016-11-24          1 2011-04-09
4    236      1 2003-07-02 2005-04-16 2005-08-29          1 2005-06-22
5    241      1 2003-07-02 2003-07-02 2005-04-14          1 2004-05-23
6    259      0 2010-07-30 2011-07-15 NA                  0 NA        
```

The `imputeEndPoint` function imputes the seroconversion date at the
earliest HIV-positive test date, which is not recommended for incidence
rate estimation with the AHRI data.

``` r
edat <- imputeEndPoint(rtdat) 
filter(edat, IIntID %in% ex_ids)
# A tibble: 6 x 7
  IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
   <int>  <int> <date>     <date>     <date>          <dbl> <date>    
1     16      1 2009-06-02 2011-05-23 NA                  0 NA        
2     17      1 2004-02-09 2011-08-06 2017-10-17          1 2017-10-17
3     47      1 2004-03-25 2005-08-23 2016-11-24          1 2016-11-24
4    236      1 2003-07-02 2005-04-16 2005-08-29          1 2005-08-29
5    241      1 2003-07-02 2003-07-02 2005-04-14          1 2005-04-14
6    259      0 2010-07-30 2011-07-15 NA                  0 NA        
```

The `imputeRandomPoint` imputes a single random seroconversion date
between the latest HIV-negative and earliest HIV-positive test dates.
The random date is drawn from a uniform distribution bound by these two
dates.

``` r
set.seed(1234)
rdat <- imputeMidPoint(rtdat)
filter(rdat, IIntID %in% ex_ids)
# A tibble: 6 x 7
  IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
   <int>  <int> <date>     <date>     <date>          <dbl> <date>    
1     16      1 2009-06-02 2011-05-23 NA                  0 NA        
2     17      1 2004-02-09 2011-08-06 2017-10-17          1 2014-09-11
3     47      1 2004-03-25 2005-08-23 2016-11-24          1 2011-04-09
4    236      1 2003-07-02 2005-04-16 2005-08-29          1 2005-06-22
5    241      1 2003-07-02 2003-07-02 2005-04-14          1 2004-05-23
6    259      0 2010-07-30 2011-07-15 NA                  0 NA        
```

Censoring and splitting the data
================================

The splitAtSeroDate function
----------------------------

We can use the `splitAtSeroDate` function to right censor the data at
the imputed or latest HIV-negative date, and create annual episodes for
each repeat-tester. So using the `rdat` (random-point) dataset from
above:

``` r
sdat <- splitAtSeroDate(rdat)
sdat
# A tibble: 178,638 x 10
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl>
 1     16      1 2011-05-23 NA         NA         2009-06-02 2010-01-01          0  2009   213
 2     16      1 2011-05-23 NA         NA         2010-01-01 2011-01-01          0  2010   365
 3     16      1 2011-05-23 NA         NA         2011-01-01 2011-05-23          0  2011   142
 4     17      1 2011-08-06 2017-10-17 2014-09-11 2004-02-09 2005-01-01          0  2004   327
 5     17      1 2011-08-06 2017-10-17 2014-09-11 2005-01-01 2006-01-01          0  2005   365
 6     17      1 2011-08-06 2017-10-17 2014-09-11 2006-01-01 2007-01-01          0  2006   365
 7     17      1 2011-08-06 2017-10-17 2014-09-11 2007-01-01 2008-01-01          0  2007   365
 8     17      1 2011-08-06 2017-10-17 2014-09-11 2008-01-01 2009-01-01          0  2008   366
 9     17      1 2011-08-06 2017-10-17 2014-09-11 2009-01-01 2010-01-01          0  2009   365
10     17      1 2011-08-06 2017-10-17 2014-09-11 2010-01-01 2011-01-01          0  2010   365
# ... with 178,628 more rows
```

The data is now split into episodes for each repeat-tester, with a
`Time` variable thrown in for free. This variable gives the number of
exposure days in the respective episode, which is useful for computing
incidence later on.

The splitAtEarlyPos function
----------------------------

We can also split the data into episodes using the earliest HIV-positive
date.

``` r
ep_dat <- splitAtEarlyPos(rdat)
ep_dat
# A tibble: 186,366 x 10
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl>
 1     16      1 2011-05-23 NA         NA         2009-06-02 2010-01-01          0  2009   213
 2     16      1 2011-05-23 NA         NA         2010-01-01 2011-01-01          0  2010   365
 3     16      1 2011-05-23 NA         NA         2011-01-01 2011-05-23          0  2011   142
 4     17      1 2011-08-06 2017-10-17 2014-09-11 2004-02-09 2005-01-01          0  2004   327
 5     17      1 2011-08-06 2017-10-17 2014-09-11 2005-01-01 2006-01-01          0  2005   365
 6     17      1 2011-08-06 2017-10-17 2014-09-11 2006-01-01 2007-01-01          0  2006   365
 7     17      1 2011-08-06 2017-10-17 2014-09-11 2007-01-01 2008-01-01          0  2007   365
 8     17      1 2011-08-06 2017-10-17 2014-09-11 2008-01-01 2009-01-01          0  2008   366
 9     17      1 2011-08-06 2017-10-17 2014-09-11 2009-01-01 2010-01-01          0  2009   365
10     17      1 2011-08-06 2017-10-17 2014-09-11 2010-01-01 2011-01-01          0  2010   365
# ... with 186,356 more rows
```

Combining the functions
=======================

The getIncData function
-----------------------

The `getIncData` function combines the above steps by imputing the sero
dates, splitting the data at the right censoring date, and creating an
age variable by episode. We can select the imputation method you want to
use by passing it to the `setArgs` function. For example, if we want to
use single random-point imputation, we can do:

``` r
# Start from scratch
Args <- setArgs(Years=c(2008:2018), 
  Age=list(All=c(15, 45)),
  imputeMethod=imputeRandomPoint)
hiv <- getHIV()
rtdat <- getRTData(hiv)
idat <- getIncData(rtdat, bdat=getBirthDate(), Args)
idat
# A tibble: 83,063 x 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time   Age AgeCat
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl> <dbl> <fct> 
 1     17      1 2011-08-06 2017-10-17 2014-05-06 2008-01-01 2009-01-01          0  2008   366    40 [40,4~
 2     17      1 2011-08-06 2017-10-17 2014-05-06 2009-01-01 2010-01-01          0  2009   365    41 [40,4~
 3     17      1 2011-08-06 2017-10-17 2014-05-06 2010-01-01 2011-01-01          0  2010   365    42 [40,4~
 4     17      1 2011-08-06 2017-10-17 2014-05-06 2011-01-01 2012-01-01          0  2011   365    43 [40,4~
 5     17      1 2011-08-06 2017-10-17 2014-05-06 2012-01-01 2013-01-01          0  2012   366    44 [40,4~
 6     17      1 2011-08-06 2017-10-17 2014-05-06 2013-01-01 2014-01-01          0  2013   365    45 [45,5~
 7     17      1 2011-08-06 2017-10-17 2014-05-06 2014-01-01 2014-05-06          1  2014   125    45 [45,5~
 8     29      0 2013-03-22 NA         NA         2011-06-02 2012-01-01          0  2011   213    18 [15,2~
 9     29      0 2013-03-22 NA         NA         2012-01-01 2013-01-01          0  2012   366    19 [15,2~
10     29      0 2013-03-22 NA         NA         2013-01-01 2013-03-22          0  2013    80    19 [15,2~
# ... with 83,053 more rows, and 1 more variable: tscale <dbl>
```

Behind the scenes, the `getIncData` calls some functions that you should
already be familiar with.

``` r
getIncData 
function(rtdat, bdat, Args, func=identity) {
  dat <- Args$imputeMethod(rtdat)
  edat <- splitAtSeroDate(dat) 
  edat <- setData(edat, Args, time2="obs_end", birthdate=bdat)
  edat <- mutate(edat, tscale = Time/365.25)
  func(edat)
}
<environment: namespace:ahri>
```

It also creates a `tscale` variable that will be used later in the
calculation of the incidence using Poisson regression. In addition, you
can pass a custom function to the `func` argument in case you want to do
further data processing–for example, creating a function to restrict the
data to only circumcised men. This is useful for applying a function to
multiple dataset in the multiple imputation approach. On this point, we
also pass the birth-date function as an argument to create an age
variable for each episode, and therefore avoid having to generate the
same birthdate data at each iteration.

Calculating HIV incidence
=========================

The AggBy functions
-------------------

We are now ready to calculate the HIV incidence. The first task is to
aggregate the number of seroconversion events and person-time by either
year or age. We can do this with the `AggByYear` or `AggByAge`
functions. Starting by year:

``` r
idat_yr <- AggByYear(idat)
idat_yr
   Year sero_event   pyears
1  2008        305 7829.377
2  2009        292 7437.952
3  2010        306 7224.649
4  2011        274 7033.659
5  2012        272 6684.249
6  2013        297 6776.074
7  2014        268 6807.849
8  2015        221 6694.396
9  2016        167 6048.197
10 2017        134 4900.868
11 2018         47 2217.254
```

And by age:

``` r
# Show age groups
levels(idat$AgeCat)
[1] "[15,20)" "[20,25)" "[25,30)" "[30,35)" "[35,40)" "[40,45)" "[45,50)"
idat_age <- AggByAge(idat)
idat_age
   AgeCat sero_event    pyears
1 [15,20)        514 17933.462
2 [20,25)        966 20750.842
3 [25,30)        591 12075.828
4 [30,35)        279  6787.496
5 [35,40)        109  5298.642
6 [40,45)         96  5571.025
7 [45,50)         28  1237.229
```

Notice that the incidence is automatically calculated by age-groups,
which you would have set in the `setArgs` function. See also the
`setData` and `makeAgeVars` functions that I described previously. If
you want to calculate by different age groups, you could do:

``` r
idat2 <- makeAgeVars(idat, time2="obs_start", 
  age_cut= c(15, 20, 25, 30, 40, 50))
idat_age2 <- AggByAge(idat2)
idat_age2
   AgeCat sero_event    pyears
1 [15,20)        607 22696.893
2 [20,25)        957 18848.767
3 [25,30)        548 10777.593
4 [30,40)        358 11542.374
5 [40,50)        113  5788.246
```

The AggFunc factory
-------------------

Let’s say that you wanted to do multiple imputations on more than one
grouping variable, say by age category and sex. To do this we use the
function factory `AggFunc`, which is a wrapper around R’s `aggregate`
function. In this case, we can use R forumla syntax to pass the grouping
variables as an argument to `AggFun` like so:

``` r
AggByAgeFem = AggFunc("AgeCat + Female")
idat_age3 = AggByAgeFem(idat2)
idat_age3
    AgeCat Female sero_event    pyears
1  [15,20)      0         77 10558.122
2  [20,25)      0        232  8154.450
3  [25,30)      0        163  4494.875
4  [30,40)      0        128  4076.167
5  [40,50)      0         31  1482.245
6  [15,20)      1        530 12138.771
7  [20,25)      1        725 10694.316
8  [25,30)      1        385  6282.719
9  [30,40)      1        230  7466.207
10 [40,50)      1         82  4306.001
```

So to recap. First, you create a new function by passing a right hand
side formula of grouping variables. For example, you could expand the
example above to `("AgeCat + Female + Year")`. Then your newly created
function takes an incidence dataset as an argument.

Crude incidence
---------------

We are ready to calculate the crude incidence with 95% confidence
intervals using the Poisson exact method, which is what the
`calcPoisExact` function does.

``` r
calcPoisExact(idat_yr, byVar="Year")
     sero_event   pyears  rate   lci   uci conf.level
2008        305 7829.377 3.896 3.471 4.358       0.95
2009        292 7437.952 3.926 3.488 4.403       0.95
2010        306 7224.649 4.235 3.774 4.738       0.95
2011        274 7033.659 3.896 3.448 4.385       0.95
2012        272 6684.249 4.069 3.600 4.583       0.95
2013        297 6776.074 4.383 3.899 4.911       0.95
2014        268 6807.849 3.937 3.479 4.437       0.95
2015        221 6694.396 3.301 2.880 3.766       0.95
2016        167 6048.197 2.761 2.358 3.213       0.95
2017        134 4900.868 2.734 2.291 3.238       0.95
2018         47 2217.254 2.120 1.558 2.819       0.95

calcPoisExact(idat_age2, byVar="AgeCat")
        sero_event    pyears  rate   lci   uci conf.level
[15,20)        607 22696.893 2.674 2.466 2.896       0.95
[20,25)        957 18848.767 5.077 4.761 5.409       0.95
[25,30)        548 10777.593 5.085 4.668 5.529       0.95
[30,40)        358 11542.374 3.102 2.789 3.440       0.95
[40,50)        113  5788.246 1.952 1.609 2.347       0.95
```

Another method would be to obtain Poisson regression coefficients and
confidence intervals. We can use standard functions from R’s library for
this purpose.

``` r
# Make year a factor variable
idat <- dplyr::mutate(idat, Year = as.factor(Year))
sformula <- "sero_event ~ - 1 + Year + offset(log(tscale))"
# Run the Poisson model
mod <- stats::glm(as.formula(sformula), data=idat, family=poisson)
mod

Call:  stats::glm(formula = as.formula(sformula), family = poisson, 
    data = idat)

Coefficients:
Year2008  Year2009  Year2010  Year2011  Year2012  Year2013  Year2014  Year2015  Year2016  Year2017  Year2018  
  -3.245    -3.238    -3.162    -3.245    -3.202    -3.127    -3.235    -3.411    -3.590    -3.599    -3.854  

Degrees of Freedom: 83063 Total (i.e. Null);  83052 Residual
Null Deviance:      139500 
Residual Deviance: 22320    AIC: 27510
```

The next step is to transform the linear predictors into incidence rates
per 100 person-years with 95% confidence intervals. We can use the
`ahri` function `MIpredict` for this purpose. The `MIpredict` function
is similar to R’s `glm.predict` function in that it takes an object and
a new data.frame to look for variables with which to predict. For the
crude annual incidence rate, the new dataframe consists of the `Year`
and `tscale` variables.

``` r
yr_dat <- data.frame(Year=unique(idat$Year), tscale=1)
yr_dat
   Year tscale
1  2008      1
2  2009      1
3  2010      1
4  2011      1
5  2012      1
6  2013      1
7  2014      1
8  2015      1
9  2016      1
10 2017      1
11 2018      1
MIpredict(mod, newdata=yr_dat)
          fit    se.fit      lci      uci
2008 3.895584 0.2230560 3.458403 4.332766
2009 3.925812 0.2297368 3.475536 4.376088
2010 4.235500 0.2421226 3.760948 4.710052
2011 3.895554 0.2353348 3.434306 4.356802
2012 4.069268 0.2467312 3.585684 4.552852
2013 4.383069 0.2543263 3.884599 4.881540
2014 3.936632 0.2404638 3.465332 4.407933
2015 3.301269 0.2220614 2.866037 3.736501
2016 2.761153 0.2136503 2.342407 3.179900
2017 2.734210 0.2361854 2.271295 3.197124
2018 2.119740 0.3090270 1.514059 2.725422
```

Please note that these incidence rate estimates are for a single dataset
with one seroconversion date imputed for each HIV-positive
repeat-tester. Ideally, we would want to generate multiple imputed
datasets (as discussed in Part 5B of this documentation.)

Age-adjusted incidence
----------------------

We could use the same method as above to obtain the age-adjusted
incidence rates. To do this, we use the `ahri` function `getAgeYear` to
create a dataset of predictor variables that includes `Year` and `Age`.

``` r
sformula <- "sero_event ~ - 1 + Year + Year:Age + offset(log(tscale))"
mod <- stats::glm(as.formula(sformula), data=idat, family=poisson)
age_dat <- getAgeYear(setHIV(Args))
age_dat
# A tibble: 11 x 3
   Year    Age tscale
   <fct> <dbl>  <dbl>
 1 2008   24.9      1
 2 2009   26.0      1
 3 2010   25.6      1
 4 2011   26.0      1
 5 2012   25.5      1
 6 2013   25.2      1
 7 2014   25.8      1
 8 2015   25.8      1
 9 2016   25.8      1
10 2017   26.5      1
11 2018   26.4      1
MIpredict(mod, newdata=age_dat)
          fit    se.fit      lci      uci
2008 3.902059 0.2236466 3.463720 4.340398
2009 3.828946 0.2301529 3.377855 4.280038
2010 4.199402 0.2425829 3.723948 4.674856
2011 3.772927 0.2358225 3.310723 4.235130
2012 4.085722 0.2478139 3.600015 4.571428
2013 4.405555 0.2556494 3.904491 4.906618
2014 3.885427 0.2406025 3.413854 4.356999
2015 3.302384 0.2221485 2.866981 3.737787
2016 2.764021 0.2139086 2.344768 3.183274
2017 2.734986 0.2380880 2.268342 3.201630
2018 2.063067 0.3114329 1.452670 2.673464
```

So from scratch, to calculate the HIV incidence rate for one imputed
dataset, you would do:

(This document was compiled with `ahri` version 1.0.1 )

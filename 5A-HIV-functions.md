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
-   [Poisson regression](#poisson-regression)
    -   [MIpredict](#mipredict)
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
dplyr::filter(mdat, IIntID %in% ex_ids)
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
dplyr::filter(edat, IIntID %in% ex_ids)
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
dplyr::filter(rdat, IIntID %in% ex_ids)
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
set.seed(100500)
Args <- setArgs(Years=c(2008:2018), 
  Age=list(All=c(15, 45)),
  imputeMethod=imputeRandomPoint)
hiv <- getHIV()
rtdat <- getRTData(hiv)
idat <- getIncData(rtdat, bdat=getBirthDate(), Args)
idat
# A tibble: 82,934 x 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time   Age AgeCat  tscale
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl> <dbl> <fct>    <dbl>
 1     17      1 2011-08-06 2017-10-17 2012-07-20 2008-01-01 2009-01-01          0  2008   366    40 [40,45)  1.00 
 2     17      1 2011-08-06 2017-10-17 2012-07-20 2009-01-01 2010-01-01          0  2009   365    41 [40,45)  0.999
 3     17      1 2011-08-06 2017-10-17 2012-07-20 2010-01-01 2011-01-01          0  2010   365    42 [40,45)  0.999
 4     17      1 2011-08-06 2017-10-17 2012-07-20 2011-01-01 2012-01-01          0  2011   365    43 [40,45)  0.999
 5     17      1 2011-08-06 2017-10-17 2012-07-20 2012-01-01 2012-07-20          1  2012   201    44 [40,45)  0.550
 6     29      0 2013-03-22 NA         NA         2011-06-02 2012-01-01          0  2011   213    18 [15,20)  0.583
 7     29      0 2013-03-22 NA         NA         2012-01-01 2013-01-01          0  2012   366    19 [15,20)  1.00 
 8     29      0 2013-03-22 NA         NA         2013-01-01 2013-03-22          0  2013    80    19 [15,20)  0.219
 9     30      0 2011-05-21 NA         NA         2008-01-01 2009-01-01          0  2008   366    23 [20,25)  1.00 
10     30      0 2011-05-21 NA         NA         2009-01-01 2010-01-01          0  2009   365    24 [20,25)  0.999
# ... with 82,924 more rows
```

Behind the scenes, the `getIncData` calls some functions that you should
already be familiar with.

``` r
getIncData 
function (rtdat, bdat, Args, func = identity) 
{
    dat <- Args$imputeMethod(rtdat)
    edat <- splitAtSeroDate(dat)
    edat <- setData(edat, Args, time2 = "obs_end", birthdate = bdat)
    edat <- mutate(edat, tscale = Time/365.25)
    func(edat)
}
<bytecode: 0x0000000021c4b160>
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
1  2008        325 7846.188
2  2009        312 7430.675
3  2010        307 7196.465
4  2011        264 7004.203
5  2012        291 6660.282
6  2013        266 6752.378
7  2014        269 6784.728
8  2015        229 6672.942
9  2016        167 6035.083
10 2017        108 4900.008
11 2018         58 2221.155
```

And by age:

``` r
# Show age groups
levels(idat$AgeCat)
[1] "[15,20)" "[20,25)" "[25,30)" "[30,35)" "[35,40)" "[40,45)" "[45,50)"
idat_age <- AggByAge(idat)
idat_age
   AgeCat sero_event    pyears
1 [15,20)        516 17926.825
2 [20,25)        990 20770.053
3 [25,30)        616 12049.533
4 [30,35)        259  6683.713
5 [35,40)        103  5278.587
6 [40,45)         89  5560.772
7 [45,50)         23  1234.623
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
1 [15,20)        612 22704.096
2 [20,25)        983 18851.723
3 [25,30)        568 10731.340
4 [30,40)        331 11435.159
5 [40,50)        102  5781.136
```

The AggFunc factory
-------------------

Let’s say that you wanted to do multiple imputations on more than one
grouping variable, say by age category and sex. To do this we use the
function factory `AggFunc`, which is a wrapper around R’s `aggregate`
function. In this case, we can use R formula syntax to pass the grouping
variables as an argument to `AggFun` like so:

``` r
AggByAgeFem = AggFunc("AgeCat + Female")
idat_age3 = AggByAgeFem(idat2)
idat_age3
    AgeCat Female sero_event    pyears
1  [15,20)      0         75 10583.567
2  [20,25)      0        237  8146.201
3  [25,30)      0        169  4473.588
4  [30,40)      0        109  4019.491
5  [40,50)      0         28  1480.750
6  [15,20)      1        537 12120.528
7  [20,25)      1        746 10705.522
8  [25,30)      1        399  6257.752
9  [30,40)      1        222  7415.669
10 [40,50)      1         74  4300.386
```

So to recap. First, you create a new function by passing a right hand
side formula of grouping variables. For example, you could expand the
example above to `("AgeCat + Female + Year")`. Then your newly created
function takes an incidence dataset as an argument.

Crude incidence
---------------

We are ready to calculate the crude incidence with 95% confidence
intervals using the Poisson exact method, which is what the `ahri`
function `calcPoisExact` function does.

``` r
calcPoisExact(idat_yr, byVar="Year")
     sero_event   pyears  rate   lci   uci conf.level
2008        325 7846.188 4.142 3.704 4.618       0.95
2009        312 7430.675 4.199 3.746 4.692       0.95
2010        307 7196.465 4.266 3.802 4.771       0.95
2011        264 7004.203 3.769 3.328 4.252       0.95
2012        291 6660.282 4.369 3.882 4.901       0.95
2013        266 6752.378 3.939 3.480 4.442       0.95
2014        269 6784.728 3.965 3.505 4.468       0.95
2015        229 6672.942 3.432 3.002 3.906       0.95
2016        167 6035.083 2.767 2.363 3.220       0.95
2017        108 4900.008 2.204 1.808 2.661       0.95
2018         58 2221.155 2.611 1.983 3.376       0.95

calcPoisExact(idat_age2, byVar="AgeCat")
        sero_event    pyears  rate   lci   uci conf.level
[15,20)        612 22704.096 2.696 2.486 2.918       0.95
[20,25)        983 18851.723 5.214 4.893 5.551       0.95
[25,30)        568 10731.340 5.293 4.867 5.747       0.95
[30,40)        331 11435.159 2.895 2.591 3.224       0.95
[40,50)        102  5781.136 1.764 1.439 2.142       0.95
```

Poisson regression
==================

`calcPoisExact` is useful function but not very flexible. A better
approach is to obtain the incidence rates and confidence intervals using
Poisson regression. The below example shows how to calculate the crude
incidence rates using standard functions from R’s library.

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
  -3.184    -3.170    -3.154    -3.278    -3.131    -3.234    -3.228    -3.372    -3.587    -3.815    -3.645  

Degrees of Freedom: 82934 Total (i.e. Null);  82923 Residual
Null Deviance:      139300 
Residual Deviance: 22440    AIC: 27660
```

MIpredict
---------

The next step is to transform the linear predictors into incidence rates
per 100 person-years with 95% confidence intervals. We can use the
`ahri` function `MIpredict` for this purpose. The `MIpredict` function
is similar to R’s `glm.predict` function in that it takes an object and
a new data.frame to look for variables with which to predict. For the
crude annual incidence rate, the new dataframe includes the `Year` and
`tscale` variables.

``` r
# Make the new data.frame
yr_dat <- data.frame(Year=unique(idat$Year), tscale=1)

# Show the new data.frame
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

# Get incidence rates and CIs
MIpredict(mod, newdata=yr_dat)
          fit    se.fit      lci      uci
2008 4.142139 0.2297611 3.691816 4.592463
2009 4.198811 0.2377073 3.732913 4.664709
2010 4.265983 0.2434678 3.788795 4.743171
2011 3.769166 0.2319708 3.314511 4.223820
2012 4.369184 0.2561222 3.867194 4.871175
2013 3.939353 0.2415324 3.465958 4.412748
2014 3.964787 0.2417318 3.491001 4.438572
2015 3.431770 0.2267693 2.987310 3.876229
2016 2.767153 0.2141155 2.347495 3.186812
2017 2.204078 0.2120618 1.788444 2.619712
2018 2.611254 0.3427850 1.939408 3.283100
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
# Run the model
sformula <- "sero_event ~ - 1 + Year + Year:Age + offset(log(tscale))"
mod <- stats::glm(as.formula(sformula), data=idat, family=poisson)

# Make the new data.frame for predicting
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

# Get incidence rates and CIs
MIpredict(mod, newdata=age_dat)
          fit    se.fit      lci      uci
2008 4.145107 0.2303088 3.693710 4.596504
2009 3.941145 0.2391630 3.472394 4.409896
2010 4.261033 0.2438033 3.783188 4.738879
2011 3.679173 0.2322985 3.223876 4.134470
2012 4.367826 0.2572246 3.863675 4.871977
2013 3.946566 0.2427339 3.470816 4.422316
2014 3.937317 0.2418010 3.463395 4.411238
2015 3.421214 0.2268949 2.976508 3.865919
2016 2.764042 0.2144015 2.343823 3.184262
2017 2.176206 0.2139081 1.756954 2.595458
2018 2.603827 0.3450522 1.927537 3.280117
```

So from scratch, to calculate the HIV incidence rate for one imputed
dataset, you would do:

``` r
Args <- setArgs(Years=c(2008:2018), 
  Age=list(All=c(15, 45)), nSim=1,
  imputeMethod=imputeRandomPoint)
rtdat <- getRTData()
idat <- getIncData(rtdat, bdat=getBirthDate(), Args)
sformula <- "sero_event ~ - 1 + as.factor(Year) + as.factor(Year):Age + offset(log(tscale))"
mod <- stats::glm(as.formula(sformula), data=idat, family=poisson)
MIpredict(mod, newdata=getAgeYear(dat=setHIV(Args)))
          fit    se.fit      lci      uci
2008 3.873512 0.2229561 3.436526 4.310498
2009 3.606095 0.2264588 3.162244 4.049946
2010 4.217709 0.2423437 3.742724 4.692694
2011 4.011340 0.2437541 3.533590 4.489089
2012 4.148470 0.2514226 3.655691 4.641250
2013 3.811399 0.2382980 3.344344 4.278455
2014 3.778634 0.2365827 3.314941 4.242328
2015 3.332327 0.2242074 2.892888 3.771765
2016 2.841967 0.2168360 2.416976 3.266957
2017 2.596567 0.2316000 2.142640 3.050495
2018 2.564422 0.3423278 1.893472 3.235372
```

(This document was compiled with `ahri` version 1.2.0 )

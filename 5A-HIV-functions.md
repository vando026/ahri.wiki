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

# Preparing the HIV incidence data

## The getRTData function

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
```

    ## # A tibble: 28,610 x 6
    ##    IIntID Female obs_start  late_neg   early_pos  sero_event
    ##     <int>  <int> <date>     <date>     <date>          <dbl>
    ##  1     16      1 2009-06-02 2011-05-23 NA                  0
    ##  2     17      1 2004-02-09 2011-08-06 2017-10-17          1
    ##  3     19      1 2009-08-04 2014-08-06 NA                  0
    ##  4     22      1 2006-06-01 2015-07-15 NA                  0
    ##  5     28      0 2004-10-07 2006-10-06 NA                  0
    ##  6     29      0 2011-06-02 2013-03-22 NA                  0
    ##  7     30      0 2004-09-19 2011-05-21 NA                  0
    ##  8     34      1 2004-10-04 2018-08-08 NA                  0
    ##  9     36      0 2011-05-21 2013-03-23 NA                  0
    ## 10     45      0 2010-09-11 2011-09-06 NA                  0
    ## # … with 28,600 more rows

# Imputation

## Seroconversion date imputation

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
```

    ## # A tibble: 6 x 7
    ##   IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
    ##    <int>  <int> <date>     <date>     <date>          <dbl> <date>    
    ## 1     16      1 2009-06-02 2011-05-23 NA                  0 NA        
    ## 2     17      1 2004-02-09 2011-08-06 2017-10-17          1 2014-09-11
    ## 3     47      1 2004-03-25 2005-08-23 2016-11-24          1 2011-04-09
    ## 4    236      1 2003-07-02 2005-04-16 2005-08-29          1 2005-06-22
    ## 5    241      1 2003-07-02 2003-07-02 2005-04-14          1 2004-05-23
    ## 6    259      0 2010-07-30 2011-07-15 NA                  0 NA

The `imputeEndPoint` function imputes the seroconversion date at the
earliest HIV-positive test date, which is not recommended for incidence
rate estimation with the AHRI data.

``` r
edat <- imputeEndPoint(rtdat) 
dplyr::filter(edat, IIntID %in% ex_ids)
```

    ## # A tibble: 6 x 7
    ##   IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
    ##    <int>  <int> <date>     <date>     <date>          <dbl> <date>    
    ## 1     16      1 2009-06-02 2011-05-23 NA                  0 NA        
    ## 2     17      1 2004-02-09 2011-08-06 2017-10-17          1 2017-10-17
    ## 3     47      1 2004-03-25 2005-08-23 2016-11-24          1 2016-11-24
    ## 4    236      1 2003-07-02 2005-04-16 2005-08-29          1 2005-08-29
    ## 5    241      1 2003-07-02 2003-07-02 2005-04-14          1 2005-04-14
    ## 6    259      0 2010-07-30 2011-07-15 NA                  0 NA

The `imputeRandomPoint` imputes a single random seroconversion date
between the latest HIV-negative and earliest HIV-positive test dates.
The random date is drawn from a uniform distribution bound by these two
dates.

``` r
set.seed(1234)
rdat <- imputeMidPoint(rtdat)
dplyr::filter(rdat, IIntID %in% ex_ids)
```

    ## # A tibble: 6 x 7
    ##   IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
    ##    <int>  <int> <date>     <date>     <date>          <dbl> <date>    
    ## 1     16      1 2009-06-02 2011-05-23 NA                  0 NA        
    ## 2     17      1 2004-02-09 2011-08-06 2017-10-17          1 2014-09-11
    ## 3     47      1 2004-03-25 2005-08-23 2016-11-24          1 2011-04-09
    ## 4    236      1 2003-07-02 2005-04-16 2005-08-29          1 2005-06-22
    ## 5    241      1 2003-07-02 2003-07-02 2005-04-14          1 2004-05-23
    ## 6    259      0 2010-07-30 2011-07-15 NA                  0 NA

# Censoring and splitting the data

## The splitAtSeroDate function

We can use the `splitAtSeroDate` function to right censor the data at
the imputed or latest HIV-negative date, and create annual episodes for
each repeat-tester. So using the `rdat` (random-point) dataset from
above:

``` r
sdat <- splitAtSeroDate(rdat)
sdat
```

    ## # A tibble: 188,160 x 10
    ##    IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end   
    ##     <int>  <int> <date>     <date>     <date>     <date>     <date>    
    ##  1     16      1 2011-05-23 NA         NA         2009-06-02 2010-01-01
    ##  2     16      1 2011-05-23 NA         NA         2010-01-01 2011-01-01
    ##  3     16      1 2011-05-23 NA         NA         2011-01-01 2011-05-23
    ##  4     17      1 2011-08-06 2017-10-17 2014-09-11 2004-02-09 2005-01-01
    ##  5     17      1 2011-08-06 2017-10-17 2014-09-11 2005-01-01 2006-01-01
    ##  6     17      1 2011-08-06 2017-10-17 2014-09-11 2006-01-01 2007-01-01
    ##  7     17      1 2011-08-06 2017-10-17 2014-09-11 2007-01-01 2008-01-01
    ##  8     17      1 2011-08-06 2017-10-17 2014-09-11 2008-01-01 2009-01-01
    ##  9     17      1 2011-08-06 2017-10-17 2014-09-11 2009-01-01 2010-01-01
    ## 10     17      1 2011-08-06 2017-10-17 2014-09-11 2010-01-01 2011-01-01
    ## # … with 188,150 more rows, and 3 more variables: sero_event <dbl>,
    ## #   Year <int>, Time <dbl>

The data is now split into episodes for each repeat-tester, with a
`Time` variable thrown in for free. This variable gives the number of
exposure days in the respective episode, which is useful for computing
incidence later on.

## The splitAtEarlyPos function

We can also split the data into episodes using the earliest HIV-positive
date from the repeat-tester dataset.

``` r
ep_dat <- splitAtEarlyPos(rtdat)
ep_dat
```

    ## # A tibble: 196,555 x 9
    ##    IIntID Female late_neg   early_pos  obs_start  obs_end    sero_event  Year
    ##     <int>  <int> <date>     <date>     <date>     <date>          <dbl> <int>
    ##  1     16      1 2011-05-23 NA         2009-06-02 2010-01-01          0  2009
    ##  2     16      1 2011-05-23 NA         2010-01-01 2011-01-01          0  2010
    ##  3     16      1 2011-05-23 NA         2011-01-01 2011-05-23          0  2011
    ##  4     17      1 2011-08-06 2017-10-17 2004-02-09 2005-01-01          0  2004
    ##  5     17      1 2011-08-06 2017-10-17 2005-01-01 2006-01-01          0  2005
    ##  6     17      1 2011-08-06 2017-10-17 2006-01-01 2007-01-01          0  2006
    ##  7     17      1 2011-08-06 2017-10-17 2007-01-01 2008-01-01          0  2007
    ##  8     17      1 2011-08-06 2017-10-17 2008-01-01 2009-01-01          0  2008
    ##  9     17      1 2011-08-06 2017-10-17 2009-01-01 2010-01-01          0  2009
    ## 10     17      1 2011-08-06 2017-10-17 2010-01-01 2011-01-01          0  2010
    ## # … with 196,545 more rows, and 1 more variable: Time <dbl>

# Combining the functions

## The getIncData function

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
```

    ## # A tibble: 86,677 x 13
    ##    IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end   
    ##     <int>  <int> <date>     <date>     <date>     <date>     <date>    
    ##  1     17      1 2011-08-06 2017-10-17 2012-07-20 2008-01-01 2009-01-01
    ##  2     17      1 2011-08-06 2017-10-17 2012-07-20 2009-01-01 2010-01-01
    ##  3     17      1 2011-08-06 2017-10-17 2012-07-20 2010-01-01 2011-01-01
    ##  4     17      1 2011-08-06 2017-10-17 2012-07-20 2011-01-01 2012-01-01
    ##  5     17      1 2011-08-06 2017-10-17 2012-07-20 2012-01-01 2012-07-20
    ##  6     29      0 2013-03-22 NA         NA         2011-06-02 2012-01-01
    ##  7     29      0 2013-03-22 NA         NA         2012-01-01 2013-01-01
    ##  8     29      0 2013-03-22 NA         NA         2013-01-01 2013-03-22
    ##  9     30      0 2011-05-21 NA         NA         2008-01-01 2009-01-01
    ## 10     30      0 2011-05-21 NA         NA         2009-01-01 2010-01-01
    ## # … with 86,667 more rows, and 6 more variables: sero_event <dbl>,
    ## #   Year <int>, Time <dbl>, Age <dbl>, AgeCat <fct>, tscale <dbl>

Behind the scenes, the `getIncData` calls some functions that you should
already be familiar with.

``` r
getIncData 
```

    ## function (rtdat, bdat, Args, func = identity) 
    ## {
    ##     dat <- Args$imputeMethod(rtdat)
    ##     edat <- splitAtSeroDate(dat)
    ##     edat <- setData(edat, Args, time2 = "obs_end", birthdate = bdat)
    ##     edat <- mutate(edat, tscale = Time/365.25)
    ##     func(edat)
    ## }
    ## <bytecode: 0x7fc718a1a1a8>
    ## <environment: namespace:ahri>

It also creates a `tscale` variable that will be used later in the
calculation of the incidence using Poisson regression. In addition, you
can pass a custom function to the `func` argument in case you want to do
further data processing–for example, creating a function to restrict the
data to only circumcised men. This is useful for applying a function to
multiple dataset in the multiple imputation approach. On this point, we
also pass the birthdate dataset as an argument to create an age variable
for each episode, and therefore avoid having to generate the same
birthdate data at each iteration (and therefore speed up calculations).

# Calculating HIV incidence

## The AggBy functions

We are now ready to calculate the HIV incidence. The first task is to
aggregate the number of seroconversion events and person-time by either
year or age. We can do this with the `AggByYear` or `AggByAge`
functions. Starting by year:

``` r
idat_yr <- AggByYear(idat)
idat_yr
```

    ##    Year sero_event   pyears
    ## 1  2008        320 7924.137
    ## 2  2009        309 7550.940
    ## 3  2010        289 7342.322
    ## 4  2011        291 7172.140
    ## 5  2012        281 6832.309
    ## 6  2013        298 6956.285
    ## 7  2014        270 7020.060
    ## 8  2015        243 6972.257
    ## 9  2016        184 6509.588
    ## 10 2017        152 5700.608
    ## 11 2018         89 3901.528

And by age:

``` r
# Show age groups
levels(idat$AgeCat)
```

    ## [1] "[15,20)" "[20,25)" "[25,30)" "[30,35)" "[35,40)" "[40,45)" "[45,50)"

``` r
idat_age <- AggByAge(idat)
idat_age
```

    ##    AgeCat sero_event    pyears
    ## 1 [15,20)        546 18794.245
    ## 2 [20,25)       1007 22014.960
    ## 3 [25,30)        645 13009.128
    ## 4 [30,35)        295  7293.552
    ## 5 [35,40)        117  5577.629
    ## 6 [40,45)         94  5892.851
    ## 7 [45,50)         22  1299.808

Notice that the incidence is automatically calculated by age-groups,
which you would have set in the `setArgs` function. See also the
`setData` and `makeAgeVars` functions that I described previously. If
you want to calculate by different age groups, you could do:

``` r
idat2 <- makeAgeVars(idat, time2="obs_start", 
  age_cut= c(15, 20, 25, 30, 40, 50))
idat_age2 <- AggByAge(idat2)
idat_age2
```

    ##    AgeCat sero_event    pyears
    ## 1 [15,20)        645 23847.518
    ## 2 [20,25)        991 20028.057
    ## 3 [25,30)        615 11630.100
    ## 4 [30,40)        367 12264.151
    ## 5 [40,50)        108  6110.806

## The AggFunc factory

Let’s say that you wanted to do multiple imputations on more than one
grouping variable, say by age category and sex. To do this we use the
function factory `AggFunc`, which is a wrapper around R’s `aggregate`
function. In this case, we can use R formula syntax to pass the grouping
variables as an argument to `AggFun` like so:

``` r
AggByAgeFem = AggFunc("AgeCat + Female")
idat_age3 = AggByAgeFem(idat2)
idat_age3
```

    ##     AgeCat Female sero_event    pyears
    ## 1  [15,20)      0         79 11145.881
    ## 2  [20,25)      0        225  8778.198
    ## 3  [25,30)      0        189  4968.315
    ## 4  [30,40)      0        136  4355.261
    ## 5  [40,50)      0         29  1579.765
    ## 6  [15,20)      1        566 12701.637
    ## 7  [20,25)      1        766 11249.859
    ## 8  [25,30)      1        426  6661.785
    ## 9  [30,40)      1        231  7908.890
    ## 10 [40,50)      1         79  4531.042

So to recap. First, you create a new function by passing a right hand
side formula of grouping variables. For example, you could expand the
example above to `("AgeCat + Female + Year")`. Then your newly created
function takes an incidence dataset as an argument.

## Crude incidence

We are ready to calculate the crude incidence with 95% confidence
intervals using the Poisson exact method, which is what the `ahri`
function `calcPoisExact` function does.

``` r
calcPoisExact(idat_yr, byVar="Year")
```

    ##      sero_event   pyears  rate   lci   uci conf.level
    ## 2008        320 7924.137 4.038 3.608 4.506       0.95
    ## 2009        309 7550.940 4.092 3.649 4.575       0.95
    ## 2010        289 7342.322 3.936 3.495 4.417       0.95
    ## 2011        291 7172.140 4.057 3.605 4.551       0.95
    ## 2012        281 6832.309 4.113 3.646 4.623       0.95
    ## 2013        298 6956.285 4.284 3.811 4.799       0.95
    ## 2014        270 7020.060 3.846 3.401 4.333       0.95
    ## 2015        243 6972.257 3.485 3.061 3.952       0.95
    ## 2016        184 6509.588 2.827 2.433 3.266       0.95
    ## 2017        152 5700.608 2.666 2.259 3.126       0.95
    ## 2018         89 3901.528 2.281 1.832 2.807       0.95

``` r
calcPoisExact(idat_age2, byVar="AgeCat")
```

    ##         sero_event    pyears  rate   lci   uci conf.level
    ## [15,20)        645 23847.518 2.705 2.500 2.922       0.95
    ## [20,25)        991 20028.057 4.948 4.645 5.266       0.95
    ## [25,30)        615 11630.100 5.288 4.878 5.723       0.95
    ## [30,40)        367 12264.151 2.992 2.694 3.315       0.95
    ## [40,50)        108  6110.806 1.767 1.450 2.134       0.95

# Poisson regression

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
```

    ## 
    ## Call:  stats::glm(formula = as.formula(sformula), family = poisson, 
    ##     data = idat)
    ## 
    ## Coefficients:
    ## Year2008  Year2009  Year2010  Year2011  Year2012  Year2013  Year2014  
    ##   -3.209    -3.196    -3.235    -3.205    -3.191    -3.150    -3.258  
    ## Year2015  Year2016  Year2017  Year2018  
    ##   -3.357    -3.566    -3.624    -3.780  
    ## 
    ## Degrees of Freedom: 86677 Total (i.e. Null);  86666 Residual
    ## Null Deviance:       148200 
    ## Residual Deviance: 23790     AIC: 29260

## MIpredict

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
```

    ##    Year tscale
    ## 1  2008      1
    ## 2  2009      1
    ## 3  2010      1
    ## 4  2011      1
    ## 5  2012      1
    ## 6  2013      1
    ## 7  2014      1
    ## 8  2015      1
    ## 9  2016      1
    ## 10 2017      1
    ## 11 2018      1

``` r
# Get incidence rates and CIs
MIpredict(mod, newdata=yr_dat)
```

    ##           fit    se.fit      lci      uci
    ## 2008 4.038295 0.2257428 3.595847 4.480742
    ## 2009 4.092205 0.2327939 3.635938 4.548473
    ## 2010 3.936085 0.2315292 3.482296 4.389874
    ## 2011 4.057367 0.2378422 3.591204 4.523529
    ## 2012 4.112811 0.2453447 3.631945 4.593678
    ## 2013 4.283896 0.2481546 3.797522 4.770270
    ## 2014 3.846121 0.2340627 3.387366 4.304875
    ## 2015 3.485241 0.2235707 3.047051 3.923432
    ## 2016 2.826600 0.2083660 2.418210 3.234990
    ## 2017 2.666382 0.2162606 2.242519 3.090245
    ## 2018 2.281158 0.2417730 1.807291 2.755024

Please note that these incidence rate estimates are for a single dataset
with one seroconversion date imputed for each HIV-positive
repeat-tester. Ideally, we would want to generate multiple imputed
datasets (as discussed in Part 5B of this documentation.)

## Age-adjusted incidence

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
```

    ## # A tibble: 11 x 3
    ##    Year    Age tscale
    ##  * <fct> <dbl>  <dbl>
    ##  1 2008   24.9      1
    ##  2 2009   26.0      1
    ##  3 2010   25.6      1
    ##  4 2011   26.0      1
    ##  5 2012   25.5      1
    ##  6 2013   25.2      1
    ##  7 2014   25.8      1
    ##  8 2015   25.8      1
    ##  9 2016   25.8      1
    ## 10 2017   26.5      1
    ## 11 2018   26.4      1

``` r
# Get incidence rates and CIs
MIpredict(mod, newdata=age_dat)
```

    ##           fit    se.fit      lci      uci
    ## 2008 4.044596 0.2263101 3.601036 4.488156
    ## 2009 3.968450 0.2333435 3.511105 4.425795
    ## 2010 3.900072 0.2319754 3.445408 4.354735
    ## 2011 3.955152 0.2382062 3.488277 4.422028
    ## 2012 4.107974 0.2464516 3.624938 4.591010
    ## 2013 4.305162 0.2494366 3.816275 4.794049
    ## 2014 3.805491 0.2341609 3.346544 4.264438
    ## 2015 3.482609 0.2236359 3.044290 3.920927
    ## 2016 2.810398 0.2085341 2.401678 3.219117
    ## 2017 2.675781 0.2176075 2.249278 3.102284
    ## 2018 2.265970 0.2425233 1.790633 2.741306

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
```

    ##           fit    se.fit      lci      uci
    ## 2008 4.043770 0.2264107 3.600013 4.487526
    ## 2009 3.771894 0.2284265 3.324186 4.219602
    ## 2010 4.085411 0.2384677 3.618023 4.552799
    ## 2011 4.054823 0.2416461 3.581205 4.528440
    ## 2012 3.899374 0.2403630 3.428271 4.370476
    ## 2013 4.159520 0.2463131 3.676755 4.642285
    ## 2014 3.634359 0.2288953 3.185732 4.082985
    ## 2015 3.233967 0.2151161 2.812347 3.655587
    ## 2016 3.268132 0.2239671 2.829165 3.707100
    ## 2017 2.647871 0.2177116 2.221164 3.074578
    ## 2018 2.103571 0.2343208 1.644310 2.562831

(This document was compiled with `ahri` version 1.2.4 )

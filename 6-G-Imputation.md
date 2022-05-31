-   [Step 1](#step-1)
    -   [The readUniRegResults
        function](#the-readuniregresults-function)
-   [Step 2](#step-2)
    -   [The gImpute function](#the-gimpute-function)
    -   [The getGImpute function](#the-getgimpute-function)
    -   [Calculating incidence](#calculating-incidence)
    -   [Standard errors using Rubin’s
        rules](#standard-errors-using-rubins-rules)
-   [gImpute: Changing the time scale](#gimpute-changing-the-time-scale)
-   [gImpute and categorical
    variables](#gimpute-and-categorical-variables)

This documentation focuses on the G-imputation method for incidence rate
estimation. Briefly, G-imputation uses auxiliary data to infer the
timing of the HIV seroconversion date. This approach is an improvement
over single random-point imputation, which assumes that the
seroconversion date is uniformly distributed over the censored interval.
The G-imputation method is described in detail
[here](https://journals.sagepub.com/doi/full/10.1177/0962280219829892).

The G-imputation method has two steps. In step 1, a G-transformation
model is used to estimate the effects of covariates on the interval
censored infection times. The G-imputation model is described by Zeng et
al., which can be found
[here](https://academic.oup.com/biomet/article/103/2/253/1744298). A
baseline cumulative hazard function is also estimated. In step 2, a
unique cumulative distribution function is calculated for each
participant and infection times are multiply imputed conditional on the
paricipant’s covariate values.

The R library that implements the G-transformation model can be
downloaded from this
[website](http://dlin.web.unc.edu/software/intcens/).  
Download the `IntCens_0.2.tar.gz` file and then install it in `R` as
follows:

``` r
# download the tar.gz file to your downloads folder. Replace with your path.
install.packages("/home/alain/Downloads/IntCens_0.2.tar.gz", 
  repos = NULL, type = 'source')
```

# Step 1

The `ahri` library provides an example dataset called `gdat`, which I
load for this tutorial. The `gdat` dataset shows the test times and
covariate values for the participants. In this example, we will use the
following time-varying covariates: mean centered age (`Age0`),
mean-centered age-squared (`Age2`), and an ever circumcised variable
(`EverCircum`).

``` r
library(ahri)
library(dplyr)
library(IntCens)
data(gdat)
gdat
```

    ## # A tibble: 6,042 × 11
    ## # Groups:   IIntID [1,022]
    ##    IIntID  Year  Time sero_event obs_start  obs_end    late_neg   early_pos
    ##     <int> <int> <int>      <dbl> <date>     <date>     <date>     <date>   
    ##  1     28  2005    74          0 2005-10-19 2006-01-01 2006-10-06 NA       
    ##  2     28  2006   352          0 2006-01-01 2006-10-06 2006-10-06 NA       
    ##  3     29  2011   213          0 2011-06-02 2012-01-01 2013-03-22 NA       
    ##  4     29  2012   579          0 2012-01-01 2013-01-01 2013-03-22 NA       
    ##  5     29  2013   659          0 2013-01-01 2013-03-22 2013-03-22 NA       
    ##  6     30  2010   229          0 2010-05-17 2011-01-01 2011-05-21 NA       
    ##  7     30  2011   369          0 2011-01-01 2011-05-21 2011-05-21 NA       
    ##  8     36  2011   225          0 2011-05-21 2012-01-01 2013-03-23 NA       
    ##  9     36  2012   591          0 2012-01-01 2013-01-01 2013-03-23 NA       
    ## 10     36  2013   672          0 2013-01-01 2013-03-23 2013-03-23 NA       
    ## # … with 6,032 more rows, and 3 more variables: Age0 <dbl>, Age2 <dbl>,
    ## #   EverCircum <dbl>

We will pass the `gdat` dataset to the G-imputation model, which will
estimate the effects of the covariates on the interval censored
infection times. The `ahri` library provides a convenient wrapper around
the `unireg` executable, so that you can call it from the R console. The
wrapper is called `uniReg` and includes various argument options.

The `unireg` takes a .txt file as input, so we must convert `gdat` to
this format first. I write it to a folder on my home path (or whether
you want to write it to).

``` r
home <- file.path('/home/alain/Seafile/AHRI_Data')
write.table(gdat, file=file.path(home, "intcens/input_data.txt"),
  row.names=FALSE, quote=FALSE)
```

The code below shows how to run the G-imputation model. The `input`
argument is the path to the .txt file that we just wrote. The `output`
argument is a path to where the results will be written. The `model`
argument takes the `Time` and `sero_event` variables and covariates. We
also specify the `IIntID` variable for the `subject_id` argument. The
variables names `IIntID`, `Time`, and `sero_event` are needed for
integration with other `ahri` functions.

``` r
unireg(input = file.path(home, "intcens/input_data.txt"),
  output = file.path(home, "intcens/res_dat.txt"),
  model = "(Time, sero_event) = Age0 + Age2 + EverCircum",
  subject_id = "IIntID", convergence_threshold=0.01, r = 1.0)
```

    ## 
    ## Mon May 30 18:22:19 2022
    ## Done running unireg.
    ## Total Elapsed Time: 2.65800000000127 seconds
    ## Check output in: /home/alain/Seafile/AHRI_Data/intcens/res_dat.txt
    ## NULL

## The readUniRegResults function

As mentioned, `unireg` will produce a .txt output file with the name
given to the `outfile` argument. We can read this .txt file using the
`ahri` function `readUniRegResults`. The output file will include the
cumulative baseline hazard function (CHF), the covariance matrix, and
the coefficients estimates, as shown below.

``` r
ureg_res <- readUniRegResults(
  File=file.path(home, "intcens/res_dat.txt"))
# The CHF
ureg_res$sdat[1:10, ]
```

    ##    Time     Estimate
    ## 1   123 0.000000e+00
    ## 2   148 2.854275e-18
    ## 3   160 6.053202e-12
    ## 4   178 4.129545e-08
    ## 5   194 8.336065e-08
    ## 6   214 1.214390e-07
    ## 7   229 1.585801e-07
    ## 8   242 1.935939e-07
    ## 9   244 2.286314e-07
    ## 10  253 2.636784e-07

``` r
# The covariance matrix
ureg_res$cdat
```

    ##                     Age0          Age2    EverCircum
    ## Age0        0.0006382393 -3.144440e-05  9.235326e-04
    ## Age2       -0.0000314444  2.105786e-06 -4.150468e-05
    ## EverCircum  0.0009235326 -4.150468e-05  1.230113e-01

``` r
# The coefficient estimates
ureg_res$edat
```

    ##    Covariate     Estimate   Std_Error     Z-Stat      P-value
    ## 1       Age0  0.076858365 0.025263398  3.0422813 0.0023479234
    ## 2       Age2 -0.004908128 0.001451133 -3.3822741 0.0007188838
    ## 3 EverCircum  0.078147437 0.350729680  0.2228139 0.8236803728

From the output, we see that the coefficients, standard errors, z-score,
and p-values are provided. Note that the coefficients were estimated
with interval censored data, or in other words, without needing to
impute an infection event for each positive repeat-tester. If we were
only interested in estimating the effect of these covariates on the
interval censored infection times, then we would stop here. However, if
we wish to impute the infection times then an additional step is needed.

# Step 2

## The gImpute function

We wish to impute an infection times for each positive repeat-tester
conditional on his or her auxiliary data. For this purpose, we have
developed the `gImpute` function. `gImpute` takes as arguments the
`gdat` dataset and the `ureg_res` results from `readUniRegResults` (see
the above code). Let’s say we want to impute 50 infection times per
repeat-tester between 2005 and 2018. We can use our trusty `setArgs`
function to take care of this.

``` r
# Set the global arguments
Args <- setArgs(
  Years=c(2005:2018), nSim=50,
  Age=list(Mal=c(15, 54)))
```

Now we can run the `gImpute` function, which takes the `gdat` dataset
and the `ureg_res` results, along with the number of infections to
impute (`nSim`).

``` r
gdates <- gImpute(gdat, ureg_res, nSim=Args$nSim)
gdates[1:5, 1:10]
```

    ##   IIntID start_date obs_start late_neg early_pos   g1   g2   g3   g4   g5
    ## 1    456      13067     13067     2165      3063 2474 2475 3004 2999 2640
    ## 2   1267      16641     16641        0       347  324  335  335  325  335
    ## 3   1290      17110     17110        0       530  513  472  324  457  447
    ## 4   1356      12914     12914        0      2183  797 1090 1452  333 1803
    ## 5   1432      13312     13312        0      2725 1421 2475 2391 1947 1953

Note that the *i* th column of infection times are prefixed by the
letter `g` and represents the number of days since the `start_date`.
Thus the infection date is `start_date + gi`. For each participant, the
*gi* th value should be between `late_neg` and `early_pos`, which is the
censoring interval.

## The getGImpute function

Let’s use the imputed infections dates to calculate the annual incidence
of infection. To do this, we first need to merge the imputed infections
data with the repeat-tester data. For convenience, a repeat-testers
dataset (`rtdat`) is provided with this demonstration.

``` r
data(rtdat)
rtdat
```

    ## # A tibble: 1,022 × 6
    ##    IIntID Female obs_start  late_neg   early_pos sero_event
    ##     <int>  <int> <date>     <date>     <date>         <dbl>
    ##  1     28      0 2005-10-19 2006-10-06 NA                 0
    ##  2     29      0 2011-06-02 2013-03-22 NA                 0
    ##  3     30      0 2010-05-17 2011-05-21 NA                 0
    ##  4     36      0 2011-05-21 2013-03-23 NA                 0
    ##  5     45      0 2010-09-11 2011-09-06 NA                 0
    ##  6     56      0 2006-08-21 2007-10-10 NA                 0
    ##  7     86      0 2005-10-19 2012-04-21 NA                 0
    ##  8     97      0 2005-02-17 2007-09-18 NA                 0
    ##  9    150      0 2006-09-05 2010-07-28 NA                 0
    ## 10    163      0 2007-08-19 2008-11-18 NA                 0
    ## # … with 1,012 more rows

These are the same repeat-testers from the `gdat` dataset, but with one
repeat-tester per row and with the relevant test dates. Note, these test
dates are required and must be named this way for the following `ahri`
functions to work.

We want to merge in the *i* th column of imputed infections and create a
new dataset. The `getGImpute` function achieves this task, which takes
the repeat-testers (`rtdat`) dataset, imputed dates (`gdates`), and a
value for *i*. The code below shows how to add the 1st column of
`getGImpute` to `rtdat`. (Again, if you are using your own repeat-tester
dataset, it must contain the variables `IIntID`, `obs_start`, `late_neg`
and `early_pos`.)

``` r
# Combine rtdat with the 1st iteration
gdat_ex <- getGImpute(rtdat, gdates, 1)
gdat_ex[gdat_ex$sero_event==1, ]
```

    ## # A tibble: 93 × 7
    ##    IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
    ##     <dbl>  <int> <date>     <date>     <date>          <dbl> <date>    
    ##  1    456      0 2005-10-11 2011-09-16 2014-03-02          1 2012-07-20
    ##  2   1267      0 2015-07-25 2015-07-25 2016-07-07          1 2016-06-13
    ##  3   1290      0 2016-11-05 2016-11-05 2018-04-20          1 2018-04-02
    ##  4   1356      0 2005-05-11 2005-05-11 2011-05-04          1 2007-07-17
    ##  5   1432      0 2006-06-13 2006-06-13 2013-11-29          1 2010-05-04
    ##  6   1445      0 2005-04-20 2007-07-12 2009-03-22          1 2008-07-24
    ##  7   1566      0 2006-08-21 2010-02-03 2013-06-27          1 2011-12-23
    ##  8   1668      0 2005-11-22 2005-11-22 2008-06-24          1 2006-10-23
    ##  9   2113      0 2006-07-27 2009-03-26 2012-07-21          1 2009-10-30
    ## 10   2417      0 2005-03-02 2011-01-24 2013-04-20          1 2013-01-10
    ## # … with 83 more rows

For all imputed datasets, we then right censor at the imputed infection
times or at the latest-negative date if the repeat-tester did not
seroconvert during the observation period. The `ahri` function
`splitAtSeroDate` makes this easy to do.

``` r
gdat50 <- lapply(seq(Args$nSim), function(i)
  splitAtSeroDate(getGImpute(rtdat, gdates, i))) 
```

## Calculating incidence

We can now use the function described in earlier documentation to
aggregate the seroconversion events and person-years.

``` r
inc <- lapply(gdat50, AggByYear)
MIaggregate(inc)
```

    ##    Year sero_event    pyears
    ## 1  2005       0.54 174.01095
    ## 2  2006       5.72 381.17070
    ## 3  2007       9.22 447.86732
    ## 4  2008       7.80 481.98445
    ## 5  2009       9.00 458.69328
    ## 6  2010       7.66 442.73144
    ## 7  2011       6.88 426.20731
    ## 8  2012       8.92 382.93624
    ## 9  2013      12.00 368.64794
    ## 10 2014       8.42 358.28813
    ## 11 2015       4.90 352.24471
    ## 12 2016       4.90 287.91650
    ## 13 2017       4.76 210.11400
    ## 14 2018       2.28  92.03504

## Standard errors using Rubin’s rules

To estimate the standard errors, we need to account for the variation in
the point estimates and the variation across the simulations. Working
from the `gdat50` dataset, we can use the `MIpredict` function to get
the appropriate standard errors. First, we have to set the time
variables.

``` r
setTime <- function(dat) {
  dplyr::mutate(dat, Year = as.factor(Year), 
  tscale = as.numeric(Time/365.25))
}
gdat50 <- lapply(gdat50, setTime)
```

Then we can run Poisson regression models on each dataset.

``` r
mdat <- mitools::imputationList(gdat50)
sformula = "sero_event ~ -1 + Year + offset(log(tscale))"
mods <- with(mdat, glm(as.formula(sformula), family=poisson))
mres <- mitools::MIcombine(mods)
mres
```

    ## Multiple imputation results:
    ##       with(mdat, glm(as.formula(sformula), family = poisson))
    ##       MIcombine.default(mods)
    ##             results          se
    ## Year2005 -12.533577 353.6920765
    ## Year2006  -4.257674   0.5752864
    ## Year2007  -3.910214   0.4163858
    ## Year2008  -4.174595   0.4996492
    ## Year2009  -3.985319   0.4969338
    ## Year2010  -4.102799   0.5002132
    ## Year2011  -4.207079   0.5973840
    ## Year2012  -3.800642   0.4640438
    ## Year2013  -3.449120   0.3739352
    ## Year2014  -3.804682   0.5061096
    ## Year2015  -4.340163   0.6146205
    ## Year2016  -4.151657   0.6558662
    ## Year2017  -4.175013 131.0197005
    ## Year2018  -4.611381 104.2740403

The results show the estimates and standard errors in the untransformed
scale. To transform to a rate per 100 person-years, we have to make a
new predictor dataset.

``` r
pdat <- data.frame(Year = as.factor(Args$Years), 
  tscale=rep(1, length(Args$Years)))
pdat
```

    ##    Year tscale
    ## 1  2005      1
    ## 2  2006      1
    ## 3  2007      1
    ## 4  2008      1
    ## 5  2009      1
    ## 6  2010      1
    ## 7  2011      1
    ## 8  2012      1
    ## 9  2013      1
    ## 10 2014      1
    ## 11 2015      1
    ## 12 2016      1
    ## 13 2017      1
    ## 14 2018      1

which we can pass to `MIpredict`.

``` r
MIpredict(mods, newdata=pdat)
```

    ##               fit      se.fit           lci         uci
    ## 2005 0.0003603601   0.1274565   -0.24944981   0.2501705
    ## 2006 1.4155183351   0.8143284   -0.18053598   3.0115726
    ## 2007 2.0036208396   0.8342793    0.36846349   3.6387782
    ## 2008 1.5381425945   0.7685318    0.03184801   3.0444372
    ## 2009 1.8586514920   0.9236268    0.04837618   3.6689268
    ## 2010 1.6526358247   0.8266702    0.03239206   3.2728796
    ## 2011 1.4889796558   0.8894926   -0.25439387   3.2323532
    ## 2012 2.2356418517   1.0374358    0.20230499   4.2689787
    ## 2013 3.1773587228   1.1881264    0.84867385   5.5060436
    ## 2014 2.2266279019   1.1269177    0.01790986   4.4353459
    ## 2015 1.3034401167   0.8011210   -0.26672822   2.8736085
    ## 2016 1.5738317771   1.0322231   -0.44928823   3.5969518
    ## 2017 1.5374987543 201.4426263 -393.28279382 396.3577913
    ## 2018 0.9938082540 103.6284019 -202.11412730 204.1017438

Obviously, these estimates are nonsense because we selected only 1500
participants for this example (a small number of seroconversion events
and wide CIs as a result).

# gImpute: Changing the time scale

For large datasets and a time scale with many periods, the
G-transformation model (`unireg`) can be computationally intensive. We
can speed up performance by changing the time scale. The default setting
of `gImpute` is to impute an infection time in days. In our example,
there are many days between 2005 and 2018, therefore there are many
possible jump points in the cumulative baseline hazard function (\[2018
– 2005\] \* 365). One option is to change the time scale from days to
months (\[2018 – 2005\] \* 12), or any other period, such as weeks, etc.
This will reduce the number of jump points at the cost of precision. In
this case, we would infer the month in which the serocoversion occurs,
rather than the day. With respect to annual HIV incidence rate
estimation, the trade-off between speed and precision would be neglible,
since the aggregation is taking place at the year level. (However,
setting the time scale to a year or even half-yearly would defeat the
purpose of G-imputation for this particular application.)

Let’s transition to a month time scale using the following approach.
First, we construct a new `Time` variable for `gdat`.

``` r
# Convert to month
gdat_mnth <- group_by(gdat, IIntID) %>% dplyr::mutate(Time = round(Time/30.44))
select(gdat_mnth, IIntID, obs_start, obs_end, Time, Year, sero_event)
```

    ## # A tibble: 6,042 × 6
    ## # Groups:   IIntID [1,022]
    ##    IIntID obs_start  obs_end     Time  Year sero_event
    ##     <int> <date>     <date>     <dbl> <int>      <dbl>
    ##  1     28 2005-10-19 2006-01-01     2  2005          0
    ##  2     28 2006-01-01 2006-10-06    12  2006          0
    ##  3     29 2011-06-02 2012-01-01     7  2011          0
    ##  4     29 2012-01-01 2013-01-01    19  2012          0
    ##  5     29 2013-01-01 2013-03-22    22  2013          0
    ##  6     30 2010-05-17 2011-01-01     8  2010          0
    ##  7     30 2011-01-01 2011-05-21    12  2011          0
    ##  8     36 2011-05-21 2012-01-01     7  2011          0
    ##  9     36 2012-01-01 2013-01-01    19  2012          0
    ## 10     36 2013-01-01 2013-03-23    22  2013          0
    ## # … with 6,032 more rows

``` r
# Keep only what is needed
idat_mnth <- select(gdat_mnth, IIntID, Time, sero_event, Age0, Age2, EverCircum)
write.table(idat_mnth, file=file.path(home, "intcens/input_data_mnth.txt"),
  row.names=FALSE, quote=FALSE)
```

Now we can run the G-transformation model and get the results.

``` r
unireg(
  input = file.path(home, "intcens/input_data_mnth.txt"),
  output = file.path(home, "intcens/res_dat_mnth.txt"),
  model = "(Time, sero_event) = Age0 + Age2 + EverCircum",
  subject_id="IIntID", r = 1.0, convergence_threshold = 0.01)
```

    ## 
    ## Mon May 30 18:22:24 2022
    ## Done running unireg.
    ## Total Elapsed Time: 0.46100000000115 seconds
    ## Check output in: /home/alain/Seafile/AHRI_Data/intcens/res_dat_mnth.txt
    ## NULL

``` r
ureg_res_mnth <- readUniRegResults(
  File=file.path(home, "intcens/res_dat_mnth.txt"))
```

So far, we have made one change to the `Time` variable. We need to make
one last change in the `gImpute` function, where we give the `tscale`
argument its proper value, in this case, the scale for a month.

``` r
# Scale by month
gdates_mnth <- gImpute(gdat_mnth, ureg_res_mnth, nSim=Args$nSim, tscale=30.44)

gdat50_mnth <- lapply(seq(Args$nSim), function(i)
  splitAtSeroDate(getGImpute(rtdat, gdates_mnth, i))) 
gdat50_mnth <- lapply(gdat50_mnth, AggByYear)
MIaggregate(gdat50_mnth)
```

    ##    Year sero_event    pyears
    ## 1  2005       1.08 173.76832
    ## 2  2006       6.58 380.59921
    ## 3  2007       7.52 447.87055
    ## 4  2008       8.84 482.57177
    ## 5  2009       8.00 458.91181
    ## 6  2010       8.06 443.03748
    ## 7  2011       6.88 426.11707
    ## 8  2012      10.68 382.19368
    ## 9  2013      11.72 367.24386
    ## 10 2014       7.54 357.27190
    ## 11 2015       4.92 351.45895
    ## 12 2016       5.08 286.68890
    ## 13 2017       4.76 209.12016
    ## 14 2018       1.34  91.71532

For this example, we don’t see much improvement in time because the
datasets are small (I selected only the first 2000 participants with
around 6000 rows). The full AHRI dataset has 46,000 rows just for the
men. When using the day scale with the `unireg` function, my Windows PC
freezes and crashes. But when transitioning to a month scale, `unireg`
on my Windows PC completes within 30 seconds. Thus, changing to a time
scale that reduces the number of jump points should give you a large
speed advantage with little cost in precision (provided your time scale
is reasonable).

# gImpute and categorical variables

The `gImpute` function can only take continuous or dichotomous
variables. To accept variables with three or more levels you would have
to make dummy variables of each level. Let’s say you are interested in
Age as a categorical variable with three levels:
`[15, 25), [25, 40), [40, 54)`. You could make dummy variables as
follows:

``` r
gdat <- dplyr::mutate(gdat, 
  Age15_24 = as.numeric(Age %in% c(15:24)),
  Age25_39 = as.numeric(Age %in% c(25:39)),
  Age40_54 = as.numeric(Age %in% c(40:54)))
```

You then pass the dummy variables to the `uniReg` call:

``` r
unireg(
  input = file.path(home, "intcens/input_data.txt"),
  output = file.path(home, "intcens/res_dat.txt"),
  model = "(Time, sero_event) = Age15_24 + Age25_39 + Age40_54",
  subject_id = "IIntID", r = 1.0, convergence_threshold = 0.01)
```

These dummy variables should then be used in the datset that goes to
`gImpute`.

(This document was compiled with `ahri` version 1.4.3 )

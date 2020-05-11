-   [Multiple imputation](#multiple-imputation)
    -   [The MIdata function](#the-midata-function)
    -   [The AggBy and MIaggregate
        functions](#the-aggby-and-miaggregate-functions)
    -   [Age adjusted incidence](#age-adjusted-incidence)
    -   [Confidence intervals and the MIcombine
        function](#confidence-intervals-and-the-micombine-function)
-   [The MIpredict function](#the-mipredict-function)
-   [Putting it all together](#putting-it-all-together)
    -   [The getIncidence function](#the-getincidence-function)

Part B of this documentation focuses on several `ahri` functions for
multiple imputation and incidence rate estimation. Multiple imputation
is needed because of the interval censoring problem, as described here:
<https://academic.oup.com/ije/article/47/1/236/4079903>.

Interval censoring occurs because there is an average time of 3 years
between the latest HIV-negative and earliest HIV-positive test dates in
the AHRI surveillance system. This means that we don’t know the year in
which the seroconversion event occurs, leading to uncertainty about our
incidence rate estimates.

One approach to quantify this uncertainty is to impute a single
seroconversion date for each HIV-positive repeat-tester. The data is
then right censored, and incidence rate estimates are calculated. This
proceess is repeated *M* times (for m = 1,…M) to generate *M* datasets
and *M* estimates. Using Rubin’s rules, the average of the *M* estimates
is obtained with 95% confidence intervals.

Multiple imputation
===================

The MIdata function
-------------------

The `MIdata` function simplifies the process of imputing the
seroconversion date and generating multiple imputed datasets. It takes
the data generated from `getRTData` and arguments from `setArgs`. Below
is the code for `MIdata`, which calls some simpler functions that we
have already described.

``` r
MIdata
function(rtdat, Args, f=identity) {
  bdat=getBirthDate()
  parallel::mclapply(seq(Args$nSim),
    function(i) { 
      cat(i, "")
      getIncData(rtdat, bdat, Args, func=f)},
      mc.cores=Args$mcores)
}
<environment: namespace:ahri>
```

An important paramater in `setArgs` is `nSim`, which gives the number of
datasets to be generated. For this example, we select `nSim = 3`. In the
code above, you will notice that the `parallel` library is used if the
argument `mcores` to `setArgs` is greater than 1. Thus, if your system
has more than 1 core, multiple datasets can be generated in parallel,
which is more efficient. The function will print out a counter to let
you know how far along in the process it is.

``` r
# From scratch
Args <- setArgs(Year=c(2010:2018),
  Age=list(All=c(15, 35)),
  nSim=3, mcores=1)
hiv <- getHIV()
rtdat <- getRTData(hiv)
mdat <- MIdata(rtdat, Args)
1 2 3 
length(mdat)
[1] 3
```

We see that the `MIdata` generates three datasets as instructed. For
demonstration, I show the same repeat-testers from the three imputed
datasets.

``` r
ex_ids <- c(207, 268,  456, 500) 
lapply(mdat, function(x) x[x$IIntID %in% ex_ids, ])
[[1]]
# A tibble: 14 x 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time   Age AgeCat
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl> <dbl> <fct> 
 1    207      0 2018-08-10 NA         NA         2014-08-03 2015-01-01          0  2014   151    18 [15,2~
 2    207      0 2018-08-10 NA         NA         2015-01-01 2016-01-01          0  2015   365    19 [15,2~
 3    207      0 2018-08-10 NA         NA         2016-01-01 2017-01-01          0  2016   366    20 [20,2~
 4    207      0 2018-08-10 NA         NA         2017-01-01 2018-01-01          0  2017   365    21 [20,2~
 5    207      0 2018-08-10 NA         NA         2018-01-01 2018-08-10          0  2018   221    21 [20,2~
 6    268      1 2010-03-17 2013-02-28 2012-07-12 2010-01-01 2011-01-01          0  2010   365    19 [15,2~
 7    268      1 2010-03-17 2013-02-28 2012-07-12 2011-01-01 2012-01-01          0  2011   365    20 [20,2~
 8    268      1 2010-03-17 2013-02-28 2012-07-12 2012-01-01 2012-07-12          1  2012   193    20 [20,2~
 9    456      0 2011-09-16 2014-03-02 2012-10-08 2010-01-01 2011-01-01          0  2010   365    22 [20,2~
10    456      0 2011-09-16 2014-03-02 2012-10-08 2011-01-01 2012-01-01          0  2011   365    23 [20,2~
11    456      0 2011-09-16 2014-03-02 2012-10-08 2012-01-01 2012-10-08          1  2012   281    24 [20,2~
12    500      0 2017-08-12 NA         NA         2015-04-23 2016-01-01          0  2015   253    19 [15,2~
13    500      0 2017-08-12 NA         NA         2016-01-01 2017-01-01          0  2016   366    20 [20,2~
14    500      0 2017-08-12 NA         NA         2017-01-01 2017-08-12          0  2017   223    20 [20,2~
# ... with 1 more variable: tscale <dbl>

[[2]]
# A tibble: 14 x 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time   Age AgeCat
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl> <dbl> <fct> 
 1    207      0 2018-08-10 NA         NA         2014-08-03 2015-01-01          0  2014   151    18 [15,2~
 2    207      0 2018-08-10 NA         NA         2015-01-01 2016-01-01          0  2015   365    19 [15,2~
 3    207      0 2018-08-10 NA         NA         2016-01-01 2017-01-01          0  2016   366    20 [20,2~
 4    207      0 2018-08-10 NA         NA         2017-01-01 2018-01-01          0  2017   365    21 [20,2~
 5    207      0 2018-08-10 NA         NA         2018-01-01 2018-08-10          0  2018   221    21 [20,2~
 6    268      1 2010-03-17 2013-02-28 2012-03-14 2010-01-01 2011-01-01          0  2010   365    19 [15,2~
 7    268      1 2010-03-17 2013-02-28 2012-03-14 2011-01-01 2012-01-01          0  2011   365    20 [20,2~
 8    268      1 2010-03-17 2013-02-28 2012-03-14 2012-01-01 2012-03-14          1  2012    73    20 [20,2~
 9    456      0 2011-09-16 2014-03-02 2012-02-21 2010-01-01 2011-01-01          0  2010   365    22 [20,2~
10    456      0 2011-09-16 2014-03-02 2012-02-21 2011-01-01 2012-01-01          0  2011   365    23 [20,2~
11    456      0 2011-09-16 2014-03-02 2012-02-21 2012-01-01 2012-02-21          1  2012    51    23 [20,2~
12    500      0 2017-08-12 NA         NA         2015-04-23 2016-01-01          0  2015   253    19 [15,2~
13    500      0 2017-08-12 NA         NA         2016-01-01 2017-01-01          0  2016   366    20 [20,2~
14    500      0 2017-08-12 NA         NA         2017-01-01 2017-08-12          0  2017   223    20 [20,2~
# ... with 1 more variable: tscale <dbl>

[[3]]
# A tibble: 14 x 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end    sero_event  Year  Time   Age AgeCat
    <int>  <int> <date>     <date>     <date>     <date>     <date>          <dbl> <int> <dbl> <dbl> <fct> 
 1    207      0 2018-08-10 NA         NA         2014-08-03 2015-01-01          0  2014   151    18 [15,2~
 2    207      0 2018-08-10 NA         NA         2015-01-01 2016-01-01          0  2015   365    19 [15,2~
 3    207      0 2018-08-10 NA         NA         2016-01-01 2017-01-01          0  2016   366    20 [20,2~
 4    207      0 2018-08-10 NA         NA         2017-01-01 2018-01-01          0  2017   365    21 [20,2~
 5    207      0 2018-08-10 NA         NA         2018-01-01 2018-08-10          0  2018   221    21 [20,2~
 6    268      1 2010-03-17 2013-02-28 2012-11-12 2010-01-01 2011-01-01          0  2010   365    19 [15,2~
 7    268      1 2010-03-17 2013-02-28 2012-11-12 2011-01-01 2012-01-01          0  2011   365    20 [20,2~
 8    268      1 2010-03-17 2013-02-28 2012-11-12 2012-01-01 2012-11-12          1  2012   316    21 [20,2~
 9    456      0 2011-09-16 2014-03-02 2012-03-26 2010-01-01 2011-01-01          0  2010   365    22 [20,2~
10    456      0 2011-09-16 2014-03-02 2012-03-26 2011-01-01 2012-01-01          0  2011   365    23 [20,2~
11    456      0 2011-09-16 2014-03-02 2012-03-26 2012-01-01 2012-03-26          1  2012    85    23 [20,2~
12    500      0 2017-08-12 NA         NA         2015-04-23 2016-01-01          0  2015   253    19 [15,2~
13    500      0 2017-08-12 NA         NA         2016-01-01 2017-01-01          0  2016   366    20 [20,2~
14    500      0 2017-08-12 NA         NA         2017-01-01 2017-08-12          0  2017   223    20 [20,2~
# ... with 1 more variable: tscale <dbl>
```

`MIdata` also includes an argument `f` which takes a function, thus
improving its flexibility. For example, lets say that after creating
multiple imputed datasets I wanted to keep specific variables. I would
first create a function and then pass it as an argument to `f`.

``` r
keepVars <- function(dat) dplyr::select(dat, IIntID, obs_start, obs_end)
mdat1 <- MIdata(rtdat, Args, f=keepVars)
1 2 3 
# Only has these Vars
lapply(mdat1, function(x) x[x$IIntID %in% ex_ids, ])
[[1]]
# A tibble: 13 x 3
   IIntID obs_start  obs_end   
    <int> <date>     <date>    
 1    207 2014-08-03 2015-01-01
 2    207 2015-01-01 2016-01-01
 3    207 2016-01-01 2017-01-01
 4    207 2017-01-01 2018-01-01
 5    207 2018-01-01 2018-08-10
 6    268 2010-01-01 2011-01-01
 7    268 2011-01-01 2012-01-01
 8    268 2012-01-01 2012-12-18
 9    456 2010-01-01 2011-01-01
10    456 2011-01-01 2011-11-18
11    500 2015-04-23 2016-01-01
12    500 2016-01-01 2017-01-01
13    500 2017-01-01 2017-08-12

[[2]]
# A tibble: 12 x 3
   IIntID obs_start  obs_end   
    <int> <date>     <date>    
 1    207 2014-08-03 2015-01-01
 2    207 2015-01-01 2016-01-01
 3    207 2016-01-01 2017-01-01
 4    207 2017-01-01 2018-01-01
 5    207 2018-01-01 2018-08-10
 6    268 2010-01-01 2010-08-07
 7    456 2010-01-01 2011-01-01
 8    456 2011-01-01 2012-01-01
 9    456 2012-01-01 2012-02-08
10    500 2015-04-23 2016-01-01
11    500 2016-01-01 2017-01-01
12    500 2017-01-01 2017-08-12

[[3]]
# A tibble: 13 x 3
   IIntID obs_start  obs_end   
    <int> <date>     <date>    
 1    207 2014-08-03 2015-01-01
 2    207 2015-01-01 2016-01-01
 3    207 2016-01-01 2017-01-01
 4    207 2017-01-01 2018-01-01
 5    207 2018-01-01 2018-08-10
 6    268 2010-01-01 2010-05-08
 7    456 2010-01-01 2011-01-01
 8    456 2011-01-01 2012-01-01
 9    456 2012-01-01 2013-01-01
10    456 2013-01-01 2013-03-12
11    500 2015-04-23 2016-01-01
12    500 2016-01-01 2017-01-01
13    500 2017-01-01 2017-08-12
```

Again, this is useful for applying a single operation to mutiple
datasets.

The AggBy and MIaggregate functions
-----------------------------------

In Section 5A of this documentation we saw how to get aggregated
seroconversion events and person years by one or more grouping variables
for a single imputed dataset. We can extend this approach to multiply
imputed datsets. Let’s say we want to aggregate by age category and sex:

``` r
AggByAgeFem = AggFunc("AgeCat + Female")
inc3  <- lapply(mdat, AggByAgeFem)
inc3
[[1]]
    AgeCat Female sero_event    pyears
1  [15,20)      0         34 6489.0979
2  [20,25)      0        161 6894.2040
3  [25,30)      0        144 4022.4339
4  [30,35)      0         70 2204.9281
5  [35,40)      0          7  315.0691
6  [15,20)      1        326 7412.4983
7  [20,25)      1        596 8917.0650
8  [25,30)      1        342 5729.0322
9  [30,35)      1        143 3369.9274
10 [35,40)      1         20  560.4819

[[2]]
    AgeCat Female sero_event    pyears
1  [15,20)      0         40 6503.4661
2  [20,25)      0        165 6900.6270
3  [25,30)      0        151 4035.2526
4  [30,35)      0         70 2204.2464
5  [35,40)      0          5  314.6831
6  [15,20)      1        348 7420.1971
7  [20,25)      1        576 8888.6434
8  [25,30)      1        349 5804.0465
9  [30,35)      1        156 3350.5051
10 [35,40)      1         12  560.2601

[[3]]
    AgeCat Female sero_event    pyears
1  [15,20)      0         32 6498.4750
2  [20,25)      0        154 6882.9514
3  [25,30)      0        137 4015.8248
4  [30,35)      0         74 2219.0938
5  [35,40)      0          2  315.1020
6  [15,20)      1        330 7436.6598
7  [20,25)      1        564 8898.3162
8  [25,30)      1        360 5755.6578
9  [30,35)      1        153 3335.8713
10 [35,40)      1         16  555.1513
```

Above, we see the aggregated data for the three imputed datasets. We can
get the average seroconversion events and person years across the *M*
imputed datasets using `MIaggregate`.

``` r
MIaggregate(inc3)
    AgeCat Female sero_event    pyears
1  [15,20)      0  35.333333 6497.0130
2  [20,25)      0 160.000000 6892.5941
3  [25,30)      0 144.000000 4024.5038
4  [30,35)      0  71.333333 2209.4228
5  [35,40)      0   4.666667  314.9514
6  [15,20)      1 334.666667 7423.1184
7  [20,25)      1 578.666667 8901.3415
8  [25,30)      1 350.333333 5762.9122
9  [30,35)      1 150.666667 3352.1013
10 [35,40)      1  16.000000  558.6311
```

Age adjusted incidence
----------------------

The above example showed how to calculate crude incidence rates from
multiple imputed datasets. What if we wanted to calculate age-adjusted
incidence rates, for example for the *M* imputed datasets. We can use
Poisson regression and the R package `mitools` for this purpose.
`mitools` provides greater code flexibility and enables users to run
their own models, for purposes other than incidence rate estimation. In
this case, a useful function is `imputationList`, which collects the
imputed datasets in special list that can be used with a function. So
taking the multiple imputed datasets (`mdat`) from above.

``` r
mdat <- mitools::imputationList(mdat)
sformula = "sero_event ~ -1 + as.factor(Year) + Age + as.factor(Year):Age + offset(log(tscale))"
mods <- with(mdat, stats::glm(as.formula(sformula), family=poisson))
mods
[[1]]

Call:  stats::glm(formula = as.formula(sformula), family = poisson)

Coefficients:
    as.factor(Year)2010      as.factor(Year)2011      as.factor(Year)2012      as.factor(Year)2013  
             -3.1009568               -3.1600214               -3.3428190               -3.6438559  
    as.factor(Year)2014      as.factor(Year)2015      as.factor(Year)2016      as.factor(Year)2017  
             -4.0910277               -4.2517145               -4.2664509               -4.3027135  
    as.factor(Year)2018                      Age  as.factor(Year)2011:Age  as.factor(Year)2012:Age  
             -4.9706787                0.0002781                0.0004552                0.0155104  
as.factor(Year)2013:Age  as.factor(Year)2014:Age  as.factor(Year)2015:Age  as.factor(Year)2016:Age  
              0.0244234                0.0386114                0.0372972                0.0320628  
as.factor(Year)2017:Age  as.factor(Year)2018:Age  
              0.0342266                0.0498020  

Degrees of Freedom: 56425 Total (i.e. Null);  56407 Residual
Null Deviance:      92120 
Residual Deviance: 15720    AIC: 19440

[[2]]

Call:  stats::glm(formula = as.formula(sformula), family = poisson)

Coefficients:
    as.factor(Year)2010      as.factor(Year)2011      as.factor(Year)2012      as.factor(Year)2013  
              -2.959902                -3.194817                -2.949404                -3.273470  
    as.factor(Year)2014      as.factor(Year)2015      as.factor(Year)2016      as.factor(Year)2017  
              -4.114110                -4.615581                -4.204760                -4.283480  
    as.factor(Year)2018                      Age  as.factor(Year)2011:Age  as.factor(Year)2012:Age  
              -4.951284                -0.003850                 0.009994                 0.003217  
as.factor(Year)2013:Age  as.factor(Year)2014:Age  as.factor(Year)2015:Age  as.factor(Year)2016:Age  
               0.007810                 0.042170                 0.062017                 0.031891  
as.factor(Year)2017:Age  as.factor(Year)2018:Age  
               0.035182                 0.060872  

Degrees of Freedom: 56515 Total (i.e. Null);  56497 Residual
Null Deviance:      92240 
Residual Deviance: 15890    AIC: 19670

[[3]]

Call:  stats::glm(formula = as.formula(sformula), family = poisson)

Coefficients:
    as.factor(Year)2010      as.factor(Year)2011      as.factor(Year)2012      as.factor(Year)2013  
              -3.571706                -3.580212                -3.351949                -3.310450  
    as.factor(Year)2014      as.factor(Year)2015      as.factor(Year)2016      as.factor(Year)2017  
              -3.853423                -4.130594                -4.387721                -4.738754  
    as.factor(Year)2018                      Age  as.factor(Year)2011:Age  as.factor(Year)2012:Age  
              -4.129803                 0.023193                -0.009282                -0.013667  
as.factor(Year)2013:Age  as.factor(Year)2014:Age  as.factor(Year)2015:Age  as.factor(Year)2016:Age  
              -0.010314                 0.005301                 0.015099                 0.016087  
as.factor(Year)2017:Age  as.factor(Year)2018:Age  
               0.018380                 0.001397  

Degrees of Freedom: 56411 Total (i.e. Null);  56393 Residual
Null Deviance:      92040 
Residual Deviance: 15500    AIC: 19180

attr(,"call")
with(mdat, stats::glm(as.formula(sformula), family = poisson))
```

Confidence intervals and the MIcombine function
-----------------------------------------------

In the above code, the Poisson results for each imputed dataset was
obtained. How to combine them so that you can calculate the appropriate
model estimates and standard errors across all the imputed datasets? By
appropriate standard errors, I mean standard errors that account for
both the variation in the point estimates and the variation across the
*M* simulated datasets. We can use the `mitools` function `MIcombine`
for this. Please see the `mitools::MIcombine` for what methods is works
with (specifically the `coef` and `cvov` methods).

``` r
res <- mitools::MIcombine(mods)
res
Multiple imputation results:
      with(mdat, stats::glm(as.formula(sformula), family = poisson))
      MIcombine.default(mods)
                              results         se
as.factor(Year)2010     -3.2108549748 0.47193837
as.factor(Year)2011     -3.3116834157 0.40910972
as.factor(Year)2012     -3.2147240742 0.39947239
as.factor(Year)2013     -3.4092588230 0.37675411
as.factor(Year)2014     -4.0195202855 0.34358786
as.factor(Year)2015     -4.3326296319 0.42445489
as.factor(Year)2016     -4.2863109028 0.37139338
as.factor(Year)2017     -4.4416492806 0.50668067
as.factor(Year)2018     -4.6839216839 0.83627172
Age                      0.0065404973 0.02086708
as.factor(Year)2011:Age  0.0003888876 0.02107959
as.factor(Year)2012:Age  0.0016869585 0.02434509
as.factor(Year)2013:Age  0.0073064349 0.02653584
as.factor(Year)2014:Age  0.0286940955 0.02918884
as.factor(Year)2015:Age  0.0381377750 0.03224262
as.factor(Year)2016:Age  0.0266799982 0.02178416
as.factor(Year)2017:Age  0.0292626902 0.02336533
as.factor(Year)2018:Age  0.0373570371 0.04601417
```

To get the estimates and standard errors using Rubin’s rules, you can
pass the result to the `summary` function, as shown below:

``` r
summary(res)
Multiple imputation results:
      with(mdat, stats::glm(as.formula(sformula), family = poisson))
      MIcombine.default(mods)
                              results         se      (lower      upper) missInfo
as.factor(Year)2010     -3.2108549748 0.47193837 -4.40377477 -2.01793518     71 %
as.factor(Year)2011     -3.3116834157 0.40910972 -4.21569096 -2.40767588     52 %
as.factor(Year)2012     -3.2147240742 0.39947239 -4.10164617 -2.32780198     53 %
as.factor(Year)2013     -3.4092588230 0.37675411 -4.22264308 -2.59587457     47 %
as.factor(Year)2014     -4.0195202855 0.34358786 -4.71624564 -3.32279493     27 %
as.factor(Year)2015     -4.3326296319 0.42445489 -5.29289015 -3.37236912     56 %
as.factor(Year)2016     -4.2863109028 0.37139338 -5.01733176 -3.55529004      9 %
as.factor(Year)2017     -4.4416492806 0.50668067 -5.51127993 -3.37201863     41 %
as.factor(Year)2018     -4.6839216839 0.83627172 -6.53834842 -2.82949495     52 %
Age                      0.0065404973 0.02086708 -0.04801483  0.06109583     74 %
as.factor(Year)2011:Age  0.0003888876 0.02107959 -0.04296218  0.04373996     33 %
as.factor(Year)2012:Age  0.0016869585 0.02434509 -0.05379662  0.05717053     57 %
as.factor(Year)2013:Age  0.0073064349 0.02653584 -0.05731260  0.07192547     67 %
as.factor(Year)2014:Age  0.0286940955 0.02918884 -0.04742120  0.10480939     74 %
as.factor(Year)2015:Age  0.0381377750 0.03224262 -0.05131963  0.12759518     79 %
as.factor(Year)2016:Age  0.0266799982 0.02178416 -0.01751073  0.07087073     28 %
as.factor(Year)2017:Age  0.0292626902 0.02336533 -0.01788142  0.07640680     25 %
as.factor(Year)2018:Age  0.0373570371 0.04601417 -0.08065456  0.15536863     72 %
```

The `MIcombine` example is to show you how to use the `mitools` and
`ahri` functions to achieve your objectives.

The MIpredict function
======================

We can use the `ahri` function `MIpredict` to obtain the incidence rates
per 100 person years with confidence intervals using Rubin’s rules. The
`MIpredict` function is similar to R’s `glm.predict` function in that it
takes an object and a new data.frame to look for variables with which to
predict. Specifically for age-adjusted incidence by year, the `ahri`
library has a `getAgeYear` function to create this new dataset of
predictor variables:

``` r
age_dat <- getAgeYear(dat=setHIV(Args))
age_dat
# A tibble: 9 x 3
  Year    Age tscale
  <fct> <dbl>  <dbl>
1 2010   22.4      1
2 2011   22.7      1
3 2012   22.3      1
4 2013   22.0      1
5 2014   22.5      1
6 2015   22.6      1
7 2016   22.6      1
8 2017   23.2      1
9 2018   23.0      1
```

Now, we can give the `MIpredict` function model results and the new
data.frame.

``` r
MIpredict(object=mods, newdata=age_dat)
          fit    se.fit      lci      uci
2010 4.668726 0.3161799 4.049025 5.288427
2011 4.267170 0.5837908 3.122961 5.411379
2012 4.824966 0.6088139 3.631713 6.018219
2013 4.484360 0.5050434 3.494493 5.474227
2014 3.967936 0.2863721 3.406657 4.529215
2015 3.604116 0.3924440 2.834940 4.373292
2016 2.913126 0.2683837 2.387103 3.439148
2017 2.700598 0.5171246 1.687052 3.714144
2018 2.538720 0.5335900 1.492903 3.584537
```

Putting it all together
=======================

To calculate the age-adjusted annual incidence from scratch, we would
do:

``` r
Args <- setArgs(Year=c(2010:2018),
  Age=list(All=c(15, 35)),
  nSim=3, mcores=1)
rtdat <- getRTData()
mdat <- MIdata(rtdat, Args)
mdat <- mitools::imputationList(mdat)
sformula = "sero_event ~ -1 + as.factor(Year) + Age + as.factor(Year):Age + offset(log(tscale))"
mods <- with(mdat, stats::glm(as.formula(sformula), family=poisson))
age_dat <- getAgeYear(dat=setHIV(Args))
MIpredict(mods, age_dat)
```

The getIncidence function
-------------------------

I have described the individual functions used to estimate the incidence
rate using multiple imputation. `getIncidence` packages all of this work
into one function to get the annual age-adjusted HIV estimates and
confidence intervals.

``` r
getIncidence
function(
  Args=setArgs(), sformula="", aggFun=NULL, newdata=NULL) {
  if (Args$nSim < 2) stop('nSim in setArgs() must be > 1')
  rtdat <- getRTData()
  mdat <- MIdata(rtdat, Args)
  agg_inc <- lapply(mdat, aggFun)
  agg_inc <- MIaggregate(agg_inc)
  mdat <- mitools::imputationList(mdat)
  mods <- with(mdat, stats::glm(as.formula(sformula), family=poisson))
  pois_inc <- MIpredict(mods, newdata)
  list(agg=agg_inc, pois_inc=pois_inc)
}
<environment: namespace:ahri>
```

So usings previous paramters and datasets constructed above, I do:

``` r
Args <- setArgs(Years=c(2010:2018),
  Age=list(All=c(15, 40)), nSim=3)
getIncidence(Args, sformula, AggByYear, age_dat)
1 2 3 
$agg
  Year sero_event   pyears
1 2010  267.66667 6586.041
2 2011  277.33333 6398.815
3 2012  277.00000 6082.541
4 2013  279.33333 6202.719
5 2014  247.33333 6290.563
6 2015  210.00000 6216.941
7 2016  172.66667 5624.625
8 2017  117.66667 4545.866
9 2018   56.33333 2063.895

$pois_inc
          fit    se.fit      lci      uci
2010 4.215768 0.2922846 3.642901 4.788635
2011 4.402744 0.3520580 3.712723 5.092765
2012 4.716960 0.2982664 4.132369 5.301552
2013 4.543063 0.3138398 3.927948 5.158178
2014 3.891231 0.2933239 3.316326 4.466135
2015 3.281550 0.3046062 2.684533 3.878568
2016 2.954332 0.2646721 2.435585 3.473080
2017 2.507161 0.3428520 1.835184 3.179139
2018 2.655852 0.3972753 1.877206 3.434497
```

You could adapt the individual functions to make your own `getIncidence`
function using the example I have provided here.

(This document was compiled with `ahri` version 1.0.1 )

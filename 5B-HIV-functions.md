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

# Multiple imputation

## The MIdata function

The `MIdata` function simplifies the process of imputing the
seroconversion date and generating multiple imputed datasets. It takes
the data generated from `getRTData` and arguments from `setArgs`. Below
is the code for `MIdata`, which calls some simpler functions that we
have already described.

``` r
MIdata
function(rtdat, Args, f = identity,  bdat = NULL) {
  if (is.null(bdat)) bdat = getBirthDate()
  parallel::mclapply(seq(Args$nSim),
    function(i) { 
      cat(i, "")
      getIncData(rtdat, bdat, Args, func = f)},
      mc.cores = Args$mcores)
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
# A tibble: 14 × 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end   
    <int>  <int> <date>     <date>     <date>     <date>     <date>    
 1    207      0 2018-08-10 NA         NA         2014-08-03 2015-01-01
 2    207      0 2018-08-10 NA         NA         2015-01-01 2016-01-01
 3    207      0 2018-08-10 NA         NA         2016-01-01 2017-01-01
 4    207      0 2018-08-10 NA         NA         2017-01-01 2018-01-01
 5    207      0 2018-08-10 NA         NA         2018-01-01 2018-08-10
 6    268      1 2010-03-17 2013-02-28 2012-10-11 2010-01-01 2011-01-01
 7    268      1 2010-03-17 2013-02-28 2012-10-11 2011-01-01 2012-01-01
 8    268      1 2010-03-17 2013-02-28 2012-10-11 2012-01-01 2012-10-11
 9    456      0 2011-09-16 2014-03-02 2012-04-03 2010-01-01 2011-01-01
10    456      0 2011-09-16 2014-03-02 2012-04-03 2011-01-01 2012-01-01
11    456      0 2011-09-16 2014-03-02 2012-04-03 2012-01-01 2012-04-03
12    500      0 2017-08-12 NA         NA         2015-04-23 2016-01-01
13    500      0 2017-08-12 NA         NA         2016-01-01 2017-01-01
14    500      0 2017-08-12 NA         NA         2017-01-01 2017-08-12
# … with 6 more variables: sero_event <dbl>, Year <int>, Time <dbl>,
#   Age <dbl>, AgeCat <fct>, tscale <dbl>

[[2]]
# A tibble: 16 × 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end   
    <int>  <int> <date>     <date>     <date>     <date>     <date>    
 1    207      0 2018-08-10 NA         NA         2014-08-03 2015-01-01
 2    207      0 2018-08-10 NA         NA         2015-01-01 2016-01-01
 3    207      0 2018-08-10 NA         NA         2016-01-01 2017-01-01
 4    207      0 2018-08-10 NA         NA         2017-01-01 2018-01-01
 5    207      0 2018-08-10 NA         NA         2018-01-01 2018-08-10
 6    268      1 2010-03-17 2013-02-28 2013-01-13 2010-01-01 2011-01-01
 7    268      1 2010-03-17 2013-02-28 2013-01-13 2011-01-01 2012-01-01
 8    268      1 2010-03-17 2013-02-28 2013-01-13 2012-01-01 2013-01-01
 9    268      1 2010-03-17 2013-02-28 2013-01-13 2013-01-01 2013-01-13
10    456      0 2011-09-16 2014-03-02 2013-02-08 2010-01-01 2011-01-01
11    456      0 2011-09-16 2014-03-02 2013-02-08 2011-01-01 2012-01-01
12    456      0 2011-09-16 2014-03-02 2013-02-08 2012-01-01 2013-01-01
13    456      0 2011-09-16 2014-03-02 2013-02-08 2013-01-01 2013-02-08
14    500      0 2017-08-12 NA         NA         2015-04-23 2016-01-01
15    500      0 2017-08-12 NA         NA         2016-01-01 2017-01-01
16    500      0 2017-08-12 NA         NA         2017-01-01 2017-08-12
# … with 6 more variables: sero_event <dbl>, Year <int>, Time <dbl>,
#   Age <dbl>, AgeCat <fct>, tscale <dbl>

[[3]]
# A tibble: 13 × 13
   IIntID Female late_neg   early_pos  sero_date  obs_start  obs_end   
    <int>  <int> <date>     <date>     <date>     <date>     <date>    
 1    207      0 2018-08-10 NA         NA         2014-08-03 2015-01-01
 2    207      0 2018-08-10 NA         NA         2015-01-01 2016-01-01
 3    207      0 2018-08-10 NA         NA         2016-01-01 2017-01-01
 4    207      0 2018-08-10 NA         NA         2017-01-01 2018-01-01
 5    207      0 2018-08-10 NA         NA         2018-01-01 2018-08-10
 6    268      1 2010-03-17 2013-02-28 2011-10-31 2010-01-01 2011-01-01
 7    268      1 2010-03-17 2013-02-28 2011-10-31 2011-01-01 2011-10-31
 8    456      0 2011-09-16 2014-03-02 2012-01-12 2010-01-01 2011-01-01
 9    456      0 2011-09-16 2014-03-02 2012-01-12 2011-01-01 2012-01-01
10    456      0 2011-09-16 2014-03-02 2012-01-12 2012-01-01 2012-01-12
11    500      0 2017-08-12 NA         NA         2015-04-23 2016-01-01
12    500      0 2017-08-12 NA         NA         2016-01-01 2017-01-01
13    500      0 2017-08-12 NA         NA         2017-01-01 2017-08-12
# … with 6 more variables: sero_event <dbl>, Year <int>, Time <dbl>,
#   Age <dbl>, AgeCat <fct>, tscale <dbl>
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
# A tibble: 14 × 3
   IIntID obs_start  obs_end   
    <int> <date>     <date>    
 1    207 2014-08-03 2015-01-01
 2    207 2015-01-01 2016-01-01
 3    207 2016-01-01 2017-01-01
 4    207 2017-01-01 2018-01-01
 5    207 2018-01-01 2018-08-10
 6    268 2010-01-01 2011-01-01
 7    268 2011-01-01 2011-12-23
 8    456 2010-01-01 2011-01-01
 9    456 2011-01-01 2012-01-01
10    456 2012-01-01 2013-01-01
11    456 2013-01-01 2013-01-05
12    500 2015-04-23 2016-01-01
13    500 2016-01-01 2017-01-01
14    500 2017-01-01 2017-08-12

[[2]]
# A tibble: 15 × 3
   IIntID obs_start  obs_end   
    <int> <date>     <date>    
 1    207 2014-08-03 2015-01-01
 2    207 2015-01-01 2016-01-01
 3    207 2016-01-01 2017-01-01
 4    207 2017-01-01 2018-01-01
 5    207 2018-01-01 2018-08-10
 6    268 2010-01-01 2011-01-01
 7    268 2011-01-01 2012-01-01
 8    268 2012-01-01 2012-04-29
 9    456 2010-01-01 2011-01-01
10    456 2011-01-01 2012-01-01
11    456 2012-01-01 2013-01-01
12    456 2013-01-01 2013-12-11
13    500 2015-04-23 2016-01-01
14    500 2016-01-01 2017-01-01
15    500 2017-01-01 2017-08-12

[[3]]
# A tibble: 12 × 3
   IIntID obs_start  obs_end   
    <int> <date>     <date>    
 1    207 2014-08-03 2015-01-01
 2    207 2015-01-01 2016-01-01
 3    207 2016-01-01 2017-01-01
 4    207 2017-01-01 2018-01-01
 5    207 2018-01-01 2018-08-10
 6    268 2010-01-01 2010-09-01
 7    456 2010-01-01 2011-01-01
 8    456 2011-01-01 2012-01-01
 9    456 2012-01-01 2012-05-07
10    500 2015-04-23 2016-01-01
11    500 2016-01-01 2017-01-01
12    500 2017-01-01 2017-08-12
```

Again, this is useful for applying a single operation to mutiple
datasets.

## The AggBy and MIaggregate functions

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
1    [15,20)      0         35 6887.5483
2    [20,25)      0        165 7505.5140
3    [25,30)      0        158 4451.7563
4    [30,35)      0         79 2480.6571
5    [35,40)      0          9  340.2847
6    [40,45)      0         NA        NA
7    [45,50)      0         NA        NA
8    [50,55)      0         NA        NA
9    [55,60)      0         NA        NA
10   [60,65)      0         NA        NA
11   [65,70)      0         NA        NA
12   [70,75)      0         NA        NA
13   [75,80)      0         NA        NA
14   [80,85)      0         NA        NA
15   [85,90)      0         NA        NA
16   [90,95)      0         NA        NA
17  [95,100)      0         NA        NA
18 [100,105)      0         NA        NA
19   [15,20)      1        374 7848.9117
20   [20,25)      1        573 9381.3196
21   [25,30)      1        342 6168.2957
22   [30,35)      1        169 3652.5147
23   [35,40)      1         10  607.8522
24   [40,45)      1         NA        NA
25   [45,50)      1         NA        NA
26   [50,55)      1         NA        NA
27   [55,60)      1         NA        NA
28   [60,65)      1         NA        NA
29   [65,70)      1         NA        NA
30   [70,75)      1         NA        NA
31   [75,80)      1         NA        NA
32   [80,85)      1         NA        NA
33   [85,90)      1         NA        NA
34   [90,95)      1         NA        NA
35  [95,100)      1         NA        NA
36 [100,105)      1         NA        NA

[[2]]
      AgeCat Female sero_event    pyears
1    [15,20)      0         34 6895.8631
2    [20,25)      0        170 7496.1013
3    [25,30)      0        139 4433.0157
4    [30,35)      0         85 2483.2991
5    [35,40)      0         13  341.4155
6    [40,45)      0         NA        NA
7    [45,50)      0         NA        NA
8    [50,55)      0         NA        NA
9    [55,60)      0         NA        NA
10   [60,65)      0         NA        NA
11   [65,70)      0         NA        NA
12   [70,75)      0         NA        NA
13   [75,80)      0         NA        NA
14   [80,85)      0         NA        NA
15   [85,90)      0         NA        NA
16   [90,95)      0         NA        NA
17  [95,100)      0         NA        NA
18 [100,105)      0         NA        NA
19   [15,20)      1        363 7842.5243
20   [20,25)      1        580 9427.1814
21   [25,30)      1        366 6209.6181
22   [30,35)      1        169 3658.2533
23   [35,40)      1         16  604.2710
24   [40,45)      1         NA        NA
25   [45,50)      1         NA        NA
26   [50,55)      1         NA        NA
27   [55,60)      1         NA        NA
28   [60,65)      1         NA        NA
29   [65,70)      1         NA        NA
30   [70,75)      1         NA        NA
31   [75,80)      1         NA        NA
32   [80,85)      1         NA        NA
33   [85,90)      1         NA        NA
34   [90,95)      1         NA        NA
35  [95,100)      1         NA        NA
36 [100,105)      1         NA        NA

[[3]]
      AgeCat Female sero_event    pyears
1    [15,20)      0         39 6892.9227
2    [20,25)      0        159 7466.7871
3    [25,30)      0        150 4466.1355
4    [30,35)      0         81 2465.4538
5    [35,40)      0          7  337.1088
6    [40,45)      0         NA        NA
7    [45,50)      0         NA        NA
8    [50,55)      0         NA        NA
9    [55,60)      0         NA        NA
10   [60,65)      0         NA        NA
11   [65,70)      0         NA        NA
12   [70,75)      0         NA        NA
13   [75,80)      0         NA        NA
14   [80,85)      0         NA        NA
15   [85,90)      0         NA        NA
16   [90,95)      0         NA        NA
17  [95,100)      0         NA        NA
18 [100,105)      0         NA        NA
19   [15,20)      1        366 7843.3210
20   [20,25)      1        577 9421.8042
21   [25,30)      1        370 6199.8275
22   [30,35)      1        165 3658.1711
23   [35,40)      1          7  609.2266
24   [40,45)      1         NA        NA
25   [45,50)      1         NA        NA
26   [50,55)      1         NA        NA
27   [55,60)      1         NA        NA
28   [60,65)      1         NA        NA
29   [65,70)      1         NA        NA
30   [70,75)      1         NA        NA
31   [75,80)      1         NA        NA
32   [80,85)      1         NA        NA
33   [85,90)      1         NA        NA
34   [90,95)      1         NA        NA
35  [95,100)      1         NA        NA
36 [100,105)      1         NA        NA
```

Above, we see the aggregated data for the three imputed datasets. We can
get the average seroconversion events and person years across the *M*
imputed datasets using `MIaggregate`.

``` r
MIaggregate(inc3)
      AgeCat Female sero_event    pyears
1    [15,20)      0  36.000000 6892.1113
2    [20,25)      0 164.666667 7489.4675
3    [25,30)      0 149.000000 4450.3025
4    [30,35)      0  81.666667 2476.4700
5    [35,40)      0   9.666667  339.6030
6    [40,45)      0        NaN       NaN
7    [45,50)      0        NaN       NaN
8    [50,55)      0        NaN       NaN
9    [55,60)      0        NaN       NaN
10   [60,65)      0        NaN       NaN
11   [65,70)      0        NaN       NaN
12   [70,75)      0        NaN       NaN
13   [75,80)      0        NaN       NaN
14   [80,85)      0        NaN       NaN
15   [85,90)      0        NaN       NaN
16   [90,95)      0        NaN       NaN
17  [95,100)      0        NaN       NaN
18 [100,105)      0        NaN       NaN
19   [15,20)      1 367.666667 7844.9190
20   [20,25)      1 576.666667 9410.1018
21   [25,30)      1 359.333333 6192.5804
22   [30,35)      1 167.666667 3656.3130
23   [35,40)      1  11.000000  607.1166
24   [40,45)      1        NaN       NaN
25   [45,50)      1        NaN       NaN
26   [50,55)      1        NaN       NaN
27   [55,60)      1        NaN       NaN
28   [60,65)      1        NaN       NaN
29   [65,70)      1        NaN       NaN
30   [70,75)      1        NaN       NaN
31   [75,80)      1        NaN       NaN
32   [80,85)      1        NaN       NaN
33   [85,90)      1        NaN       NaN
34   [90,95)      1        NaN       NaN
35  [95,100)      1        NaN       NaN
36 [100,105)      1        NaN       NaN
```

## Age adjusted incidence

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
    as.factor(Year)2010      as.factor(Year)2011      as.factor(Year)2012  
              -3.213882                -3.003866                -2.980325  
    as.factor(Year)2013      as.factor(Year)2014      as.factor(Year)2015  
              -3.636653                -3.993986                -4.460709  
    as.factor(Year)2016      as.factor(Year)2017      as.factor(Year)2018  
              -4.109822                -4.421473                -4.645128  
                    Age  as.factor(Year)2011:Age  as.factor(Year)2012:Age  
               0.003986                -0.004835                -0.014819  
as.factor(Year)2013:Age  as.factor(Year)2014:Age  as.factor(Year)2015:Age  
               0.021100                 0.030656                 0.041184  
as.factor(Year)2016:Age  as.factor(Year)2017:Age  as.factor(Year)2018:Age  
               0.022049                 0.033238                 0.039919  

Degrees of Freedom: 59333 Total (i.e. Null);  59315 Residual
Null Deviance:      98940 
Residual Deviance: 16440    AIC: 20310

[[2]]

Call:  stats::glm(formula = as.formula(sformula), family = poisson)

Coefficients:
    as.factor(Year)2010      as.factor(Year)2011      as.factor(Year)2012  
              -3.281337                -3.404318                -3.572748  
    as.factor(Year)2013      as.factor(Year)2014      as.factor(Year)2015  
              -3.510956                -3.706785                -4.228337  
    as.factor(Year)2016      as.factor(Year)2017      as.factor(Year)2018  
              -4.429019                -4.583851                -4.323609  
                    Age  as.factor(Year)2011:Age  as.factor(Year)2012:Age  
               0.007118                 0.005872                 0.010175  
as.factor(Year)2013:Age  as.factor(Year)2014:Age  as.factor(Year)2015:Age  
               0.011791                 0.018744                 0.032202  
as.factor(Year)2016:Age  as.factor(Year)2017:Age  as.factor(Year)2018:Age  
               0.031561                 0.037131                 0.019291  

Degrees of Freedom: 59424 Total (i.e. Null);  59406 Residual
Null Deviance:      99070 
Residual Deviance: 16590    AIC: 20490

[[3]]

Call:  stats::glm(formula = as.formula(sformula), family = poisson)

Coefficients:
    as.factor(Year)2010      as.factor(Year)2011      as.factor(Year)2012  
              -3.291537                -2.919895                -3.162743  
    as.factor(Year)2013      as.factor(Year)2014      as.factor(Year)2015  
              -3.521215                -3.882824                -4.120583  
    as.factor(Year)2016      as.factor(Year)2017      as.factor(Year)2018  
              -4.589795                -4.604537                -4.181896  
                    Age  as.factor(Year)2011:Age  as.factor(Year)2012:Age  
               0.005979                -0.012317                -0.006720  
as.factor(Year)2013:Age  as.factor(Year)2014:Age  as.factor(Year)2015:Age  
               0.012599                 0.026881                 0.026646  
as.factor(Year)2016:Age  as.factor(Year)2017:Age  as.factor(Year)2018:Age  
               0.038777                 0.039740                 0.018989  

Degrees of Freedom: 59364 Total (i.e. Null);  59346 Residual
Null Deviance:      98960 
Residual Deviance: 16450    AIC: 20330

attr(,"call")
with(mdat, stats::glm(as.formula(sformula), family = poisson))
```

## Confidence intervals and the MIcombine function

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
as.factor(Year)2010     -3.262252094 0.30675452
as.factor(Year)2011     -3.109359431 0.41841357
as.factor(Year)2012     -3.238605197 0.47599514
as.factor(Year)2013     -3.556274751 0.29880742
as.factor(Year)2014     -3.861198436 0.33279571
as.factor(Year)2015     -4.269876145 0.37264898
as.factor(Year)2016     -4.376212251 0.44649694
as.factor(Year)2017     -4.536620132 0.38769135
as.factor(Year)2018     -4.383544577 0.54119296
Age                      0.005694538 0.01289716
as.factor(Year)2011:Age -0.003759885 0.02067761
as.factor(Year)2012:Age -0.003788105 0.02368941
as.factor(Year)2013:Age  0.015163641 0.01840071
as.factor(Year)2014:Age  0.025427152 0.01867841
as.factor(Year)2015:Age  0.033343906 0.01984821
as.factor(Year)2016:Age  0.030795415 0.02127080
as.factor(Year)2017:Age  0.036703145 0.01988398
as.factor(Year)2018:Age  0.026066455 0.02660520
```

To get the estimates and standard errors using Rubin’s rules, you can
pass the result to the `summary` function, as shown below:

``` r
summary(res)
Multiple imputation results:
      with(mdat, stats::glm(as.formula(sformula), family = poisson))
      MIcombine.default(mods)
                             results         se       (lower      upper)
as.factor(Year)2010     -3.262252094 0.30675452 -3.863711661 -2.66079253
as.factor(Year)2011     -3.109359431 0.41841357 -4.081308632 -2.13741023
as.factor(Year)2012     -3.238605197 0.47599514 -4.370391545 -2.10681885
as.factor(Year)2013     -3.556274751 0.29880742 -4.143808377 -2.96874112
as.factor(Year)2014     -3.861198436 0.33279571 -4.539610517 -3.18278636
as.factor(Year)2015     -4.269876145 0.37264898 -5.039392944 -3.50035935
as.factor(Year)2016     -4.376212251 0.44649694 -5.344325600 -3.40809890
as.factor(Year)2017     -4.536620132 0.38769135 -5.300154427 -3.77308584
as.factor(Year)2018     -4.383544577 0.54119296 -5.488193075 -3.27889608
Age                      0.005694538 0.01289716 -0.019589641  0.03097872
as.factor(Year)2011:Age -0.003759885 0.02067761 -0.046022767  0.03850300
as.factor(Year)2012:Age -0.003788105 0.02368941 -0.054812950  0.04723674
as.factor(Year)2013:Age  0.015163641 0.01840071 -0.021142070  0.05146935
as.factor(Year)2014:Age  0.025427152 0.01867841 -0.011631588  0.06248589
as.factor(Year)2015:Age  0.033343906 0.01984821 -0.006354748  0.07304256
as.factor(Year)2016:Age  0.030795415 0.02127080 -0.012008825  0.07359966
as.factor(Year)2017:Age  0.036703145 0.01988398 -0.002299503  0.07570579
as.factor(Year)2018:Age  0.026066455 0.02660520 -0.028503833  0.08063674
                        missInfo
as.factor(Year)2010          3 %
as.factor(Year)2011         60 %
as.factor(Year)2012         64 %
as.factor(Year)2013          8 %
as.factor(Year)2014         30 %
as.factor(Year)2015         34 %
as.factor(Year)2016         48 %
as.factor(Year)2017         10 %
as.factor(Year)2018         30 %
Age                          2 %
as.factor(Year)2011:Age     31 %
as.factor(Year)2012:Age     46 %
as.factor(Year)2013:Age     11 %
as.factor(Year)2014:Age     16 %
as.factor(Year)2015:Age     21 %
as.factor(Year)2016:Age     24 %
as.factor(Year)2017:Age      4 %
as.factor(Year)2018:Age     32 %
```

The `MIcombine` example is to show you how to use the `mitools` and
`ahri` functions to achieve your objectives.

# The MIpredict function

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
# A tibble: 9 × 3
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
2010 4.351357 0.2886171 3.785678 4.917036
2011 4.663445 0.3644392 3.949158 5.377733
2012 4.092049 0.2952542 3.513362 4.670737
2013 4.516318 0.2983284 3.931605 5.101031
2014 4.238194 0.3578713 3.536779 4.939609
2015 3.377547 0.3123981 2.765258 3.989836
2016 2.866334 0.2496134 2.377101 3.355567
2017 2.861399 0.2459795 2.379288 3.343510
2018 2.592906 0.3294507 1.947195 3.238618
```

# Putting it all together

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

## The getIncidence function

I have described the individual functions used to estimate the incidence
rate using multiple imputation. `getIncidence` packages all of this work
into one function to get the annual age-adjusted HIV estimates and
confidence intervals.

``` r
getIncidence
function(
  Args=setArgs(), sformula="", aggFun=NULL, newdata=NULL) {
  if (Args$nSim < 2) stop('nSim in setArgs() must be > 1')
  if (sformula == "")
    sformula = "sero_event ~ -1 + as.factor(Year) + Age + as.factor(Year):Age + offset(log(tscale))"
  if (is.null(aggFun)) aggFun = AggByYear
  if (is.null(newdata)) newdata <- getAgeYear(dat=setHIV(Args))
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
sformula = "sero_event ~ -1 + as.factor(Year) + Age + as.factor(Year):Age + offset(log(tscale))"
age_dat <- getAgeYear(dat=setHIV(Args))
getIncidence(Args, sformula, AggByYear, age_dat)
1 2 3 
$agg
  Year sero_event   pyears
1 2010  286.00000 6678.646
2 2011  281.00000 6519.066
3 2012  278.00000 6228.504
4 2013  269.00000 6389.280
5 2014  279.33333 6498.068
6 2015  220.00000 6479.091
7 2016  175.00000 6055.611
8 2017  146.00000 5289.440
9 2018   93.33333 3614.166

$pois_inc
          fit    se.fit      lci      uci
2010 4.262105 0.2858234 3.701901 4.822308
2011 4.276835 0.4582335 3.378714 5.174957
2012 4.482917 0.5123260 3.478776 5.487057
2013 4.239078 0.2816109 3.687131 4.791026
2014 4.279680 0.3227636 3.647075 4.912285
2015 3.373517 0.3309681 2.724832 4.022203
2016 2.859149 0.2256513 2.416881 3.301418
2017 2.763760 0.2341438 2.304847 3.222674
2018 2.580920 0.3102725 1.972797 3.189043
```

You could adapt the individual functions to make your own `getIncidence`
function using the example I have provided here.

(This document was compiled with `ahri` version 1.4.3 )

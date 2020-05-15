-   [Step 1](#step-1)
    -   [The unireg function](#the-unireg-function)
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
The G-imputation method is described in detail here:
<a href="https://journals.sagepub.com/doi/full/10.1177/0962280219829892" class="uri">https://journals.sagepub.com/doi/full/10.1177/0962280219829892</a>

The G-imputation method has two steps. In step 1, a G-transformation
model is used to estimate the effects of covariates on the interval
censored infection times. A baseline cumulative hazard function is also
estimated. In step 2, a unique cumulative distribution function is
calculated for each participant and infection times are multiply imputed
conditional on the paricipant’s covariate values.

Step 1
======

The unireg function
-------------------

The first step of G-imputation leverages a semi-parametric
G-transformation model described by Zeng et al., which can be found
here:
<a href="https://academic.oup.com/biomet/article/103/2/253/1744298" class="uri">https://academic.oup.com/biomet/article/103/2/253/1744298</a>.
Additional information can be found on their website:
<a href="http://dlin.web.unc.edu/software/intcens/" class="uri">http://dlin.web.unc.edu/software/intcens/</a>,
which includes the `unireg` executable to run the G-transformation
model, along with the documentation.

The `unireg` executable ships with the `ahri` package and can be found
on your system using:

``` r
system.file("unireg", "unireg.exe", package = "ahri")
```

We start by loading the required packages.

``` r
library(ahri)
library(dplyr)
```

To demonstrate the G-transformation model, the `ahri` library comes with
two datasets called `rtdat` and `gdat`. `rtdat` is the repeat-testers
dataset that can be created with the `getRTData` function.

``` r
data(rtdat)
rtdat
# A tibble: 1,022 x 6
   IIntID Female obs_start  late_neg   early_pos  sero_event
    <int>  <int> <date>     <date>     <date>          <dbl>
 1     28      0 2005-10-19 2006-10-06 NA                  0
 2     29      0 2011-06-02 2013-03-22 NA                  0
 3     30      0 2010-05-17 2011-05-21 NA                  0
 4     36      0 2011-05-21 2013-03-23 NA                  0
 5     45      0 2010-09-11 2011-09-06 NA                  0
 6     56      0 2006-08-21 2007-10-10 NA                  0
 7     86      0 2005-10-19 2012-04-21 NA                  0
 8     97      0 2005-02-17 2007-09-18 NA                  0
 9    150      0 2006-09-05 2010-07-28 NA                  0
10    163      0 2007-08-19 2008-11-18 NA                  0
# ... with 1,012 more rows
```

Your `gdat` version of the dataset must have the same named columns and
data types as the example `gdat` dataset for the G-imputation functions
to work. The `gdat` dataset contains the time-varying covariates, such
as a mean centered age variable (`Age0`), Age0 squared (`Age2`), and an
ever circumcised variable (`EverCircum`), among others.

``` r
data(gdat)
gdat
# A tibble: 6,042 x 11
# Groups:   IIntID [1,022]
   IIntID  Year  Time sero_event obs_start  obs_end    late_neg   early_pos   Age0  Age2 EverCircum
    <int> <int> <int>      <dbl> <date>     <date>     <date>     <date>     <dbl> <dbl>      <dbl>
 1     28  2005    74          0 2005-10-19 2006-01-01 2006-10-06 NA           9.4  88.4          0
 2     28  2006   352          0 2006-01-01 2006-10-06 2006-10-06 NA          10.4 108.           0
 3     29  2011   213          0 2011-06-02 2012-01-01 2013-03-22 NA          -9.6  92.2          0
 4     29  2012   579          0 2012-01-01 2013-01-01 2013-03-22 NA          -8.6  74            0
 5     29  2013   659          0 2013-01-01 2013-03-22 2013-03-22 NA          -8.6  74            0
 6     30  2010   229          0 2010-05-17 2011-01-01 2011-05-21 NA          -2.6   6.8          0
 7     30  2011   369          0 2011-01-01 2011-05-21 2011-05-21 NA          -2.6   6.8          0
 8     36  2011   225          0 2011-05-21 2012-01-01 2013-03-23 NA          -9.6  92.2          0
 9     36  2012   591          0 2012-01-01 2013-01-01 2013-03-23 NA          -8.6  74            0
10     36  2013   672          0 2013-01-01 2013-03-23 2013-03-23 NA          -8.6  74            0
# ... with 6,032 more rows
```

The `gdat` dataset will go to the `unireg` executable, which will
estimate the effects of the covariates on the interval censored
infection times. The `unireg` function takes a .txt file as input, so we
must convert the .Rdata file to this format first. I write it to a
folder on my home path (or whether you want to write it to).

``` r
home <- file.path(Sys.getenv("HOME"), "Seafile/Programs/R/ahri")
write.table(gdat, file=file.path(home, "intcens/input_data.txt"),
  row.names=FALSE, quote=FALSE)
```

We can now ready to run the analysis. The `ahri` library provides a
convenient wrapper around the `unireg` executable, so that you can call
it from the R console. The wrapper is called `uniReg` and includes
various argument options. Please see the links that I provided above for
more information on these options.

``` r
uniReg
function(InFile, OutFile, Model, ID=NULL, inf="Inf",
  iter=5000, cthresh=0.0001, r=1.0, printout=FALSE, ign_stout=TRUE) {
    InFile <- paste("--in", InFile)
    OutFile <- paste("--out", OutFile)
    Model <- paste("--model", shQuote(Model))
    ID <- ifelse(is.null(ID), "", paste("--subject_id", ID))
    Sep <- paste("--sep", shQuote(" "))
    inf <- paste("--inf_char", inf)
    R <- paste("--r", r)
    iter <- paste("--max_itr", iter)
    cthresh <- paste("--convergence_threshold", cthresh)
    xpath <- system.file("unireg", "unireg.exe", package = "ahri")
    if (Sys.getenv("OS") == "Windows_NT") {
      system(command=paste(xpath, InFile, OutFile, Model, 
        ID, Sep, iter, R, inf, cthresh, collapse=" "),
        show.output.on.console=printout)
    } else {
      system(command=paste(xpath, InFile, OutFile, Model, 
        ID, Sep, iter, R, inf, cthresh, collapse=" "),
        ignore.stdout=ign_stout)
    }
}
<environment: namespace:ahri>
```

The code below shows how to run the model. It takes a .txt file for
input, as discussed, and a string for the time, event, and covariate
variables. The `IIntID` ,`Time` and `sero_event` names are compulsory to
ensure integration with other `ahri` functions.

``` r
uniReg(
  InFile = file.path(home, "intcens/input_data.txt"),
  OutFile = file.path(home, "intcens/res_dat.txt"),
  Model = "(Time, sero_event) = Age0 + Age2 + EverCircum",
  ID="IIntID", printout=TRUE, ign_stout=FALSE, cthresh=0.01
)
[1] 0
```

The readUniRegResults function
------------------------------

The `unireg` will produce a .txt output file with the name given to the
`OutFile` argument. We can read this .txt file using the `ahri` function
`readUniRegResults`. The output file includes the cumulative baseline
hazard function (CHF), the covariance matrix, and the coefficients
estimates, as shown below.

``` r
ic_res <- readUniRegResults(
  File=file.path(home, "intcens/res_dat.txt"))
# The CHF
ic_res$sdat[1:10, ]
   Time     Estimate
1   123 0.000000e+00
2   148 2.854275e-18
3   160 6.053202e-12
4   178 4.129545e-08
5   194 8.336065e-08
6   214 1.214390e-07
7   229 1.585801e-07
8   242 1.935939e-07
9   244 2.286314e-07
10  253 2.636784e-07
# The coefficient estimates
ic_res$edat
   Covariate     Estimate   Std_Error     Z-Stat      P-value
1       Age0  0.076858365 0.025263398  3.0422813 0.0023479234
2       Age2 -0.004908128 0.001451133 -3.3822741 0.0007188838
3 EverCircum  0.078147437 0.350729680  0.2228139 0.8236803728
# The covariance matrix
ic_res$cdat
                    Age0          Age2    EverCircum
Age0        0.0006382393 -3.144440e-05  9.235326e-04
Age2       -0.0000314444  2.105786e-06 -4.150468e-05
EverCircum  0.0009235326 -4.150468e-05  1.230113e-01
```

Note that the covariates were estimated with interval censored data, or
in other words, without needing to impute an infection event for each
positive repeat-tester. If we were only interested in estimating the
effect of these covariates on the interval censored infection times,
then we would stop here. However, if we wish to impute the infection
times then an additional step is needed.

Step 2
======

The gImpute function
--------------------

We have developed the G-imputation method to impute infection times
conditional on auxiliary data. To do this, we use the `gImpute`
function, which takes as arguments the `gdat` dataset and the `ic_res`
results from `readUniRegResults` (see the above code). We asked for 50
imputed infection times per repeat-tester, thus we should get a dataset
with the ID, latest-negative and earliest-positive dates and 50 columns
of infection dates.

``` r
# Set the global arguments
Args <- setArgs(
  Years=c(2005:2018), nSim=50,
  Age=list(Mal=c(15, 54)))

gdates <- gImpute(gdat, ic_res, nSim=Args$nSim)
gdates[1:5, 1:10]
  IIntID start_date obs_start late_neg early_pos   g1   g2   g3   g4   g5
1    456      13067     13067     2166      3064 2867 2474 2642 2640 2640
2   1267      16641     16641        0       348  335  324  333  325  326
3   1290      17110     17110        0       531  334  457  472  457  334
4   1356      12914     12914        0      2184 1413 1785  457 2061 1422
5   1432      13312     13312        0      2726 2067 1824 2066 1418 1439
```

Note that the *i* th column of infection times are prefixed by the
letter `g` and represents the number of days since the `start_date`.
Thus the infection date is `start_date + gi`. For each participant, the
*gi* th value should be between `late_neg` and `early_pos`, which is the
censoring interval.

The getGImpute function
-----------------------

The next step is to merge these results back into the repeat-testers
dataset (`rtdat`). Thus we should have 50 new datasets, each with the
*i* th column of imputed infections. We can use the `getGImpute`
function to achieve this task, which takes the repeat-testers (`rtdat`)
dataset, imputed dates (`gdates`), and a value for *i*. The code below
shows how to add the 1st column of `getGImpute` to `rtdat`. (If you are
using your own repeat-tester dataset, it must contain the variables
`IIntID`, `obs_start`, `late_neg` and `early_pos`.)

``` r
# Combine rtdat with the 1st iteration
gdat_ex <- getGImpute(rtdat, gdates, 1)
gdat_ex[gdat_ex$sero_event==1, ]
# A tibble: 93 x 7
   IIntID Female obs_start  late_neg   early_pos  sero_event sero_date 
    <dbl>  <int> <date>     <date>     <date>          <dbl> <date>    
 1    456      0 2005-10-11 2011-09-16 2014-03-02          1 2013-08-17
 2   1267      0 2015-07-25 2015-07-25 2016-07-07          1 2016-06-24
 3   1290      0 2016-11-05 2016-11-05 2018-04-20          1 2017-10-05
 4   1356      0 2005-05-11 2005-05-11 2011-05-04          1 2009-03-24
 5   1432      0 2006-06-13 2006-06-13 2013-11-29          1 2012-02-09
 6   1445      0 2005-04-20 2007-07-12 2009-03-22          1 2008-07-24
 7   1566      0 2006-08-21 2010-02-03 2013-06-27          1 2013-05-31
 8   1668      0 2005-11-22 2005-11-22 2008-06-24          1 2006-10-20
 9   2113      0 2006-07-27 2009-03-26 2012-07-21          1 2009-07-08
10   2417      0 2005-03-02 2011-01-24 2013-04-20          1 2013-01-10
# ... with 83 more rows
```

For all imputed datasets, we then right censor at the imputed infection
times or at the latest-negative date if the repeat-tester did not
seroconvert during the observation period. The `ahri` function
`splitAtSeroDate` makes this easy to do.

``` r
gdat50 <- lapply(seq(Args$nSim), function(i)
  splitAtSeroDate(getGImpute(rtdat, gdates, i))) 
```

Calculating incidence
---------------------

We can now use the function described in earlier documentation to
aggregate the seroconversion events and person-years.

``` r
inc <- lapply(gdat50, AggByYear)
MIaggregate(inc)
   Year sero_event    pyears
1  2005       0.50 174.00684
2  2006       5.60 381.13944
3  2007       8.98 448.11428
4  2008       8.34 482.42152
5  2009       8.76 458.86450
6  2010       7.60 442.93350
7  2011       7.16 426.21996
8  2012       8.86 382.72383
9  2013      12.44 368.46204
10 2014       7.90 358.11767
11 2015       5.08 352.27592
12 2016       5.12 287.61856
13 2017       4.96 209.72134
14 2018       1.70  91.87806
```

Standard errors using Rubin’s rules
-----------------------------------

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
Multiple imputation results:
      with(mdat, glm(as.formula(sformula), family = poisson))
      MIcombine.default(mods)
            results          se
Year2005 -12.792551 349.3918356
Year2006  -4.261324   0.5399099
Year2007  -3.935644   0.4151294
Year2008  -4.108171   0.4996064
Year2009  -4.004029   0.4804882
Year2010  -4.107079   0.4882167
Year2011  -4.132106   0.5109202
Year2012  -3.802695   0.4504072
Year2013  -3.414460   0.3733046
Year2014  -3.874857   0.5328638
Year2015  -4.343557   0.7166530
Year2016  -4.067712   0.5487738
Year2017  -3.802650   0.5923068
Year2018  -6.250955 257.5213140
```

The results show the estimates and standard errors in the untransformed
scale. To transform to a rate per 100 person-years, we have to make a
new predictor dataset.

``` r
pdat <- data.frame(Year = as.factor(Args$Years), tscale=rep(1, length(Args$Years)))
pdat
   Year tscale
1  2005      1
2  2006      1
3  2007      1
4  2008      1
5  2009      1
6  2010      1
7  2011      1
8  2012      1
9  2013      1
10 2014      1
11 2015      1
12 2016      1
13 2017      1
14 2018      1
```

which we can pass to `MIpredict`.

``` r
MIpredict(mods, newdata=pdat)
              fit      se.fit           lci        uci
2005 0.0002781414  0.09718034  -0.190191825  0.1907481
2006 1.4103613878  0.76146803  -0.082088534  2.9028113
2007 1.9533108699  0.81087684   0.364021473  3.5426003
2008 1.6437806214  0.82124333   0.034173280  3.2533880
2009 1.8241992576  0.87650625   0.106278582  3.5421199
2010 1.6455778077  0.80339861   0.070945458  3.2202102
2011 1.6049050403  0.81997835  -0.002222996  3.2120331
2012 2.2310559459  1.00488359   0.261520297  4.2005916
2013 3.2894154815  1.22795381   0.882670247  5.6961607
2014 2.0757306206  1.10608178  -0.092149835  4.2436111
2015 1.2990236419  0.93094920  -0.525603265  3.1236505
2016 1.7116502757  0.93930890  -0.129361340  3.5526619
2017 2.2311563144  1.32152896  -0.358992844  4.8213055
2018 0.1928612111 49.66587250 -97.150460145 97.5361826
```

Obviously, these estimates are nonsense because we selected only 1500
participants for this example (a small number of seroconversion events
and wide CIs as a result).

gImpute: Changing the time scale
================================

For large datasets and many unique infection events, the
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
# A tibble: 6,042 x 6
# Groups:   IIntID [1,022]
   IIntID obs_start  obs_end     Time  Year sero_event
    <int> <date>     <date>     <dbl> <int>      <dbl>
 1     28 2005-10-19 2006-01-01     2  2005          0
 2     28 2006-01-01 2006-10-06    12  2006          0
 3     29 2011-06-02 2012-01-01     7  2011          0
 4     29 2012-01-01 2013-01-01    19  2012          0
 5     29 2013-01-01 2013-03-22    22  2013          0
 6     30 2010-05-17 2011-01-01     8  2010          0
 7     30 2011-01-01 2011-05-21    12  2011          0
 8     36 2011-05-21 2012-01-01     7  2011          0
 9     36 2012-01-01 2013-01-01    19  2012          0
10     36 2013-01-01 2013-03-23    22  2013          0
# ... with 6,032 more rows
# Keep only what is needed
idat_mnth <- select(gdat_mnth, IIntID, Time, sero_event, Age0, Age2, EverCircum)
write.table(idat_mnth, file=file.path(home, "intcens/input_data_mnth.txt"),
  row.names=FALSE, quote=FALSE)
```

Now we can run the G-transformation model and get the results.

``` r
uniReg(
  InFile = file.path(home, "intcens/input_data_mnth.txt"),
  OutFile = file.path(home, "intcens/res_dat_mnth.txt"),
  Model = "(Time, sero_event) = Age0 + Age2 + EverCircum",
  ID="IIntID", printout=TRUE, ign_stout=FALSE, cthresh=0.01)
[1] 0

ic_res_mnth <- readUniRegResults(
  File=file.path(home, "intcens/res_dat_mnth.txt"))
```

So far, we have made one change to the `Time` variable. We need to make
one last change in the `gImpute` function, where we give the `tscale`
argument its proper value, in this case, the scale for a month.

``` r
# Scale by month
gdates_mnth <- gImpute(gdat_mnth, ic_res_mnth, nSim=Args$nSim, tscale=30.44)

gdat50_mnth <- lapply(seq(Args$nSim), function(i)
  splitAtSeroDate(getGImpute(rtdat, gdates_mnth, i))) 
gdat50_mnth <- lapply(gdat50_mnth, AggByYear)
MIaggregate(gdat50_mnth)
   Year sero_event    pyears
1  2005       1.12 173.77599
2  2006       6.72 380.46138
3  2007       7.58 447.57268
4  2008       8.82 482.17073
5  2009       8.18 458.54565
6  2010       7.54 442.95748
7  2011       7.14 426.06932
8  2012       9.82 382.45049
9  2013      11.10 368.33544
10 2014       7.58 358.52008
11 2015       5.64 352.34174
12 2016       5.68 287.07691
13 2017       4.70 209.01257
14 2018       1.38  91.73016
```

For this example, we don’t see much improvement in time because the
datasets are small (I selected only the first 2000 participants with
around 6000 rows). The full AHRI dataset has 46,000 rows just for the
men. When using the day scale with the `uniReg` function, my Windows PC
freezes and crashes. I have to run `uniReg` on a Linux RedHat server to
get my results. But when transitioning to a month scale, `uniReg` on my
Windows PC completes within 30 seconds. Thus, changing to a time scale
that reduces the number of jump points should give you a large speed
advantage with little cost in precision (provided your time scale is
reasonable).

gImpute and categorical variables
=================================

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
uniReg(
  InFile = file.path(home, "intcens/input_data.txt"),
  OutFile = file.path(home, "intcens/res_dat.txt"),
  Model = "(Time, sero_event) = Age15_24 + Age25_39 + Age40_54",
  ID="IIntID", printout=TRUE, ign_stout=FALSE, cthresh=0.01
)
```

These dummy variables should then be used in the datset that goes to
`gImpute`.

(This document was compiled with `ahri` version 1.0.2 )

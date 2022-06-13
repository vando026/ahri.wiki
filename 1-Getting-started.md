-   [AHRI standard production
    datasets](#ahri-standard-production-datasets)
    -   [Folder structure](#folder-structure)
    -   [Install the library](#install-the-library)
-   [Setting the file paths](#setting-the-file-paths)
    -   [The setFiles function](#the-setfiles-function)
    -   [Changing to different release
        versions](#changing-to-different-release-versions)
    -   [Running the code on sample
        datasets](#running-the-code-on-sample-datasets)
    -   [Quick start HIV incidence
        calculations](#quick-start-hiv-incidence-calculations)

# AHRI standard production datasets

For the `ahri` library to work, you will need to request five standard
production datasets from the [AHRI Data
Centre](https://www.ahri.org/research/#research-department). For the
2020 release cycle, these standard production datasets are called:

-   RD05-99 ACDIS HIV All.dta

-   SurveillanceEpisodes.dta

-   RD03-99 ACDIS WGH ALL.dta

-   RD04-99 ACDIS MGH ALL.dta

-   RD01-03 ACDIS BoundedStructures.dta

## Folder structure

AHRI releases updates of the standard production .dta datasets annually,
so it is important to agree on a common folder structure. A suggested
folder structure is to create a root folder with subfolders for the
release year. For example, the path to my root folder is
`C:\Users\alainv\AHRI_Data`, and the folder structure looks like:

    AHRI_Data
    |
    |--- 2018
    |     RD05-99 ACDIS HIV All.dta
    |     SurveillanceEpisodesExtended.dta
    |     RD03-99 ACDIS WGH ALL.dta
    |     RD04-99 ACDIS MGH ALL.dta
    |     RD01-03 ACDIS BoundedStructures.dta      
    |---2019
    |     RD05-99 ACDIS HIV All.dta
    |     SurveillanceEpisodesExtended.dta
    |     RD03-99 ACDIS WGH ALL.dta
    |     RD04-99 ACDIS MGH ALL.dta
    |     RD01-03 ACDIS BoundedStructures.dta      
    |---2020
    |     RD05-99 ACDIS HIV All.dta
    |     SurveillanceEpisodes.dta
    |     RD03-99 ACDIS WGH ALL.dta
    |     RD04-99 ACDIS MGH ALL.dta
    |     RD01-03 ACDIS BoundedStructures.dta      

So folder 2020 holds the datasets from the 2020 release year. Please
make sure you are putting the datasets in the proper release year
folder.

## Install the library

The `ahri` library is in development, and can be downloaded from GitHub:
<https://github.com/vando026/ahri>. First install the `remotes` package
and then run the following in the R console.

``` r
install.packages("remotes")
remotes::install_github('vando026/ahri')
```

Then load the library.

``` r
library(ahri)
```

Note: when you use this method to update to the latest release, you may
have to restart R.

# Setting the file paths

## The setFiles function

The first thing to do is set the file paths to the AHRI datasets. We use
the `setFiles` function for this and assign it to the name `getFiles`.
**The `getFiles` name is required.** In this example, I point `getFiles`
to the 2020 release cycle.

``` r
getFiles <- setFiles(folder="C:/Users/alainv/AHRI_Data/2020")
```

You can inspect the file paths by printing them out:

``` r
getFiles()[1:5]
```

    ## $hivfile
    ## [1] "C:/Users/alainv/AHRI_Data/2020/RD05-99 ACDIS HIV All.dta"
    ## 
    ## $epifile
    ## [1] "C:/Users/alainv/AHRI_Data/2020/SurveillanceEpisodes.dta"
    ## 
    ## $wghfile
    ## [1] "C:/Users/alainv/AHRI_Data/2020/RD03-99 ACDIS WGH ALL.dta"
    ## 
    ## $mghfile
    ## [1] "C:/Users/alainv/AHRI_Data/2020/RD04-99 ACDIS MGH ALL.dta"
    ## 
    ## $bsifile
    ## [1] "C:/Users/alainv/AHRI_Data/2020/RD01-03 ACDIS BoundedStructures.dta"

If you ommit the folder argument then `setFiles()` will bring up a
graphical dialogue box where you can point and click your way to the
appropriate data folder.

## Changing to different release versions

Since the standard production .dta names should be consistent, the only
parameter that needs to be changed is the folder path. Thus, to call in
the .dta datasets from the 2019 release cycle, I would do:

``` r
getFiles <- setFiles(folder="C:/Users/alainv/AHRI_Data/2019")
```

Each time you start a new `R` session, the `ahri` library will prompt
you to do `getFiles`. It makes sense to have to manually do `getFiles`
each time, since there is no way to guess which data folder you want for
a given project. If you want to make `getFiles` persistent, then you
could add `getFiles <- setFiles('path/to/ahridata/')` to you `.Rprofile`
file.

The default filenames in `setFiles` are set to the .dta names of the
2020 datasets. You can use the relevant arguments to import files with
different names—however, importing datasets that are different from the
standard datasets listed above may cause some of the `ahri` functions to
fail.

``` r
getFiles <- setFiles(
  folder="C:/Users/alainv/AHRI_Data/2020",
  hivfile="RD06-99 HIV Surveillance.dta",
  epifile="SurveillanceEpisodesExtended.dta")
```

## Running the code on sample datasets

If you would like to play with the `ahri` library but don’t have the
standard .dta datasets yet, you can read in the artifical sample
datasets that are used to test some of the functions (See [this wiki
page](https://github.com/vando026/ahri/wiki/7-Test-functios)). These
datasets can be found by typing

``` r
system.file("exdata", package = "ahri")
```

We can then use `getFiles` to set the file path and file names to these
datasets, which have different file names to the standard datasets.

``` r
getFiles <- setFiles(
    system.file("exdata", package = "ahri"),
    hivfile = "RD05-99_ACDIS_HIV_Sample.dta",
    bsifile = "RD01-03_ACDIS_BS_Sample.dta",
    epifile = "SurveillanceEpisodes_Sample.dta",
    wghfile = "RD03-99_ACDIS_WGH_Sample.dta",
    mghfile = "RD04-99_ACDIS_MGH_Sample.dta")

hiv <- readHIVData()
hiv
```

    ## # A tibble: 10 × 10
    ##    IIntID BSIntID VisitDate  HIVResult Female   Age PIPSA     Year HIVNegative
    ##     <int>   <int> <date>         <dbl>  <int> <dbl> <chr>    <int> <date>     
    ##  1    740    9305 2007-05-20         0      1    72 Souther…  2007 2007-05-20 
    ##  2    740    9305 2017-10-01         0      1    82 Souther…  2017 2017-10-01 
    ##  3    795   17843 2015-11-16         1      1    31 Souther…  2015 NA         
    ##  4    795   17843 2017-09-16         1      1    33 Souther…  2017 NA         
    ##  5    800   17843 2016-11-16         0      1    23 Souther…  2016 2016-11-16 
    ##  6   1356    6496 2005-05-11         0      0    21 Souther…  2005 2005-05-11 
    ##  7   1356      NA 2011-05-04         1      0    27 <NA>      2011 NA         
    ##  8   1436   15588 2013-06-01         0      0    15 Souther…  2013 2013-06-01 
    ##  9   1436   15588 2016-06-22         0      0    18 Souther…  2016 2016-06-22 
    ## 10   1436   15588 2018-09-19         0      0    21 Souther…  2018 2018-09-19 
    ## # … with 1 more variable: HIVPositive <date>

## Quick start HIV incidence calculations

A detailed explanation of the HIV incidence functions is in [this wiki
page](https://github.com/vando026/ahri/wiki/5A-HIV-functions). Below is
an example of how to estimate the annual HIV incidence rates for men
aged 16 to 54 years from 2008 to 2018 using the single random-point
method with three imputed datasets.

``` r
# This is my path. Use the path where you saved the AHRI datasets
getFiles <- setFiles('~/Seafile/AHRI_Data/2020')
Args <- setArgs(Years = c(2008:2018),
  Age = list(Mal = c(15, 54)), nSim = 3)
# Uses poisson method to calculate HIV incidence
sformula = "sero_event ~ -1 + as.factor(Year) + Age + as.factor(Year):Age + offset(log(tscale))"
# Predict the HIV incidence rates using average age for each year of the observation period. 
age_dat <- getAgeYear(dat=setHIV(Args))
inc <- getIncidence(Args, sformula, AggByYear, age_dat)
```

    ## 1 2 3

``` r
inc$agg
```

    ##    Year sero_event   pyears
    ## 1  2008   90.00000 3724.205
    ## 2  2009   80.33333 3551.564
    ## 3  2010   81.66667 3465.196
    ## 4  2011   75.66667 3340.370
    ## 5  2012   79.33333 3167.805
    ## 6  2013   76.00000 3177.279
    ## 7  2014   62.66667 3216.829
    ## 8  2015   42.00000 3197.983
    ## 9  2016   37.33333 2964.264
    ## 10 2017   28.66667 2554.118
    ## 11 2018   15.00000 1719.002

``` r
inc$pois
```

    ##            fit    se.fit       lci      uci
    ## 2008 2.4058812 0.4056164 1.6108878 3.200875
    ## 2009 2.2376962 0.4539237 1.3480222 3.127370
    ## 2010 2.3712237 0.3463810 1.6923294 3.050118
    ## 2011 2.2605259 0.2647344 1.7416560 2.779396
    ## 2012 2.4739769 0.3670795 1.7545143 3.193439
    ## 2013 2.3709077 0.4377639 1.5129062 3.228909
    ## 2014 1.9205657 0.3072816 1.3183048 2.522827
    ## 2015 1.2334966 0.3197536 0.6067910 1.860202
    ## 2016 1.2124097 0.4125591 0.4038087 2.021011
    ## 2017 1.1278549 0.2183983 0.6998021 1.555908
    ## 2018 0.8330807 0.3969286 0.0551149 1.611047

(This document was compiled with `ahri` version 1.4.4 )

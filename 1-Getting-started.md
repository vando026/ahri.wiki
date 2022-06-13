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

# Quick start HIV incidence calculations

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
    ## 1  2008   84.00000 3734.537
    ## 2  2009   89.66667 3556.976
    ## 3  2010   88.33333 3466.065
    ## 4  2011   79.33333 3334.243
    ## 5  2012   81.66667 3156.325
    ## 6  2013   72.66667 3169.852
    ## 7  2014   59.00000 3217.145
    ## 8  2015   47.00000 3196.718
    ## 9  2016   32.66667 2961.469
    ## 10 2017   28.66667 2555.896
    ## 11 2018   16.66667 1717.650

``` r
inc$pois
```

    ##            fit    se.fit       lci      uci
    ## 2008 2.2244608 0.2601301 1.7146151 2.734307
    ## 2009 2.4908769 0.3049318 1.8932216 3.088532
    ## 2010 2.5676608 0.3720303 1.8384948 3.296827
    ## 2011 2.3602278 0.4873444 1.4050504 3.315405
    ## 2012 2.5841715 0.6359555 1.3377216 3.830621
    ## 2013 2.2454417 0.3668935 1.5263437 2.964540
    ## 2014 1.8076163 0.2736368 1.2712979 2.343935
    ## 2015 1.3922935 0.2686637 0.8657224 1.918865
    ## 2016 1.0925661 0.2123795 0.6763100 1.508822
    ## 2017 1.0863872 0.4423061 0.2194831 1.953291
    ## 2018 0.9328074 0.2471991 0.4483062 1.417309

(This document was compiled with `ahri` version 1.4.4 )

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
page](https://github.com/vando026/ahri/wiki/7-Test-functions)). These
datasets can be found by typing

``` r
system.file("tests/testthat", "test_ahri_dta_2020.R", package = "ahri")
```

We can then use `getFiles` to set the file path and file names to these
datasets, which have different file names to the standard datasets.

``` r
getFiles <- setFiles(
    system.file("data", package = "ahri"),
    hivfile = "RD05-99_ACDIS_HIV_Sample.dta",
    bsifile = "RD01-03_ACDIS_BS_Sample.dta",
    epifile = "SurveillanceEpisodes_Sample.dta",
    wghfile = "RD03-99_ACDIS_WGH_Sample.dta",
    mghfile = "RD04-99_ACDIS_MGH_Sample.dta")

hiv <- readHIVData()
hiv
```

    ## # A tibble: 10 × 10
    ##    IIntID BSIntID VisitDate  HIVResult Female   Age PIPSA          HIVNegative
    ##     <int>   <int> <date>         <dbl>  <int> <dbl> <chr>          <date>     
    ##  1    740    9305 2007-05-20         0      1    72 Southern PIPSA 2007-05-20 
    ##  2    740    9305 2017-10-01         0      1    82 Southern PIPSA 2017-10-01 
    ##  3    795   17843 2015-11-16         1      1    31 Southern PIPSA NA         
    ##  4    795   17843 2017-09-16         1      1    33 Southern PIPSA NA         
    ##  5    800   17843 2016-11-16         0      1    23 Southern PIPSA 2016-11-16 
    ##  6   1356    6496 2005-05-11         0      0    21 Southern PIPSA 2005-05-11 
    ##  7   1356      NA 2011-05-04         1      0    27 <NA>           NA         
    ##  8   1436   15588 2013-06-01         0      0    15 Southern PIPSA 2013-06-01 
    ##  9   1436   15588 2016-06-22         0      0    18 Southern PIPSA 2016-06-22 
    ## 10   1436   15588 2018-09-19         0      0    21 Southern PIPSA 2018-09-19 
    ## # … with 2 more variables: HIVPositive <date>, Year <int>

(This document was compiled with `ahri` version 1.4.2 )

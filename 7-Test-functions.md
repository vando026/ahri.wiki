The `ahri` library calls the `testthat` package to test some `ahri`
functions.

The `test_ahri_dta` function runs tests on the `readHIV`,
`readEpisodes`, `readMGH\WGH` and `getBSData` functions. The
`test_ahri_set` runs tests on the functions to set the data. The
`test_ahri_hiv` runs tests on the functions to calculate HIV incidence.

``` r
test_ahri_dta(report='summary')
test_ahri_set(report='summary')
test_ahri_hiv(report='summary')
```

The test files are located in the `ahri` library on your system. You can
see what the tests do at:

``` r
system.file("tests/testthat", "test_ahri_dta_2020.R", package = "ahri")
```

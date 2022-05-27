-   [Test the data](#test-the-data)
-   [Test the code](#test-the-code)

The `ahri` library calls the `testthat` package to test some `ahri`
functions.

# Test the data

The `test_ahri_dta` function runs tests on the `readHIV`,
`readEpisodes`, `readMGH\WGH` and `getBSData` functions.

``` r
test_ahri_dta(report='summary')
```

# Test the code

We also want to test whether the functions work as expected, and give
the same result across different users and platforms. Users may also
want to modify or enhance the code, therefore it is important that the
function returns the original and expected result. The following test
functions are available.

``` r
test_ahri_set(report='summary')
# new tests under development
# test_ahri_get(report='summary')
# test_ahri_hiv(report='summary')
```

The test files are located in the `ahri` library on your system. You can
see what the tests do at:

``` r
system.file("tests/testthat", "test_ahri_dta_2020.R", package = "ahri")
```

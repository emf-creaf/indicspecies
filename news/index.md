# Changelog

## Version 1.8.1

- Bug fix [\#5](https://github.com/emf-creaf/indicspecies/issues/5) (by
  M-Colley)

## Version 1.8.0

CRAN release: 2025-02-20

- Negative associations can now be selected in multipatt, when func =
  “r” or “r.g”

## Version 1.7.15

CRAN release: 2024-08-21

- Update of indicator species analysis vignette (negative associations)

## Version 1.7.14

CRAN release: 2023-07-20

- Bug correction in pruneindicators and print.indicators
- Bug correction in nichecentroid and plotniche for distance matrix with
  equal resources
- Translation of documentation to Roxygen

## Version 1.7.13

CRAN release: 2023-05-04

- Removed dependency from packages ‘sp’ and ‘rgeos’

## Version 1.7.12

CRAN release: 2022-03-06

- Fixing error introduced unadvertedly

## Version 1.7.11

CRAN release: 2022-03-04

- Code modification in ‘multipatt’ to avoid large matrix multiplication

## Version 1.7.10

- Bug correction in ‘multipatt’ for single-valued restcomb
- Vignettes rewritten in Rmarkdown

## Version 1.7.9

CRAN release: 2020-02-04

- Improvements in ‘multipatt’, ‘signassoc’ and ‘indicators’ functions to
  accept custom permutation designs, by Noah Dell.

## Version 1.7.8

CRAN release: 2019-11-05

- New algorithm for ‘combinespecies’, similar to the one used for
  ‘indicators’
- New option ‘min.order’ in function ‘combinespecies’
- Permutation tests are now available in function ‘indicators’
- Options ‘nboot’ and ‘alpha’ of functions ‘strassoc’ and ‘indicators’
  renamed to ‘nboot.ci’ and ‘alpha.ci’

## Version 1.7.7

- New function ‘predict.indicators.cv’ for cross validation of
  predictive value
- New option ‘min.order’ in function ‘indicators’

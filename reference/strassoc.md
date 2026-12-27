# Strength of species site-group associations

This function computes the strength of the association between a species
vector and a vector of memberships to the site-group. Several statistics
are possible, following De Cáceres and Legendre (2009). The choice of
the most appropriate statistic depends on the application. If required,
bootstrap confidence interval bounds are also computed.

## Usage

``` r
strassoc(
  X,
  cluster,
  func = "r",
  group = NULL,
  nboot.ci = NULL,
  alpha.ci = 0.05,
  c = 1
)
```

## Arguments

- X:

  Community data table (rows are sites, columns are species).

- cluster:

  A vector of numeric group labels for sites.

- func:

  The association index to be used. Accepted function names: "r", "r.g",
  "IndVal", "IndVal.g", "A", "A.g", "B", "cos", "cos.g", "r.ind",
  "r.ind.g", "s.ind", "s.ind.g" (lowercase values are also accepted).

- group:

  Group for which association values are to be computed. If group=NULL,
  association values will be computed for all groups.

- nboot.ci:

  Number of bootstrap samples. If `NULL` then confidence intervals are
  not estimated.

- alpha.ci:

  Error in confidence intervals.

- c:

  Vector of total abundance per site (used in functions "r.ind",
  "r.ind.g", "s.ind", "s.ind.g" only).

## Value

Returns a matrix of association values, where species are in rows and
groups are in columns. If `nboot.ci` is not null, then a list is
returned, where 'stat' contains the matrix of association values, and
the lower and upper confidence limits are given in supplementary
matrices named 'lowerCI' and 'upperCI' respectively.

## Details

This R function is applicable to both presence-absence and quantitative
species data, depending on the values in the input matrix X. Indices
"r","r.g","cos" and "cos.g" correspond to the general correlation
generalization ("r" is the point-biserial correlation coefficient),
whereas "r.ind", "r.ind.g", "s.ind" and "s.ind.g" correspond to the
individual-based generalization. Both approaches give the same results
for binary (presence-absence) species data. Indicator value indices
"IndVal" and "IndVal.g" are partial generalizations of the indices of
the presence-absence indices. The "IndVal" index of Dufrêne & Legendre
(1997) is called "IndVal.g" here and `strassoc` returns the square root
of the original index. Indices "A","A.g" and "B" are the asymmetric
quantities into which indicator values "IndVal" and "IndVal.g" can be
decomposed. See De Cáceres and Legendre for details on the relationships
between these indices and their usage. Bootstrap confidence intervals
are computed using the simple percentile method (Manly 1997).

## Note

This function gives the same association values as function `indval` in
package "labdsv" when used setting `func="IndVal.g"`, excepting the fact
that the square root IndVal values is returned instead of the original
IndVal.

## References

De Cáceres, M. and Legendre, P. 2009. Associations between species and
groups of sites: indices and statistical inference. Ecology 90(12):
3566-3574.

Dufrêne, M. and P. Legendre. 1997. Species assemblages and indicator
species: The need for a flexible asymetrical approach. Ecological
Monographs 67:345-366.

Manly, B. F. J. 1997. Randomization, bootstrap and Monte Carlo methods
in biology. Chapman and Hall Texts in Statistical Science Series.

## See also

[`signassoc`](https://emf-creaf.github.io/indicspecies/reference/signassoc.md),
[`multipatt`](https://emf-creaf.github.io/indicspecies/reference/multipatt.md)

## Author

Miquel De Cáceres Ainsa, EMF-CREAF

## Examples

``` r
## Load species data
data(wetland) 

## Create three clusters using
wetkm <- kmeans(wetland, centers=3)

## Compute Dufrene and Legendre's IndVal
strassoc(wetland, wetkm$cluster, func="IndVal.g") 
#>                1         2          3
#> Abefic 0.0000000 0.0000000 0.31622777
#> Merhed 0.0000000 0.0000000 0.54772256
#> Alyvag 0.0000000 0.4629100 0.00000000
#> Pancam 0.0768063 0.2797944 0.78342427
#> Abemos 0.0000000 0.1725164 0.24152295
#> Melcor 0.1906549 0.5093209 0.73909205
#> Ludoct 0.0000000 0.0000000 0.31622777
#> Eupvac 0.1234550 0.2448014 0.77112447
#> Echpas 0.2361890 0.3585011 0.40152124
#> Passcr 0.0000000 0.0000000 0.31622777
#> Poa2   0.0000000 0.2672612 0.00000000
#> Carhal 0.1852396 0.3895969 0.00000000
#> Dendio 0.2425356 0.0000000 0.00000000
#> Casobt 0.2425356 0.0000000 0.00000000
#> Aesind 0.0000000 0.5381220 0.13754606
#> Cyprot 0.0000000 0.2629152 0.45080573
#> Ipocop 0.0000000 0.1371021 0.38388595
#> Cynarc 0.0000000 0.0473939 0.76232019
#> Walind 0.3057974 0.2143848 0.32878553
#> Sessp. 0.3806607 0.3268465 0.52837381
#> Phynod 0.0000000 0.9632419 0.12013738
#> Echell 0.1935315 0.3941112 0.40294538
#> Helind 0.4137776 0.6717550 0.07864497
#> Ipoaqu 0.3330585 0.2801961 0.22647981
#> Orysp. 0.8561450 0.3088086 0.06671028
#> Elesp. 0.5020050 0.5464383 0.00000000
#> Psespi 0.6023402 0.1303189 0.00000000
#> Ludads 0.9074852 0.0000000 0.00000000
#> Polatt 0.4200840 0.0000000 0.00000000
#> Poa1   0.0000000 0.2672612 0.00000000
#> Helcri 0.0000000 0.2672612 0.00000000
#> Physp. 0.2425356 0.0000000 0.00000000
#> Goopur 0.2425356 0.0000000 0.00000000

## Compute correlation, with bootstrap 95 percent confidence intervals
strassoc(wetland, wetkm$cluster, func="r.g", 
         nboot.ci =100) 
#> $stat
#>                  1            2           3
#> Abefic -0.13130643 -0.131306433  0.26261287
#> Merhed -0.22086305 -0.220863052  0.44172610
#> Alyvag -0.18411492  0.368229847 -0.18411492
#> Pancam -0.35309493 -0.187860796  0.54095573
#> Abemos -0.17407766  0.043519414  0.13055824
#> Melcor -0.58503346 -0.008864143  0.59389760
#> Ludoct -0.13130643 -0.131306433  0.26261287
#> Eupvac -0.36632773 -0.222162428  0.58849016
#> Echpas -0.14355104  0.039571256  0.10397979
#> Passcr -0.13130643 -0.131306433  0.26261287
#> Poa2   -0.11043153  0.220863052 -0.11043153
#> Carhal -0.02851931  0.256673784 -0.22815447
#> Dendio  0.20000000 -0.100000000 -0.10000000
#> Casobt  0.20000000 -0.100000000 -0.10000000
#> Aesind -0.28376035  0.406467535 -0.12270718
#> Cyprot -0.28596845 -0.009224789  0.29519324
#> Ipocop -0.22302067 -0.046951720  0.26997239
#> Cynarc -0.36228361 -0.328105913  0.69038953
#> Walind -0.01528655 -0.011527563  0.02681411
#> Sessp.  0.03371905 -0.152623053  0.11890401
#> Phynod -0.52491001  0.936179717 -0.41126970
#> Echell -0.23091664  0.134680432  0.09623620
#> Helind  0.05365303  0.424041854 -0.47769489
#> Ipoaqu  0.04932625  0.037196844 -0.08652309
#> Orysp.  0.73343477 -0.203376016 -0.53005875
#> Elesp.  0.29070544  0.188565688 -0.47927112
#> Psespi  0.45132260 -0.176687998 -0.27463461
#> Ludads  0.70385570 -0.351927849 -0.35192785
#> Polatt  0.29840777 -0.149203883 -0.14920388
#> Poa1   -0.11043153  0.220863052 -0.11043153
#> Helcri -0.11043153  0.220863052 -0.11043153
#> Physp.  0.20000000 -0.100000000 -0.10000000
#> Goopur  0.20000000 -0.100000000 -0.10000000
#> 
#> $lowerCI
#>                  1            2          3
#> Abefic -0.26726124 -0.267261242  0.0000000
#> Merhed -0.35355339 -0.353553391  0.0000000
#> Alyvag -0.29893953  0.000000000 -0.2989395
#> Pancam -0.49615590 -0.337887922  0.2940881
#> Abemos -0.29853621 -0.250000000 -0.2132007
#> Melcor -0.76804856 -0.257919247  0.4306164
#> Ludoct -0.31622777 -0.316227766  0.0000000
#> Eupvac -0.69480833 -0.473423521  0.3547240
#> Echpas -0.47380642 -0.337531477 -0.3635710
#> Passcr -0.26726124 -0.267261242  0.0000000
#> Poa2   -0.21320072  0.000000000 -0.2132007
#> Carhal -0.23679197 -0.139572632 -0.3623424
#> Dendio  0.00000000 -0.213200716 -0.2132007
#> Casobt  0.00000000 -0.220863052 -0.2208631
#> Aesind -0.41649656  0.125845556 -0.3411441
#> Cyprot -0.40073331 -0.290684032 -0.1767767
#> Ipocop -0.33709993 -0.277350098 -0.1825742
#> Cynarc -0.48860098 -0.452319469  0.3738704
#> Walind -0.22040955 -0.426084416 -0.2969319
#> Sessp. -0.41876093 -0.441059817 -0.1929799
#> Phynod -0.60669363  0.886857854 -0.4876533
#> Echell -0.53072569 -0.277284274 -0.2530332
#> Helind -0.14238535  0.139233437 -0.6599120
#> Ipoaqu -0.34061773 -0.390094749 -0.3939663
#> Orysp.  0.57465181 -0.420527788 -0.6630176
#> Elesp. -0.06160411 -0.002889305 -0.6374627
#> Psespi  0.17734311 -0.274198403 -0.3608299
#> Ludads  0.57257056 -0.500000000 -0.5000000
#> Polatt  0.00000000 -0.237946569 -0.2379466
#> Poa1   -0.20628425  0.000000000 -0.2062842
#> Helcri -0.20628425  0.000000000 -0.2062842
#> Physp.  0.00000000 -0.206284249 -0.2062842
#> Goopur  0.00000000 -0.206284249 -0.2062842
#> 
#> $upperCI
#>                   1           2          3
#> Abefic  0.000000000  0.00000000  0.5000000
#> Merhed  0.000000000  0.00000000  0.6822882
#> Alyvag  0.000000000  0.55866082  0.0000000
#> Pancam -0.281217568  0.01547832  0.7639620
#> Abemos  0.000000000  0.36514837  0.4681222
#> Melcor -0.425594226  0.18998876  0.7295103
#> Ludoct  0.000000000  0.00000000  0.5547002
#> Eupvac -0.084109823  0.03143473  0.8264978
#> Echpas  0.114879227  0.37778711  0.3802220
#> Passcr  0.000000000  0.00000000  0.4588315
#> Poa2    0.000000000  0.37796447  0.0000000
#> Carhal  0.279145263  0.47358393 -0.1104315
#> Dendio  0.359210604  0.00000000  0.0000000
#> Casobt  0.388514345  0.00000000  0.0000000
#> Aesind -0.196116135  0.64326752  0.1581139
#> Cyprot -0.167836272  0.34525525  0.5927222
#> Ipocop  0.000000000  0.26261287  0.5000000
#> Cynarc -0.244557994 -0.15412684  0.8890653
#> Walind  0.355112903  0.27450328  0.4000710
#> Sessp.  0.366365773  0.10605910  0.4463369
#> Phynod -0.475574246  0.97530654 -0.2977026
#> Echell -0.006838736  0.39142447  0.4941777
#> Helind  0.313616901  0.61474479 -0.3092052
#> Ipoaqu  0.363062522  0.35058058  0.2357023
#> Orysp.  0.841749676  0.01658789 -0.3869409
#> Elesp.  0.467894514  0.43257850 -0.3897861
#> Psespi  0.593174781  0.02473869 -0.1867718
#> Ludads  0.958602587 -0.29851116 -0.2985112
#> Polatt  0.447861799  0.00000000  0.0000000
#> Poa1    0.000000000  0.37796447  0.0000000
#> Helcri  0.000000000  0.37796447  0.0000000
#> Physp.  0.400000000  0.00000000  0.0000000
#> Goopur  0.400000000  0.00000000  0.0000000
#> 
         
```

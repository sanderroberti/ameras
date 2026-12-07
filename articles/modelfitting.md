# Fitting models and displaying output

``` r

  library(ameras)
```

## Introduction

All functionality of the package is included in the function `ameras`.
This vignette demonstrates the basic functionality and the generated
output. For more information on obtaining confidence/credible intervals,
see [Confidence
intervals](https://ameras.sanderroberti.com/articles/confidenceintervals.md).

### Model specification

Models are specified through formulas of the form
`Y~dose(dose_expression, model="ERR", deg=1, modifier=~M1+M2)+X1+X2`.
Here `dose_expression` specifies the dose realization columns and is
parsed by `eval_select` from the `tidyselect` package. Useful examples
are `D1:D1000` if the doses are in a sequence of columns with sequential
names such as `D1`-`D1000`, and `all_of(dosevars)` where `dosevars` is a
vector with the names of all dose columns. Further, `model` specifies,
for non-Gaussian families, whether to use the exponential dose-response
model (`model="EXP"`), the linear-exponential model (`model="LINEXP"`)
or the linear ERR model (`model="ERR"`). Next, `deg` is used to specify
whether a quadratic dose term should (`deg=2`) or should not (`deg=1`)
be estimated for the exponential or linear ERR dose-response model. The
`modifier` term is optional and used to specify effect modification
variables through a formula. Use `modifier=~M` for
reference-plus-contrast coding, and `modifier=~0+M` or `modifier=~M-1`
for subgroup-specific dose coefficients. Formula modifiers may be binary
numeric/logical variables or factors; factor modifiers use the existing
factor level order, with the first level as the reference. Interactions,
transformed modifier terms, continuous numeric modifiers, character
modifiers, and no-intercept coding with multiple modifier variables are
not currently supported. For ERR and linear-exponential models,
subgroup-specific modifier coding can be more numerically robust because
default bounds are applied directly to each subgroup dose-effect
parameter. See [Effect
modification](https://ameras.sanderroberti.com/articles/effectmodification.md)
for more detail. When `deg`, `modifier`, and `model` are not supplied,
the defaults are `deg=1`, no effect modifiers, and `model="ERR"`.

Additional right-hand-side covariates are expanded using
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html), so
standard formula features such as factor contrasts, interactions,
[`I()`](https://rdrr.io/r/base/AsIs.html) terms, and basis functions can
be used. For example, formulas can include terms such as `X1*X2`,
`I(age^2)`, `splines::ns(age, df = 3)`, or `splines::bs(age, df = 4)`.
These terms must preserve one value per row of the input data; terms
that drop rows, such as `stats::na.omit(X)`, are not supported. When
`keep.data = FALSE`, later calls that use supplied data apply the same
expanded covariate columns as the original fit.

### Example data

The included `ameras_simulated` dataset contains 3,000 simulated
individuals with 10 exposure realizations `V1`-`V10`, binary covariates
`X1` and `X2`, effect modifiers `M1` and `M2`, and outcomes of all
supported types (`Y.gaussian`, `Y.binomial`, `Y.poisson`, `status`,
`time`, `Y.multinomial`, `Y.clogit`, and `setnr`). The outcomes were
generated under linear excess relative risk models; see
[`?ameras_simulated`](https://ameras.sanderroberti.com/reference/ameras_simulated.md)
for details.

``` r

head(ameras_simulated)
#>    Y.gaussian Y.binomial Y.poisson       time status setnr Y.clogit
#> 1 -0.32647093          0         0 0.30276565      0     1        0
#> 2 -0.18734036          1         0 0.19735142      1     1        1
#> 3  0.08404044          0         2 0.30276565      0     1        0
#> 4  0.22432504          0         0 0.23602584      1     1        0
#> 5 -0.46317255          0         0 0.30276565      0     2        0
#> 6 -1.41036573          0         0 0.07838133      1     2        0
#>   Y.multinomial X1 X2 M1 M2         V1         V2         V3         V4
#> 1             3  0  0  0  1 0.42868043 0.61542487 0.41960219 0.49265549
#> 2             2  1  0  1  0 0.73321154 0.35512449 0.41876478 0.49235658
#> 3             2  0  0  1  0 0.70369712 0.43407408 1.04115924 0.79882088
#> 4             3  0  0  1  0 0.01845324 0.01373367 0.02733303 0.01912686
#> 5             3  1  0  0  0 0.39389441 0.40087181 0.61932032 0.51715526
#> 6             2  1  1  1  0 0.01493158 0.02335143 0.01828983 0.02705350
#>           V5         V6         V7         V8         V9        V10
#> 1 0.31363762 0.42218455 0.42464021 0.29630858 0.38211182 0.45751570
#> 2 0.49515815 0.56837639 0.61126842 0.67723449 0.53361810 0.49393510
#> 3 0.66613754 0.72346942 0.64077434 0.79894534 0.98278177 1.06068250
#> 4 0.01917956 0.03056413 0.01536966 0.02135999 0.01548655 0.01596626
#> 5 0.36440322 0.60255525 0.47512525 0.52567606 0.53391825 0.56026531
#> 6 0.02298922 0.02399258 0.01890339 0.02094013 0.02303085 0.02091743
```

## Linear regression & displaying output

Now we fit all methods to the data through one function call:

``` r

set.seed(12345)
fit.ameras.linreg <- ameras(Y.gaussian~dose(V1:V10)+X1+X2, data = ameras_simulated,
                            family="gaussian", niter.BMA=5000, nburnin.BMA=1000,
                            methods=c("RC", "ERC", "MCML", "FMA", "BMA"))
#> Warning in assemble_fma_result(FMAfits = FMAfits, dosevars = dosevars, parnames
#> = parnames, : FMA is based on only 4 realizations.
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

The output is a list object with a `call` component, and one component
for each method, each being a list:

``` r

str(fit.ameras.linreg)
#> List of 15
#>  $ call              : language ameras(formula = Y.gaussian ~ dose(V1:V10) + X1 + X2, data = ameras_simulated,      family = "gaussian", methods | __truncated__ ...
#>  $ formula           :Class 'formula'  language Y.gaussian ~ dose(V1:V10) + X1 + X2
#>   .. ..- attr(*, ".Environment")=<environment: base> 
#>  $ num.rows          : int 3000
#>  $ num.rows.original : int 3000
#>  $ na.action         : NULL
#>  $ num.realizations  : int 10
#>  $ transform         :function (params, boundcheck = FALSE, ...)  
#>   ..- attr(*, "ameras.componentwise")= logi TRUE
#>  $ transform.jacobian:function (params, ...)  
#>   ..- attr(*, "ameras.componentwise")= logi TRUE
#>  $ other.args        : list()
#>  $ model             :List of 23
#>   ..$ data         :'data.frame':    3000 obs. of  23 variables:
#>   .. ..$ Y.gaussian   : num [1:3000] -0.326 -0.187 0.084 0.224 -0.463 ...
#>   .. ..$ Y.binomial   : int [1:3000] 0 1 0 0 0 0 1 0 0 0 ...
#>   .. ..$ Y.poisson    : int [1:3000] 0 0 2 0 0 0 4 1 0 0 ...
#>   .. ..$ time         : num [1:3000] 0.303 0.197 0.303 0.236 0.303 ...
#>   .. ..$ status       : num [1:3000] 0 1 0 1 0 1 0 0 1 0 ...
#>   .. ..$ setnr        : int [1:3000] 1 1 1 1 2 2 2 2 3 3 ...
#>   .. ..$ Y.clogit     : num [1:3000] 0 1 0 0 0 0 1 0 0 1 ...
#>   .. ..$ Y.multinomial: Factor w/ 3 levels "1","2","3": 3 2 2 3 3 2 1 3 1 1 ...
#>   .. ..$ X1           : int [1:3000] 0 1 0 0 1 1 0 0 1 1 ...
#>   .. ..$ X2           : int [1:3000] 0 0 0 0 0 1 0 0 0 0 ...
#>   .. ..$ M1           : int [1:3000] 0 1 1 1 0 1 0 1 1 0 ...
#>   .. ..$ M2           : int [1:3000] 1 0 0 0 0 0 1 0 0 0 ...
#>   .. ..$ V1           : num [1:3000] 0.4287 0.7332 0.7037 0.0185 0.3939 ...
#>   .. ..$ V2           : num [1:3000] 0.6154 0.3551 0.4341 0.0137 0.4009 ...
#>   .. ..$ V3           : num [1:3000] 0.4196 0.4188 1.0412 0.0273 0.6193 ...
#>   .. ..$ V4           : num [1:3000] 0.4927 0.4924 0.7988 0.0191 0.5172 ...
#>   .. ..$ V5           : num [1:3000] 0.3136 0.4952 0.6661 0.0192 0.3644 ...
#>   .. ..$ V6           : num [1:3000] 0.4222 0.5684 0.7235 0.0306 0.6026 ...
#>   .. ..$ V7           : num [1:3000] 0.4246 0.6113 0.6408 0.0154 0.4751 ...
#>   .. ..$ V8           : num [1:3000] 0.2963 0.6772 0.7989 0.0214 0.5257 ...
#>   .. ..$ V9           : num [1:3000] 0.3821 0.5336 0.9828 0.0155 0.5339 ...
#>   .. ..$ V10          : num [1:3000] 0.458 0.494 1.061 0.016 0.56 ...
#>   .. ..$ rcdose_ameras: num [1:3000] 0.4253 0.5379 0.7851 0.0197 0.4993 ...
#>   ..$ keep.data    : logi TRUE
#>   ..$ family       : chr "gaussian"
#>   ..$ dosevars     : chr [1:10] "V1" "V2" "V3" "V4" ...
#>   ..$ Y            : chr "Y.gaussian"
#>   ..$ M            : NULL
#>   ..$ M_names      : NULL
#>   ..$ modifier_info:List of 6
#>   .. ..$ source_vars    : NULL
#>   .. ..$ coding         : chr "none"
#>   .. ..$ design_vars    : NULL
#>   .. ..$ parameter_names: NULL
#>   .. ..$ group_labels   : NULL
#>   .. ..$ levels         : NULL
#>   ..$ X_formula    :Class 'formula'  language ~X1 + X2
#>   .. .. ..- attr(*, ".Environment")=<environment: base> 
#>   ..$ X_design_info:List of 3
#>   .. ..$ terms    :Classes 'terms', 'formula'  language ~X1 + X2
#>   .. .. .. ..- attr(*, "variables")= language list(X1, X2)
#>   .. .. .. ..- attr(*, "factors")= int [1:2, 1:2] 1 0 0 1
#>   .. .. .. .. ..- attr(*, "dimnames")=List of 2
#>   .. .. .. .. .. ..$ : chr [1:2] "X1" "X2"
#>   .. .. .. .. .. ..$ : chr [1:2] "X1" "X2"
#>   .. .. .. ..- attr(*, "term.labels")= chr [1:2] "X1" "X2"
#>   .. .. .. ..- attr(*, "order")= int [1:2] 1 1
#>   .. .. .. ..- attr(*, "intercept")= int 1
#>   .. .. .. ..- attr(*, "response")= int 0
#>   .. .. .. ..- attr(*, ".Environment")=<environment: 0x55ee73011d00> 
#>   .. .. .. ..- attr(*, "predvars")= language list(X1, X2)
#>   .. .. .. ..- attr(*, "dataClasses")= Named chr [1:2] "numeric" "numeric"
#>   .. .. .. .. ..- attr(*, "names")= chr [1:2] "X1" "X2"
#>   .. ..$ contrasts: NULL
#>   .. ..$ xlevels  : Named list()
#>   ..$ X_names      : chr [1:2] "X1" "X2"
#>   ..$ X            : int [1:2] 9 10
#>   ..$ na_action_fun:function (object, ...)  
#>   ..$ offset       : NULL
#>   ..$ entry        : NULL
#>   ..$ exit         : NULL
#>   ..$ status       : NULL
#>   ..$ setnr        : NULL
#>   ..$ deg          : int 1
#>   ..$ doseRRmod    : chr "ERR"
#>   ..$ loglim       : num 1e-30
#>   ..$ optim.method : chr "Nelder-Mead"
#>   ..$ control      :List of 1
#>   .. ..$ reltol: num 1e-10
#>  $ RC                :List of 7
#>   ..$ coefficients: Named num [1:5] -1.362 0.481 -0.519 1.166 1.108
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ sd          : Named num [1:5] 0.0367 0.0405 0.0497 0.0204 0.0143
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ vcov        : num [1:5, 1:5] 1.34e-03 -8.36e-04 -4.86e-04 -4.15e-04 1.55e-09 ...
#>   .. ..- attr(*, "dimnames")=List of 2
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ optim       :List of 12
#>   .. ..$ par                        : num [1:5] -1.362 0.481 -0.519 1.166 0.102
#>   .. ..$ hessian                    : num [1:5, 1:5] 2.45e+03 1.23e+03 5.12e+02 2.43e+03 2.15e-03 ...
#>   .. ..$ gradient                   : num [1:5] -0.00108 -0.01903 0.00946 0.01364 -0.01019
#>   .. ..$ gradient.max.abs           : num 0.019
#>   .. ..$ gradient.rms               : num 0.0122
#>   .. ..$ gradient.rms.scaled        : num 2.67e-06
#>   .. ..$ newton.decrement           : num 0.000943
#>   .. ..$ newton.improvement         : num 4.44e-07
#>   .. ..$ newton.improvement.relative: num 9.73e-11
#>   .. ..$ newton.step.max.abs        : num 3.02e-05
#>   .. ..$ convergence                : int 0
#>   .. ..$ counts                     : Named num [1:2] 509 1
#>   .. .. ..- attr(*, "names")= chr [1:2] "function" "gradient"
#>   ..$ loglik      : num -4563
#>   ..$ timing      :List of 3
#>   .. ..$ fit  :List of 2
#>   .. .. ..$ cpu    : num 0.408
#>   .. .. ..$ elapsed: num 0.409
#>   .. ..$ ci   :List of 2
#>   .. .. ..$ cpu    : num 0
#>   .. .. ..$ elapsed: num 0
#>   .. ..$ total:List of 2
#>   .. .. ..$ cpu    : num 0.408
#>   .. .. ..$ elapsed: num 0.409
#>   ..$ ERC         : logi FALSE
#>  $ ERC               :List of 7
#>   ..$ coefficients: Named num [1:5] -1.361 0.48 -0.519 1.165 1.106
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ sd          : Named num [1:5] 0.0366 0.0404 0.0497 0.0204 0.0142
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ vcov        : num [1:5, 1:5] 1.34e-03 -8.34e-04 -4.85e-04 -4.14e-04 1.53e-06 ...
#>   .. ..- attr(*, "dimnames")=List of 2
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ optim       :List of 12
#>   .. ..$ par                        : num [1:5] -1.361 0.48 -0.519 1.165 0.101
#>   .. ..$ hessian                    : num [1:5, 1:5] 2448.9 1232.8 513.4 2428.2 7.1 ...
#>   .. ..$ gradient                   : num [1:5] 1.13e-04 5.67e-05 -4.82e-05 2.03e-04 1.89e-03
#>   .. ..$ gradient.max.abs           : num 0.00189
#>   .. ..$ gradient.rms               : num 0.000852
#>   .. ..$ gradient.rms.scaled        : num 1.87e-07
#>   .. ..$ newton.decrement           : num 2.48e-05
#>   .. ..$ newton.improvement         : num 3.06e-10
#>   .. ..$ newton.improvement.relative: num 6.72e-14
#>   .. ..$ newton.step.max.abs        : num 3.13e-07
#>   .. ..$ convergence                : int 0
#>   .. ..$ counts                     : Named num [1:2] 546 9
#>   .. .. ..- attr(*, "names")= chr [1:2] "function" "gradient"
#>   ..$ loglik      : num -4559
#>   ..$ timing      :List of 3
#>   .. ..$ fit  :List of 2
#>   .. .. ..$ cpu    : num 627
#>   .. .. ..$ elapsed: num 246
#>   .. ..$ ci   :List of 2
#>   .. .. ..$ cpu    : num 0
#>   .. .. ..$ elapsed: num 0
#>   .. ..$ total:List of 2
#>   .. .. ..$ cpu    : num 627
#>   .. .. ..$ elapsed: num 246
#>   ..$ ERC         : logi TRUE
#>  $ MCML              :List of 6
#>   ..$ coefficients: Named num [1:5] -1.28 0.484 -0.517 1.079 1.138
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ sd          : Named num [1:5] 0.0371 0.0416 0.0511 0.0199 0.0147
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ vcov        : num [1:5, 1:5] 1.38e-03 -8.83e-04 -5.14e-04 -3.98e-04 -1.91e-08 ...
#>   .. ..- attr(*, "dimnames")=List of 2
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ optim       :List of 12
#>   .. ..$ par                        : num [1:5] -1.28 0.484 -0.517 1.079 0.129
#>   .. ..$ hessian                    : num [1:5, 1:5] 2316.337 1165.788 484.911 2300.887 -0.322 ...
#>   .. ..$ gradient                   : num [1:5] -0.000492 -0.009906 0.002233 -0.032603 0.09574
#>   .. ..$ gradient.max.abs           : num 0.0957
#>   .. ..$ gradient.rms               : num 0.0455
#>   .. ..$ gradient.rms.scaled        : num 9.78e-06
#>   .. ..$ newton.decrement           : num 0.00146
#>   .. ..$ newton.improvement         : num 1.06e-06
#>   .. ..$ newton.improvement.relative: num 2.29e-10
#>   .. ..$ newton.step.max.abs        : num 1.99e-05
#>   .. ..$ convergence                : int 0
#>   .. ..$ counts                     : Named num [1:2] 555 7
#>   .. .. ..- attr(*, "names")= chr [1:2] "function" "gradient"
#>   ..$ loglik      : num -4646
#>   ..$ timing      :List of 3
#>   .. ..$ fit  :List of 2
#>   .. .. ..$ cpu    : num 0.738
#>   .. .. ..$ elapsed: num 0.737
#>   .. ..$ ci   :List of 2
#>   .. .. ..$ cpu    : num 0
#>   .. .. ..$ elapsed: num 0
#>   .. ..$ total:List of 2
#>   .. .. ..$ cpu    : num 0.738
#>   .. .. ..$ elapsed: num 0.737
#>  $ FMA               :List of 8
#>   ..$ coefficients         : Named num [1:5] -1.28 0.484 -0.517 1.079 1.138
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ sd                   : Named num [1:5] 0.0373 0.0418 0.0512 0.0202 0.0147
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ vcov                 : num [1:5, 1:5] 1.39e-03 -8.93e-04 -5.20e-04 -4.06e-04 -8.48e-07 ...
#>   .. ..- attr(*, "dimnames")=List of 2
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ included.realizations: int [1:4] 3 4 8 9
#>   ..$ included.samples     : int 100000
#>   ..$ weights              : Named num [1:4] 2.02e-05 6.23e-04 9.94e-01 5.17e-03
#>   .. ..- attr(*, "names")= chr [1:4] "V3" "V4" "V8" "V9"
#>   ..$ samples              :'data.frame':    100000 obs. of  5 variables:
#>   .. ..$ (Intercept): num [1:100000] -1.27 -1.35 -1.3 -1.23 -1.24 ...
#>   .. ..$ X1         : num [1:100000] 0.484 0.51 0.53 0.411 0.509 ...
#>   .. ..$ X2         : num [1:100000] -0.517 -0.51 -0.484 -0.523 -0.538 ...
#>   .. ..$ dose       : num [1:100000] 1.08 1.1 1.07 1.08 1.03 ...
#>   .. ..$ sigma      : num [1:100000] 1.15 1.13 1.13 1.14 1.12 ...
#>   ..$ timing               :List of 3
#>   .. ..$ fit  :List of 2
#>   .. .. ..$ cpu    : num 1.68
#>   .. .. ..$ elapsed: num 1.61
#>   .. ..$ ci   :List of 2
#>   .. .. ..$ cpu    : num 0
#>   .. .. ..$ elapsed: num 0
#>   .. ..$ total:List of 2
#>   .. .. ..$ cpu    : num 1.68
#>   .. .. ..$ elapsed: num 1.61
#>  $ BMA               :List of 7
#>   ..$ coefficients         : Named num [1:5] -1.281 0.483 -0.516 1.08 1.139
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ sd                   : Named num [1:5] 0.0373 0.0386 0.0527 0.0205 0.0153
#>   .. ..- attr(*, "names")= chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ vcov                 : num [1:5, 1:5] 1.39e-03 -7.83e-04 -4.98e-04 -4.43e-04 -5.79e-06 ...
#>   .. ..- attr(*, "dimnames")=List of 2
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   .. .. ..$ : chr [1:5] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ Rhat                 :'data.frame':    5 obs. of  2 variables:
#>   .. ..$ Rhat : num [1:5] 1.01 1 1.01 1.01 1
#>   .. ..$ n.eff: num [1:5] 800 717 750 800 868
#>   ..$ samples              :List of 2
#>   .. ..$ chain1: num [1:400, 1:6] -1.24 -1.2 -1.26 -1.3 -1.27 ...
#>   .. .. ..- attr(*, "dimnames")=List of 2
#>   .. .. .. ..$ : NULL
#>   .. .. .. ..$ : chr [1:6] "(Intercept)" "X1" "X2" "dose" ...
#>   .. ..$ chain2: num [1:400, 1:6] -1.3 -1.3 -1.29 -1.23 -1.3 ...
#>   .. .. ..- attr(*, "dimnames")=List of 2
#>   .. .. .. ..$ : NULL
#>   .. .. .. ..$ : chr [1:6] "(Intercept)" "X1" "X2" "dose" ...
#>   ..$ included.realizations: int [1:10] 1 2 3 4 5 6 7 8 9 10
#>   ..$ timing               :List of 3
#>   .. ..$ fit  :List of 2
#>   .. .. ..$ cpu    : num 80
#>   .. .. ..$ elapsed: num 78.9
#>   .. ..$ ci   :List of 2
#>   .. .. ..$ cpu    : num 0
#>   .. .. ..$ elapsed: num 0
#>   .. ..$ total:List of 2
#>   .. .. ..$ cpu    : num 80
#>   .. .. ..$ elapsed: num 78.9
#>  - attr(*, "class")= chr "amerasfit"
```

Access the results for e.g. regression calibration as follows:

``` r

fit.ameras.linreg$RC
#> $coefficients
#> (Intercept)          X1          X2        dose       sigma 
#>  -1.3622239   0.4807463  -0.5187877   1.1660368   1.1075696 
#> 
#> $sd
#> (Intercept)          X1          X2        dose       sigma 
#>  0.03665711  0.04045137  0.04971981  0.02039612  0.01429864 
#> 
#> $vcov
#>               (Intercept)            X1            X2          dose
#> (Intercept)  1.343744e-03 -8.358763e-04 -4.863064e-04 -4.154402e-04
#> X1          -8.358763e-04  1.636314e-03 -1.376614e-05  1.526165e-05
#> X2          -4.863064e-04 -1.376614e-05  2.472060e-03 -2.443289e-05
#> dose        -4.154402e-04  1.526165e-05 -2.443289e-05  4.160019e-04
#> sigma        1.547510e-09 -1.113334e-08  8.801421e-09  2.066810e-09
#>                     sigma
#> (Intercept)  1.547510e-09
#> X1          -1.113334e-08
#> X2           8.801421e-09
#> dose         2.066810e-09
#> sigma        2.044510e-04
#> 
#> $optim
#> $optim$par
#> [1] -1.3622239  0.4807463 -0.5187877  1.1660368  0.1021681
#> 
#> $optim$hessian
#>              [,1]         [,2]        [,3]          [,4]          [,5]
#> [1,] 2.445565e+03 1.230934e+03 511.9382502 2427.17149144  2.153852e-03
#> [2,] 1.230934e+03 1.230934e+03 260.8602549 1199.43455144  3.805417e-02
#> [3,] 5.119383e+02 2.608603e+02 511.9382503  531.74442357 -1.892140e-02
#> [4,] 2.427171e+03 1.199435e+03 531.7444236 4814.95714494 -2.727097e-02
#> [5,] 2.153852e-03 3.805417e-02  -0.0189214   -0.02727097  6.000020e+03
#> 
#> $optim$gradient
#> [1] -0.001076888 -0.019027042  0.009460654  0.013635462 -0.010187664
#> 
#> $optim$gradient.max.abs
#> [1] 0.01902704
#> 
#> $optim$gradient.rms
#> [1] 0.01218529
#> 
#> $optim$gradient.rms.scaled
#> [1] 2.670265e-06
#> 
#> $optim$newton.decrement
#> [1] 0.0009425686
#> 
#> $optim$newton.improvement
#> [1] 4.442178e-07
#> 
#> $optim$newton.improvement.relative
#> [1] 9.73452e-11
#> 
#> $optim$newton.step.max.abs
#> [1] 3.01561e-05
#> 
#> $optim$convergence
#> [1] 0
#> 
#> $optim$counts
#> function gradient 
#>      509        1 
#> 
#> 
#> $loglik
#> [1] -4563.325
#> 
#> $timing
#> $timing$fit
#> $timing$fit$cpu
#> [1] 0.408
#> 
#> $timing$fit$elapsed
#> [1] 0.409
#> 
#> 
#> $timing$ci
#> $timing$ci$cpu
#> [1] 0
#> 
#> $timing$ci$elapsed
#> [1] 0
#> 
#> 
#> $timing$total
#> $timing$total$cpu
#> [1] 0.408
#> 
#> $timing$total$elapsed
#> [1] 0.409
#> 
#> 
#> 
#> $ERC
#> [1] FALSE
```

For a summary of results, use `summary` (note that `Rhat` and `n.eff`
only apply to BMA results):

``` r

summary(fit.ameras.linreg)
#> Call:
#> ameras(formula = Y.gaussian ~ dose(V1:V10) + X1 + X2, data = ameras_simulated, 
#>     family = "gaussian", methods = c("RC", "ERC", "MCML", "FMA", 
#>         "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 11 min 49.5 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   0.408 0.0   0.408
#>     ERC 626.672 0.0 626.672
#>    MCML   0.738 0.0   0.738
#>     FMA   1.685 0.0   1.685
#>     BMA  80.000 0.0  80.000
#> 
#> Summary of coefficients by method:
#> 
#>  Method        Term Estimate      SE Rhat  n.eff
#>      RC (Intercept)  -1.3622 0.03666   NA     NA
#>      RC          X1   0.4807 0.04045   NA     NA
#>      RC          X2  -0.5188 0.04972   NA     NA
#>      RC        dose   1.1660 0.02040   NA     NA
#>      RC       sigma   1.1076 0.01430   NA     NA
#>     ERC (Intercept)  -1.3611 0.03660   NA     NA
#>     ERC          X1   0.4795 0.04041   NA     NA
#>     ERC          X2  -0.5188 0.04969   NA     NA
#>     ERC        dose   1.1649 0.02038   NA     NA
#>     ERC       sigma   1.1062 0.01425   NA     NA
#>    MCML (Intercept)  -1.2803 0.03714   NA     NA
#>    MCML          X1   0.4837 0.04156   NA     NA
#>    MCML          X2  -0.5171 0.05108   NA     NA
#>    MCML        dose   1.0790 0.01993   NA     NA
#>    MCML       sigma   1.1378 0.01469   NA     NA
#>     FMA (Intercept)  -1.2803 0.03732   NA     NA
#>     FMA          X1   0.4837 0.04181   NA     NA
#>     FMA          X2  -0.5173 0.05124   NA     NA
#>     FMA        dose   1.0792 0.02015   NA     NA
#>     FMA       sigma   1.1377 0.01467   NA     NA
#>     BMA (Intercept)  -1.2810 0.03733 1.01 800.00
#>     BMA          X1   0.4827 0.03865 1.00 717.00
#>     BMA          X2  -0.5159 0.05268 1.01 750.00
#>     BMA        dose   1.0799 0.02048 1.01 800.00
#>     BMA       sigma   1.1391 0.01525 1.00 868.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

To extract model coefficients and compare between methods, use `coef`:

``` r

coef(fit.ameras.linreg)
#>                     RC        ERC       MCML        FMA        BMA
#> (Intercept) -1.3622239 -1.3610557 -1.2802532 -1.2803270 -1.2809953
#> X1           0.4807463  0.4795308  0.4836506  0.4836875  0.4827281
#> X2          -0.5187877 -0.5188299 -0.5171452 -0.5173177 -0.5158568
#> dose         1.1660368  1.1649227  1.0790214  1.0791942  1.0798948
#> sigma        1.1075696  1.1062486  1.1377732  1.1377311  1.1391308
```

To produce traceplots and density plots for BMA results, use
`traceplot`:

``` r

traceplot(fit.ameras.linreg)
```

![](modelfitting_files/figure-html/unnamed-chunk-7-1.png)![](modelfitting_files/figure-html/unnamed-chunk-7-2.png)

## Logistic regression

To fit a logistic regression model, the syntax is very similar. However,
`ameras` offers three functional forms for modeling the exposure-outcome
relationship. Here, we will illustrate the standard exponential
relationship `model="EXP"`. For more information, see the vignette
[Relative risk
models](https://ameras.sanderroberti.com/articles/relativeriskmodels.md).

First, we fit models including a quadratic exposure term by setting
`deg=2`.

``` r

set.seed(33521)
fit.ameras.logreg <- ameras(Y.binomial~dose(V1:V10, deg=2, model="EXP")+X1+X2, 
                            data = ameras_simulated, family="binomial",
                            methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                            niter.BMA = 5000, nburnin.BMA = 1000)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> Warning in ameras.bma(family = family, dosevars = dosevars, data = data, :
#> Potential problems with MCMC convergence, consider using longer chains
```

``` r

summary(fit.ameras.logreg)
#> Call:
#> ameras(formula = Y.binomial ~ dose(V1:V10, deg = 2, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "binomial", methods = c("RC", 
#>     "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 9 min 19 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   0.387 0.0   0.387
#>     ERC 488.854 0.0 488.854
#>    MCML   1.112 0.0   1.112
#>     FMA   2.953 0.0   2.953
#>     BMA  65.645 0.0  65.645
#> 
#> Summary of coefficients by method:
#> 
#>  Method         Term Estimate      SE Rhat   n.eff
#>      RC  (Intercept) -0.94461 0.08409   NA      NA
#>      RC           X1  0.44552 0.07667   NA      NA
#>      RC           X2 -0.33376 0.09601   NA      NA
#>      RC         dose  0.37904 0.10388   NA      NA
#>      RC dose_squared  0.01943 0.02750   NA      NA
#>     ERC  (Intercept) -0.93189 0.08533   NA      NA
#>     ERC           X1  0.44998 0.07678   NA      NA
#>     ERC           X2 -0.33924 0.09614   NA      NA
#>     ERC         dose  0.33858 0.10745   NA      NA
#>     ERC dose_squared  0.03528 0.02841   NA      NA
#>    MCML  (Intercept) -0.91147 0.08356   NA      NA
#>    MCML           X1  0.44619 0.07674   NA      NA
#>    MCML           X2 -0.34431 0.09625   NA      NA
#>    MCML         dose  0.31654 0.10412   NA      NA
#>    MCML dose_squared  0.03800 0.02774   NA      NA
#>     FMA  (Intercept) -0.91244 0.08386   NA      NA
#>     FMA           X1  0.44619 0.07686   NA      NA
#>     FMA           X2 -0.34400 0.09627   NA      NA
#>     FMA         dose  0.31871 0.10523   NA      NA
#>     FMA dose_squared  0.03735 0.02816   NA      NA
#>     BMA  (Intercept) -0.90779 0.08101 1.03  214.00
#>     BMA           X1  0.44552 0.07775 1.01  370.00
#>     BMA           X2 -0.34361 0.09652 1.00 1242.00
#>     BMA         dose  0.30658 0.09894 1.08   92.00
#>     BMA dose_squared  0.04134 0.02564 1.11  105.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.logreg)
#>                       RC         ERC        MCML         FMA         BMA
#> (Intercept)  -0.94461327 -0.93188863 -0.91146831 -0.91243544 -0.90778810
#> X1            0.44552273  0.44997904  0.44619209  0.44619391  0.44552058
#> X2           -0.33375991 -0.33923955 -0.34430935 -0.34400234 -0.34360534
#> dose          0.37904346  0.33857980  0.31654277  0.31870705  0.30657532
#> dose_squared  0.01943381  0.03528262  0.03799845  0.03735107  0.04134337
```

Without the quadratic term (`deg=1`):

``` r

set.seed(3521216)
fit.ameras.logreg.lin <- ameras(Y.binomial~dose(V1:V10, deg=1, model="EXP")+X1+X2,  
                                data = ameras_simulated, family="binomial",
                                methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                                niter.BMA = 5000, nburnin.BMA = 1000)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.logreg.lin)
#> Call:
#> ameras(formula = Y.binomial ~ dose(V1:V10, deg = 1, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "binomial", methods = c("RC", 
#>     "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 7 min 42.9 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   0.180 0.0   0.180
#>     ERC 399.797 0.0 399.797
#>    MCML   0.695 0.0   0.695
#>     FMA   1.656 0.0   1.656
#>     BMA  60.527 0.0  60.527
#> 
#> Summary of coefficients by method:
#> 
#>  Method        Term Estimate      SE Rhat  n.eff
#>      RC (Intercept)  -0.9760 0.07190   NA     NA
#>      RC          X1   0.4460 0.07667   NA     NA
#>      RC          X2  -0.3359 0.09596   NA     NA
#>      RC        dose   0.4471 0.04101   NA     NA
#>     ERC (Intercept)  -0.9898 0.07216   NA     NA
#>     ERC          X1   0.4533 0.07667   NA     NA
#>     ERC          X2  -0.3437 0.09609   NA     NA
#>     ERC        dose   0.4632 0.04086   NA     NA
#>    MCML (Intercept)  -0.9725 0.07154   NA     NA
#>    MCML          X1   0.4469 0.07674   NA     NA
#>    MCML          X2  -0.3467 0.09618   NA     NA
#>    MCML        dose   0.4498 0.04105   NA     NA
#>     FMA (Intercept)  -0.9725 0.07138   NA     NA
#>     FMA          X1   0.4472 0.07664   NA     NA
#>     FMA          X2  -0.3465 0.09602   NA     NA
#>     FMA        dose   0.4497 0.04101   NA     NA
#>     BMA (Intercept)  -0.9791 0.06869 1.03 386.00
#>     BMA          X1   0.4555 0.07669 1.00 482.00
#>     BMA          X2  -0.3486 0.09589 1.02 882.00
#>     BMA        dose   0.4523 0.04042 1.03 518.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.logreg.lin)
#>                     RC        ERC       MCML        FMA        BMA
#> (Intercept) -0.9759817 -0.9897555 -0.9724854 -0.9725462 -0.9791394
#> X1           0.4459778  0.4533083  0.4468997  0.4471557  0.4555060
#> X2          -0.3358992 -0.3436867 -0.3467298 -0.3465319 -0.3485601
#> dose         0.4471346  0.4632116  0.4497526  0.4497072  0.4522620
```

## Poisson regression

For Poisson regression, an offset can be optionally used by including an
`offset` term in the formula, e.g., `Y~dose(V1:V10)+X1+offset(PYR)`.
Here, we show models without using an offset, first including a
quadratic exposure term:

``` r

set.seed(332101)
fit.ameras.poisson <- ameras(Y.poisson~dose(V1:V10, deg=2, model="EXP")+X1+X2, 
                             data = ameras_simulated, family="poisson",
                             methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                             niter.BMA = 5000, nburnin.BMA = 1000)
#> warning: logProb of data node Y[17]: logProb less than -1e12.
#> warning: logProb of data node Y[676]: logProb less than -1e12.
#> warning: logProb of data node Y[1566]: logProb less than -1e12.
#> warning: logProb of data node Y[1635]: logProb less than -1e12.
#> warning: logProb of data node Y[1755]: logProb less than -1e12.
#> warning: logProb of data node Y[2021]: logProb less than -1e12.
#> warning: logProb of data node Y[2395]: logProb less than -1e12.
#> warning: logProb of data node Y[2407]: logProb less than -1e12.
#> warning: logProb of data node Y[2715]: logProb less than -1e12.
#> warning: logProb of data node Y[2733]: logProb less than -1e12.
#> warning: logProb of data node Y[2907]: logProb less than -1e12.
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> warning: logProb of data node Y[7]: logProb less than -1e12.
#> warning: logProb of data node Y[17]: logProb less than -1e12.
#> warning: logProb of data node Y[41]: logProb less than -1e12.
#> warning: logProb of data node Y[46]: logProb less than -1e12.
#> warning: logProb of data node Y[341]: logProb less than -1e12.
#> warning: logProb of data node Y[370]: logProb less than -1e12.
#> warning: logProb of data node Y[420]: logProb less than -1e12.
#> warning: logProb of data node Y[432]: logProb less than -1e12.
#> warning: logProb of data node Y[433]: logProb less than -1e12.
#> warning: logProb of data node Y[509]: logProb less than -1e12.
#> warning: logProb of data node Y[620]: logProb less than -1e12.
#> warning: logProb of data node Y[627]: logProb less than -1e12.
#> warning: logProb of data node Y[676]: logProb less than -1e12.
#> warning: logProb of data node Y[716]: logProb less than -1e12.
#> warning: logProb of data node Y[749]: logProb less than -1e12.
#> warning: logProb of data node Y[833]: logProb less than -1e12.
#> warning: logProb of data node Y[839]: logProb less than -1e12.
#> warning: logProb of data node Y[873]: logProb less than -1e12.
#> warning: logProb of data node Y[1002]: logProb less than -1e12.
#> warning: logProb of data node Y[1009]: logProb less than -1e12.
#> warning: logProb of data node Y[1037]: logProb less than -1e12.
#> warning: logProb of data node Y[1070]: logProb less than -1e12.
#> warning: logProb of data node Y[1081]: logProb less than -1e12.
#> warning: logProb of data node Y[1210]: logProb less than -1e12.
#> warning: logProb of data node Y[1247]: logProb less than -1e12.
#> warning: logProb of data node Y[1319]: logProb less than -1e12.
#> warning: logProb of data node Y[1357]: logProb less than -1e12.
#> warning: logProb of data node Y[1517]: logProb less than -1e12.
#> warning: logProb of data node Y[1523]: logProb less than -1e12.
#> warning: logProb of data node Y[1566]: logProb less than -1e12.
#> warning: logProb of data node Y[1572]: logProb less than -1e12.
#> warning: logProb of data node Y[1635]: logProb less than -1e12.
#> warning: logProb of data node Y[1661]: logProb less than -1e12.
#> warning: logProb of data node Y[1664]: logProb less than -1e12.
#> warning: logProb of data node Y[1693]: logProb less than -1e12.
#> warning: logProb of data node Y[1755]: logProb less than -1e12.
#> warning: logProb of data node Y[1836]: logProb less than -1e12.
#> warning: logProb of data node Y[1838]: logProb less than -1e12.
#> warning: logProb of data node Y[1888]: logProb less than -1e12.
#> warning: logProb of data node Y[1948]: logProb less than -1e12.
#> warning: logProb of data node Y[1972]: logProb less than -1e12.
#> warning: logProb of data node Y[1979]: logProb less than -1e12.
#> warning: logProb of data node Y[1991]: logProb less than -1e12.
#> warning: logProb of data node Y[1997]: logProb less than -1e12.
#> warning: logProb of data node Y[2009]: logProb less than -1e12.
#> warning: logProb of data node Y[2021]: logProb less than -1e12.
#> warning: logProb of data node Y[2089]: logProb less than -1e12.
#> warning: logProb of data node Y[2101]: logProb less than -1e12.
#> warning: logProb of data node Y[2129]: logProb less than -1e12.
#> warning: logProb of data node Y[2208]: logProb less than -1e12.
#> warning: logProb of data node Y[2237]: logProb less than -1e12.
#> warning: logProb of data node Y[2339]: logProb less than -1e12.
#> warning: logProb of data node Y[2395]: logProb less than -1e12.
#> warning: logProb of data node Y[2463]: logProb less than -1e12.
#> warning: logProb of data node Y[2490]: logProb less than -1e12.
#> warning: logProb of data node Y[2495]: logProb less than -1e12.
#> warning: logProb of data node Y[2524]: logProb less than -1e12.
#> warning: logProb of data node Y[2530]: logProb less than -1e12.
#> warning: logProb of data node Y[2559]: logProb less than -1e12.
#> warning: logProb of data node Y[2655]: logProb less than -1e12.
#> warning: logProb of data node Y[2671]: logProb less than -1e12.
#> warning: logProb of data node Y[2688]: logProb less than -1e12.
#> warning: logProb of data node Y[2715]: logProb less than -1e12.
#> warning: logProb of data node Y[2728]: logProb less than -1e12.
#> warning: logProb of data node Y[2733]: logProb less than -1e12.
#> warning: logProb of data node Y[2747]: logProb less than -1e12.
#> warning: logProb of data node Y[2774]: logProb less than -1e12.
#> warning: logProb of data node Y[2787]: logProb less than -1e12.
#> warning: logProb of data node Y[2824]: logProb less than -1e12.
#> warning: logProb of data node Y[2838]: logProb less than -1e12.
#> warning: logProb of data node Y[2886]: logProb less than -1e12.
#> warning: logProb of data node Y[2907]: logProb less than -1e12.
#> warning: logProb of data node Y[2937]: logProb less than -1e12.
#> warning: logProb of data node Y[2971]: logProb less than -1e12.
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> Warning in ameras.bma(family = family, dosevars = dosevars, data = data, :
#> Potential problems with MCMC convergence, consider using longer chains
```

``` r

summary(fit.ameras.poisson)
#> Call:
#> ameras(formula = Y.poisson ~ dose(V1:V10, deg = 2, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "poisson", methods = c("RC", 
#>     "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 1 min 18.9 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method    Fit  CI  Total
#>      RC  0.391 0.0  0.391
#>     ERC  1.556 0.0  1.556
#>    MCML  1.355 0.0  1.355
#>     FMA  3.366 0.0  3.366
#>     BMA 72.203 0.0 72.203
#> 
#> Summary of coefficients by method:
#> 
#>  Method         Term Estimate       SE Rhat  n.eff
#>      RC  (Intercept) -1.09456 0.048655   NA     NA
#>      RC           X1  0.49070 0.041922   NA     NA
#>      RC           X2 -0.37625 0.055638   NA     NA
#>      RC         dose  0.61976 0.040375   NA     NA
#>      RC dose_squared -0.03849 0.007566   NA     NA
#>     ERC  (Intercept) -1.09068 0.048474   NA     NA
#>     ERC           X1  0.49180 0.042008   NA     NA
#>     ERC           X2 -0.37855 0.055639   NA     NA
#>     ERC         dose  0.61138 0.039328   NA     NA
#>     ERC dose_squared -0.03626 0.007177   NA     NA
#>    MCML  (Intercept) -1.07519 0.046954   NA     NA
#>    MCML           X1  0.49897 0.041918   NA     NA
#>    MCML           X2 -0.37711 0.055643   NA     NA
#>    MCML         dose  0.60089 0.034218   NA     NA
#>    MCML dose_squared -0.03644 0.005719   NA     NA
#>     FMA  (Intercept) -1.07542 0.047056   NA     NA
#>     FMA           X1  0.49896 0.041800   NA     NA
#>     FMA           X2 -0.37716 0.055480   NA     NA
#>     FMA         dose  0.60138 0.035163   NA     NA
#>     FMA dose_squared -0.03656 0.005998   NA     NA
#>     BMA  (Intercept) -1.07799 0.047700 1.01 214.00
#>     BMA           X1  0.49992 0.043816 1.00 417.00
#>     BMA           X2 -0.37653 0.054501 1.00 720.00
#>     BMA         dose  0.60364 0.034757 1.04  84.00
#>     BMA dose_squared -0.03708 0.006049 1.06  94.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.poisson)
#>                       RC         ERC        MCML         FMA         BMA
#> (Intercept)  -1.09455980 -1.09068092 -1.07519346 -1.07541780 -1.07799473
#> X1            0.49070108  0.49179875  0.49897425  0.49896042  0.49992168
#> X2           -0.37624508 -0.37854805 -0.37711401 -0.37715570 -0.37653372
#> dose          0.61975742  0.61138406  0.60089474  0.60137902  0.60363665
#> dose_squared -0.03849039 -0.03626348 -0.03643505 -0.03656298 -0.03707947
```

Without the quadratic term (`deg=1`):

``` r

set.seed(24252)
fit.ameras.poisson.lin <- ameras(Y.poisson~dose(V1:V10, deg=1, model="EXP")+X1+X2, 
                                 data = ameras_simulated, family="poisson",
                                 methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                                 niter.BMA = 5000, nburnin.BMA = 1000)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.poisson.lin)
#> Call:
#> ameras(formula = Y.poisson ~ dose(V1:V10, deg = 1, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "poisson", methods = c("RC", 
#>     "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 1 min 11.2 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method    Fit  CI  Total
#>      RC  0.212 0.0  0.212
#>     ERC  1.213 0.0  1.213
#>    MCML  0.679 0.0  0.679
#>     FMA  1.959 0.0  1.959
#>     BMA 67.088 0.0 67.088
#> 
#> Summary of coefficients by method:
#> 
#>  Method        Term Estimate      SE Rhat  n.eff
#>      RC (Intercept)  -0.9650 0.04127   NA     NA
#>      RC          X1   0.5054 0.04195   NA     NA
#>      RC          X2  -0.3640 0.05560   NA     NA
#>      RC        dose   0.4204 0.01346   NA     NA
#>     ERC (Intercept)  -0.9667 0.04134   NA     NA
#>     ERC          X1   0.5049 0.04202   NA     NA
#>     ERC          X2  -0.3667 0.05559   NA     NA
#>     ERC        dose   0.4222 0.01361   NA     NA
#>    MCML (Intercept)  -0.9173 0.04048   NA     NA
#>    MCML          X1   0.5129 0.04231   NA     NA
#>    MCML          X2  -0.3579 0.05582   NA     NA
#>    MCML        dose   0.3823 0.01231   NA     NA
#>     FMA (Intercept)  -0.9174 0.04044   NA     NA
#>     FMA          X1   0.5121 0.04257   NA     NA
#>     FMA          X2  -0.3584 0.05587   NA     NA
#>     FMA        dose   0.3826 0.01255   NA     NA
#>     BMA (Intercept)  -0.9176 0.03962 1.00 311.00
#>     BMA          X1   0.5086 0.04094 1.00 457.00
#>     BMA          X2  -0.3622 0.05604 1.00 694.00
#>     BMA        dose   0.3828 0.01287 1.00 415.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.poisson.lin)
#>                     RC        ERC       MCML        FMA        BMA
#> (Intercept) -0.9649529 -0.9666735 -0.9173445 -0.9173789 -0.9175622
#> X1           0.5054270  0.5049256  0.5129102  0.5120522  0.5086146
#> X2          -0.3639707 -0.3666592 -0.3579466 -0.3583937 -0.3621559
#> dose         0.4204226  0.4222084  0.3822723  0.3826305  0.3827546
```

## Proportional hazards regression

Proportional hazards regression uses syntax similar to the `survival`
package, with models specified using formulas with `Surv(exit, status)`
or `Surv(entry, exit, status)` on the left-hand side. Note that BMA fits
a piecewise constant baseline hazard `h0` as the proportional hazards
model is not directly supported. By default, the observed time interval
is divided into 10 intervals using quantiles of the observed event times
among cases. The number of such intervals can be specified through the
`prophaz.numints.BMA` argument. The BMA output contains the
`prophaz.numints.BMA+1` cutpoints defining the intervals in addition to
`h0`.

Again, we first fit models including a quadratic exposure term by
setting `deg=2`.

``` r

set.seed(332120000)
fit.ameras.prophaz <- ameras(Surv(time, status)~
                               dose(V1:V10, deg=2, model="EXP")+X1+X2, 
                             data = ameras_simulated, family="prophaz",
                             methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                             niter.BMA = 5000, nburnin.BMA = 1000)
#> Warning in assemble_frequentist_fit_result(fit = fit, parnames = parnames, :
#> Hessian was not invertible or inverse was not positive definite, variance
#> matrix could not be obtained
#> warning: logProb of data node zeros[7]: logProb less than -1e12.
#> warning: logProb of data node zeros[17]: logProb less than -1e12.
#> warning: logProb of data node zeros[41]: logProb less than -1e12.
#> warning: logProb of data node zeros[46]: logProb less than -1e12.
#> warning: logProb of data node zeros[52]: logProb less than -1e12.
#> warning: logProb of data node zeros[58]: logProb less than -1e12.
#> warning: logProb of data node zeros[71]: logProb less than -1e12.
#> warning: logProb of data node zeros[157]: logProb less than -1e12.
#> warning: logProb of data node zeros[166]: logProb less than -1e12.
#> warning: logProb of data node zeros[175]: logProb less than -1e12.
#> warning: logProb of data node zeros[178]: logProb less than -1e12.
#> warning: logProb of data node zeros[212]: logProb less than -1e12.
#> warning: logProb of data node zeros[238]: logProb less than -1e12.
#> warning: logProb of data node zeros[243]: logProb less than -1e12.
#> warning: logProb of data node zeros[246]: logProb less than -1e12.
#> warning: logProb of data node zeros[247]: logProb less than -1e12.
#> warning: logProb of data node zeros[260]: logProb less than -1e12.
#> warning: logProb of data node zeros[261]: logProb less than -1e12.
#> warning: logProb of data node zeros[263]: logProb less than -1e12.
#> warning: logProb of data node zeros[267]: logProb less than -1e12.
#> warning: logProb of data node zeros[270]: logProb less than -1e12.
#> warning: logProb of data node zeros[278]: logProb less than -1e12.
#> warning: logProb of data node zeros[311]: logProb less than -1e12.
#> warning: logProb of data node zeros[335]: logProb less than -1e12.
#> warning: logProb of data node zeros[341]: logProb less than -1e12.
#> warning: logProb of data node zeros[348]: logProb less than -1e12.
#> warning: logProb of data node zeros[352]: logProb less than -1e12.
#> warning: logProb of data node zeros[370]: logProb less than -1e12.
#> warning: logProb of data node zeros[372]: logProb less than -1e12.
#> warning: logProb of data node zeros[378]: logProb less than -1e12.
#> warning: logProb of data node zeros[386]: logProb less than -1e12.
#> warning: logProb of data node zeros[420]: logProb less than -1e12.
#> warning: logProb of data node zeros[432]: logProb less than -1e12.
#> warning: logProb of data node zeros[433]: logProb less than -1e12.
#> warning: logProb of data node zeros[438]: logProb less than -1e12.
#> warning: logProb of data node zeros[440]: logProb less than -1e12.
#> warning: logProb of data node zeros[449]: logProb less than -1e12.
#> warning: logProb of data node zeros[450]: logProb less than -1e12.
#> warning: logProb of data node zeros[458]: logProb less than -1e12.
#> warning: logProb of data node zeros[508]: logProb less than -1e12.
#> warning: logProb of data node zeros[509]: logProb less than -1e12.
#> warning: logProb of data node zeros[528]: logProb less than -1e12.
#> warning: logProb of data node zeros[535]: logProb less than -1e12.
#> warning: logProb of data node zeros[546]: logProb less than -1e12.
#> warning: logProb of data node zeros[547]: logProb less than -1e12.
#> warning: logProb of data node zeros[552]: logProb less than -1e12.
#> warning: logProb of data node zeros[554]: logProb less than -1e12.
#> warning: logProb of data node zeros[577]: logProb less than -1e12.
#> warning: logProb of data node zeros[608]: logProb less than -1e12.
#> warning: logProb of data node zeros[611]: logProb less than -1e12.
#> warning: logProb of data node zeros[620]: logProb less than -1e12.
#> warning: logProb of data node zeros[627]: logProb less than -1e12.
#> warning: logProb of data node zeros[631]: logProb less than -1e12.
#> warning: logProb of data node zeros[656]: logProb less than -1e12.
#> warning: logProb of data node zeros[661]: logProb less than -1e12.
#> warning: logProb of data node zeros[676]: logProb less than -1e12.
#> warning: logProb of data node zeros[684]: logProb less than -1e12.
#> warning: logProb of data node zeros[698]: logProb less than -1e12.
#> warning: logProb of data node zeros[714]: logProb less than -1e12.
#> warning: logProb of data node zeros[716]: logProb less than -1e12.
#> warning: logProb of data node zeros[727]: logProb less than -1e12.
#> warning: logProb of data node zeros[749]: logProb less than -1e12.
#> warning: logProb of data node zeros[806]: logProb less than -1e12.
#> warning: logProb of data node zeros[809]: logProb less than -1e12.
#> warning: logProb of data node zeros[821]: logProb less than -1e12.
#> warning: logProb of data node zeros[833]: logProb less than -1e12.
#> warning: logProb of data node zeros[839]: logProb less than -1e12.
#> warning: logProb of data node zeros[864]: logProb less than -1e12.
#> warning: logProb of data node zeros[873]: logProb less than -1e12.
#> warning: logProb of data node zeros[910]: logProb less than -1e12.
#> warning: logProb of data node zeros[962]: logProb less than -1e12.
#> warning: logProb of data node zeros[971]: logProb less than -1e12.
#> warning: logProb of data node zeros[1002]: logProb less than -1e12.
#> warning: logProb of data node zeros[1004]: logProb less than -1e12.
#> warning: logProb of data node zeros[1009]: logProb less than -1e12.
#> warning: logProb of data node zeros[1014]: logProb less than -1e12.
#> warning: logProb of data node zeros[1036]: logProb less than -1e12.
#> warning: logProb of data node zeros[1040]: logProb less than -1e12.
#> warning: logProb of data node zeros[1052]: logProb less than -1e12.
#> warning: logProb of data node zeros[1070]: logProb less than -1e12.
#> warning: logProb of data node zeros[1074]: logProb less than -1e12.
#> warning: logProb of data node zeros[1076]: logProb less than -1e12.
#> warning: logProb of data node zeros[1081]: logProb less than -1e12.
#> warning: logProb of data node zeros[1116]: logProb less than -1e12.
#> warning: logProb of data node zeros[1122]: logProb less than -1e12.
#> warning: logProb of data node zeros[1137]: logProb less than -1e12.
#> warning: logProb of data node zeros[1151]: logProb less than -1e12.
#> warning: logProb of data node zeros[1179]: logProb less than -1e12.
#> warning: logProb of data node zeros[1187]: logProb less than -1e12.
#> warning: logProb of data node zeros[1208]: logProb less than -1e12.
#> warning: logProb of data node zeros[1214]: logProb less than -1e12.
#> warning: logProb of data node zeros[1245]: logProb less than -1e12.
#> warning: logProb of data node zeros[1247]: logProb less than -1e12.
#> warning: logProb of data node zeros[1282]: logProb less than -1e12.
#> warning: logProb of data node zeros[1296]: logProb less than -1e12.
#> warning: logProb of data node zeros[1300]: logProb less than -1e12.
#> warning: logProb of data node zeros[1319]: logProb less than -1e12.
#> warning: logProb of data node zeros[1322]: logProb less than -1e12.
#> warning: logProb of data node zeros[1327]: logProb less than -1e12.
#> warning: logProb of data node zeros[1340]: logProb less than -1e12.
#> warning: logProb of data node zeros[1354]: logProb less than -1e12.
#> warning: logProb of data node zeros[1357]: logProb less than -1e12.
#> warning: logProb of data node zeros[1368]: logProb less than -1e12.
#> warning: logProb of data node zeros[1373]: logProb less than -1e12.
#> warning: logProb of data node zeros[1375]: logProb less than -1e12.
#> warning: logProb of data node zeros[1406]: logProb less than -1e12.
#> warning: logProb of data node zeros[1425]: logProb less than -1e12.
#> warning: logProb of data node zeros[1449]: logProb less than -1e12.
#> warning: logProb of data node zeros[1464]: logProb less than -1e12.
#> warning: logProb of data node zeros[1470]: logProb less than -1e12.
#> warning: logProb of data node zeros[1475]: logProb less than -1e12.
#> warning: logProb of data node zeros[1480]: logProb less than -1e12.
#> warning: logProb of data node zeros[1492]: logProb less than -1e12.
#> warning: logProb of data node zeros[1496]: logProb less than -1e12.
#> warning: logProb of data node zeros[1517]: logProb less than -1e12.
#> warning: logProb of data node zeros[1524]: logProb less than -1e12.
#> warning: logProb of data node zeros[1527]: logProb less than -1e12.
#> warning: logProb of data node zeros[1541]: logProb less than -1e12.
#> warning: logProb of data node zeros[1553]: logProb less than -1e12.
#> warning: logProb of data node zeros[1566]: logProb less than -1e12.
#> warning: logProb of data node zeros[1569]: logProb less than -1e12.
#> warning: logProb of data node zeros[1572]: logProb less than -1e12.
#> warning: logProb of data node zeros[1588]: logProb less than -1e12.
#> warning: logProb of data node zeros[1603]: logProb less than -1e12.
#> warning: logProb of data node zeros[1617]: logProb less than -1e12.
#> warning: logProb of data node zeros[1635]: logProb less than -1e12.
#> warning: logProb of data node zeros[1661]: logProb less than -1e12.
#> warning: logProb of data node zeros[1663]: logProb less than -1e12.
#> warning: logProb of data node zeros[1664]: logProb less than -1e12.
#> warning: logProb of data node zeros[1693]: logProb less than -1e12.
#> warning: logProb of data node zeros[1716]: logProb less than -1e12.
#> warning: logProb of data node zeros[1755]: logProb less than -1e12.
#> warning: logProb of data node zeros[1768]: logProb less than -1e12.
#> warning: logProb of data node zeros[1783]: logProb less than -1e12.
#> warning: logProb of data node zeros[1796]: logProb less than -1e12.
#> warning: logProb of data node zeros[1807]: logProb less than -1e12.
#> warning: logProb of data node zeros[1818]: logProb less than -1e12.
#> warning: logProb of data node zeros[1836]: logProb less than -1e12.
#> warning: logProb of data node zeros[1838]: logProb less than -1e12.
#> warning: logProb of data node zeros[1851]: logProb less than -1e12.
#> warning: logProb of data node zeros[1888]: logProb less than -1e12.
#> warning: logProb of data node zeros[1900]: logProb less than -1e12.
#> warning: logProb of data node zeros[1921]: logProb less than -1e12.
#> warning: logProb of data node zeros[1930]: logProb less than -1e12.
#> warning: logProb of data node zeros[1948]: logProb less than -1e12.
#> warning: logProb of data node zeros[1968]: logProb less than -1e12.
#> warning: logProb of data node zeros[1971]: logProb less than -1e12.
#> warning: logProb of data node zeros[1972]: logProb less than -1e12.
#> warning: logProb of data node zeros[1979]: logProb less than -1e12.
#> warning: logProb of data node zeros[1983]: logProb less than -1e12.
#> warning: logProb of data node zeros[1991]: logProb less than -1e12.
#> warning: logProb of data node zeros[1997]: logProb less than -1e12.
#> warning: logProb of data node zeros[2021]: logProb less than -1e12.
#> warning: logProb of data node zeros[2035]: logProb less than -1e12.
#> warning: logProb of data node zeros[2054]: logProb less than -1e12.
#> warning: logProb of data node zeros[2087]: logProb less than -1e12.
#> warning: logProb of data node zeros[2089]: logProb less than -1e12.
#> warning: logProb of data node zeros[2101]: logProb less than -1e12.
#> warning: logProb of data node zeros[2112]: logProb less than -1e12.
#> warning: logProb of data node zeros[2129]: logProb less than -1e12.
#> warning: logProb of data node zeros[2131]: logProb less than -1e12.
#> warning: logProb of data node zeros[2134]: logProb less than -1e12.
#> warning: logProb of data node zeros[2156]: logProb less than -1e12.
#> warning: logProb of data node zeros[2198]: logProb less than -1e12.
#> warning: logProb of data node zeros[2208]: logProb less than -1e12.
#> warning: logProb of data node zeros[2216]: logProb less than -1e12.
#> warning: logProb of data node zeros[2227]: logProb less than -1e12.
#> warning: logProb of data node zeros[2237]: logProb less than -1e12.
#> warning: logProb of data node zeros[2239]: logProb less than -1e12.
#> warning: logProb of data node zeros[2255]: logProb less than -1e12.
#> warning: logProb of data node zeros[2294]: logProb less than -1e12.
#> warning: logProb of data node zeros[2312]: logProb less than -1e12.
#> warning: logProb of data node zeros[2338]: logProb less than -1e12.
#> warning: logProb of data node zeros[2339]: logProb less than -1e12.
#> warning: logProb of data node zeros[2360]: logProb less than -1e12.
#> warning: logProb of data node zeros[2368]: logProb less than -1e12.
#> warning: logProb of data node zeros[2373]: logProb less than -1e12.
#> warning: logProb of data node zeros[2395]: logProb less than -1e12.
#> warning: logProb of data node zeros[2398]: logProb less than -1e12.
#> warning: logProb of data node zeros[2407]: logProb less than -1e12.
#> warning: logProb of data node zeros[2409]: logProb less than -1e12.
#> warning: logProb of data node zeros[2413]: logProb less than -1e12.
#> warning: logProb of data node zeros[2422]: logProb less than -1e12.
#> warning: logProb of data node zeros[2444]: logProb less than -1e12.
#> warning: logProb of data node zeros[2452]: logProb less than -1e12.
#> warning: logProb of data node zeros[2463]: logProb less than -1e12.
#> warning: logProb of data node zeros[2475]: logProb less than -1e12.
#> warning: logProb of data node zeros[2478]: logProb less than -1e12.
#> warning: logProb of data node zeros[2490]: logProb less than -1e12.
#> warning: logProb of data node zeros[2495]: logProb less than -1e12.
#> warning: logProb of data node zeros[2524]: logProb less than -1e12.
#> warning: logProb of data node zeros[2530]: logProb less than -1e12.
#> warning: logProb of data node zeros[2559]: logProb less than -1e12.
#> warning: logProb of data node zeros[2562]: logProb less than -1e12.
#> warning: logProb of data node zeros[2573]: logProb less than -1e12.
#> warning: logProb of data node zeros[2605]: logProb less than -1e12.
#> warning: logProb of data node zeros[2617]: logProb less than -1e12.
#> warning: logProb of data node zeros[2655]: logProb less than -1e12.
#> warning: logProb of data node zeros[2665]: logProb less than -1e12.
#> warning: logProb of data node zeros[2671]: logProb less than -1e12.
#> warning: logProb of data node zeros[2684]: logProb less than -1e12.
#> warning: logProb of data node zeros[2686]: logProb less than -1e12.
#> warning: logProb of data node zeros[2688]: logProb less than -1e12.
#> warning: logProb of data node zeros[2694]: logProb less than -1e12.
#> warning: logProb of data node zeros[2715]: logProb less than -1e12.
#> warning: logProb of data node zeros[2723]: logProb less than -1e12.
#> warning: logProb of data node zeros[2728]: logProb less than -1e12.
#> warning: logProb of data node zeros[2733]: logProb less than -1e12.
#> warning: logProb of data node zeros[2743]: logProb less than -1e12.
#> warning: logProb of data node zeros[2747]: logProb less than -1e12.
#> warning: logProb of data node zeros[2757]: logProb less than -1e12.
#> warning: logProb of data node zeros[2771]: logProb less than -1e12.
#> warning: logProb of data node zeros[2774]: logProb less than -1e12.
#> warning: logProb of data node zeros[2787]: logProb less than -1e12.
#> warning: logProb of data node zeros[2807]: logProb less than -1e12.
#> warning: logProb of data node zeros[2813]: logProb less than -1e12.
#> warning: logProb of data node zeros[2824]: logProb less than -1e12.
#> warning: logProb of data node zeros[2838]: logProb less than -1e12.
#> warning: logProb of data node zeros[2839]: logProb less than -1e12.
#> warning: logProb of data node zeros[2907]: logProb less than -1e12.
#> warning: logProb of data node zeros[2909]: logProb less than -1e12.
#> warning: logProb of data node zeros[2915]: logProb less than -1e12.
#> warning: logProb of data node zeros[2937]: logProb less than -1e12.
#> warning: logProb of data node zeros[2945]: logProb less than -1e12.
#> warning: logProb of data node zeros[2968]: logProb less than -1e12.
#> warning: logProb of data node zeros[2971]: logProb less than -1e12.
#> warning: logProb of data node zeros[2993]: logProb less than -1e12.
#> warning: logProb of data node zeros[2998]: logProb less than -1e12.
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.prophaz)
#> Call:
#> ameras(formula = Surv(time, status) ~ dose(V1:V10, deg = 2, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "prophaz", methods = c("RC", 
#>     "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 2 min 11.6 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   0.294 0.0   0.294
#>     ERC  10.582 0.0  10.582
#>    MCML   0.686 0.0   0.686
#>     FMA   2.210 0.0   2.210
#>     BMA 117.818 0.0 117.818
#> 
#> Summary of coefficients by method:
#> 
#>  Method         Term  Estimate      SE Rhat  n.eff
#>      RC           X1  0.629674 0.08485   NA     NA
#>      RC           X2 -0.423116 0.11150   NA     NA
#>      RC         dose  0.587614 0.08915   NA     NA
#>      RC dose_squared -0.033682 0.01807   NA     NA
#>     ERC           X1  0.636755      NA   NA     NA
#>     ERC           X2 -0.422042      NA   NA     NA
#>     ERC         dose  0.295488      NA   NA     NA
#>     ERC dose_squared -0.003357      NA   NA     NA
#>    MCML           X1  0.629162 0.08518   NA     NA
#>    MCML           X2 -0.425156 0.11196   NA     NA
#>    MCML         dose  0.590217 0.08046   NA     NA
#>    MCML dose_squared -0.038038 0.01523   NA     NA
#>     FMA           X1  0.629250 0.08557   NA     NA
#>     FMA           X2 -0.425507 0.11190   NA     NA
#>     FMA         dose  0.589537 0.08127   NA     NA
#>     FMA dose_squared -0.037872 0.01546   NA     NA
#>     BMA           X1  0.635157 0.08523 1.00 397.00
#>     BMA           X2 -0.423897 0.11063 1.01 747.00
#>     BMA         dose  0.617073 0.08181 1.01 101.00
#>     BMA dose_squared -0.042851 0.01554 1.01 116.00
#>     BMA        h0[1]  0.316373 0.05147 1.00 384.00
#>     BMA        h0[2]  0.343831 0.05275 1.00 394.00
#>     BMA        h0[3]  0.262707 0.04153 1.00 281.00
#>     BMA        h0[4]  0.294011 0.04621 1.00 410.00
#>     BMA        h0[5]  0.314660 0.04963 1.01 362.00
#>     BMA        h0[6]  0.396503 0.06335 1.00 411.00
#>     BMA        h0[7]  0.269226 0.03952 1.00 373.00
#>     BMA        h0[8]  0.309864 0.04606 1.00 326.00
#>     BMA        h0[9]  0.268182 0.04019 1.00 398.00
#>     BMA       h0[10]  0.304145 0.04624 1.01 367.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.prophaz)
#>                       RC          ERC        MCML         FMA         BMA
#> X1            0.62967434  0.636754979  0.62916199  0.62925032  0.63515662
#> X2           -0.42311583 -0.422041734 -0.42515576 -0.42550683 -0.42389658
#> dose          0.58761408  0.295487972  0.59021691  0.58953694  0.61707317
#> dose_squared -0.03368205 -0.003356734 -0.03803829 -0.03787174 -0.04285062
#> h0[1]                 NA           NA          NA          NA  0.31637277
#> h0[2]                 NA           NA          NA          NA  0.34383087
#> h0[3]                 NA           NA          NA          NA  0.26270690
#> h0[4]                 NA           NA          NA          NA  0.29401059
#> h0[5]                 NA           NA          NA          NA  0.31466013
#> h0[6]                 NA           NA          NA          NA  0.39650271
#> h0[7]                 NA           NA          NA          NA  0.26922630
#> h0[8]                 NA           NA          NA          NA  0.30986447
#> h0[9]                 NA           NA          NA          NA  0.26818217
#> h0[10]                NA           NA          NA          NA  0.30414532
```

The BMA output now contains the intervals with piecewise constant
baseline hazards, corresponding to the estimates `h0`:

``` r

fit.ameras.prophaz$BMA$prophaz.timepoints
#>  [1] 0.00000000 0.02485645 0.04878169 0.08074039 0.11024094 0.13891700
#>  [7] 0.16230556 0.19814360 0.23016117 0.26799621 0.30376565
```

Without the quadratic term (`deg=1`):

``` r

set.seed(24978252)
fit.ameras.prophaz.lin <- ameras(Surv(time, status)~
                                   dose(V1:V10, deg=1, model="EXP")+X1+X2, 
                                 data = ameras_simulated, family="prophaz",
                                 methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                                 niter.BMA = 5000, nburnin.BMA = 1000)
#> Warning in assemble_frequentist_fit_result(fit = fit, parnames = parnames, :
#> Hessian was not invertible or inverse was not positive definite, variance
#> matrix could not be obtained
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.prophaz.lin)
#> Call:
#> ameras(formula = Surv(time, status) ~ dose(V1:V10, deg = 1, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "prophaz", methods = c("RC", 
#>     "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 1 min 59.9 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   0.157 0.0   0.157
#>     ERC   5.454 0.0   5.454
#>    MCML   0.430 0.0   0.430
#>     FMA   1.282 0.0   1.282
#>     BMA 112.607 0.0 112.607
#> 
#> Summary of coefficients by method:
#> 
#>  Method   Term Estimate      SE Rhat  n.eff
#>      RC     X1   0.6358 0.08488   NA     NA
#>      RC     X2  -0.4161 0.11144   NA     NA
#>      RC   dose   0.4284 0.03004   NA     NA
#>     ERC     X1   0.6416      NA   NA     NA
#>     ERC     X2  -0.4220      NA   NA     NA
#>     ERC   dose   0.2812      NA   NA     NA
#>    MCML     X1   0.6462 0.08565   NA     NA
#>    MCML     X2  -0.4125 0.11253   NA     NA
#>    MCML   dose   0.4002 0.02908   NA     NA
#>     FMA     X1   0.6457 0.08567   NA     NA
#>     FMA     X2  -0.4125 0.11263   NA     NA
#>     FMA   dose   0.4001 0.02901   NA     NA
#>     BMA     X1   0.6474 0.08153 1.00 388.00
#>     BMA     X2  -0.4248 0.11473 1.00 800.00
#>     BMA   dose   0.3987 0.02884 1.01 478.00
#>     BMA  h0[1]   0.3646 0.05506 1.00 644.00
#>     BMA  h0[2]   0.3926 0.05694 1.01 540.00
#>     BMA  h0[3]   0.3036 0.04541 1.00 549.00
#>     BMA  h0[4]   0.3378 0.04899 1.00 692.00
#>     BMA  h0[5]   0.3615 0.05340 1.00 720.00
#>     BMA  h0[6]   0.4547 0.06635 1.00 546.00
#>     BMA  h0[7]   0.3080 0.04573 1.01 690.00
#>     BMA  h0[8]   0.3551 0.05105 1.00 589.00
#>     BMA  h0[9]   0.3091 0.04455 1.00 907.00
#>     BMA h0[10]   0.3496 0.05211 1.01 542.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.prophaz.lin)
#>                RC        ERC       MCML        FMA        BMA
#> X1      0.6358422  0.6415799  0.6462073  0.6457466  0.6474031
#> X2     -0.4160762 -0.4219654 -0.4124721 -0.4125357 -0.4247814
#> dose    0.4283893  0.2811645  0.4001775  0.4000975  0.3987353
#> h0[1]          NA         NA         NA         NA  0.3645755
#> h0[2]          NA         NA         NA         NA  0.3925686
#> h0[3]          NA         NA         NA         NA  0.3035865
#> h0[4]          NA         NA         NA         NA  0.3378431
#> h0[5]          NA         NA         NA         NA  0.3615119
#> h0[6]          NA         NA         NA         NA  0.4547288
#> h0[7]          NA         NA         NA         NA  0.3079510
#> h0[8]          NA         NA         NA         NA  0.3550875
#> h0[9]          NA         NA         NA         NA  0.3091293
#> h0[10]         NA         NA         NA         NA  0.3495984
```

## Multinomial logistic regression

For multinomial logistic regression, the last category (in the case of
the example data, `Y.multinomial='3'`) is used as the referent category.

Again, we first fit models including a quadratic exposure term by
setting `deg=2`.

``` r

set.seed(33)
fit.ameras.multinomial <- ameras(Y.multinomial~
                                   dose(V1:V10, deg=2, model="EXP")+X1+X2, 
                                 data = ameras_simulated, family="multinomial",
                                 methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                                 niter.BMA = 5000, nburnin.BMA = 1000)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.multinomial)
#> Call:
#> ameras(formula = Y.multinomial ~ dose(V1:V10, deg = 2, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "multinomial", 
#>     methods = c("RC", "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, 
#>     niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 18 min 13.2 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   1.386 0.0   1.386
#>     ERC 813.766 0.0 813.766
#>    MCML   9.014 0.0   9.014
#>     FMA  11.516 0.0  11.516
#>     BMA 257.470 0.0 257.470
#> 
#> Summary of coefficients by method:
#> 
#>  Method             Term  Estimate      SE Rhat  n.eff
#>      RC  (1)_(Intercept) -1.134879 0.11395   NA     NA
#>      RC           (1)_X1  0.521885 0.10631   NA     NA
#>      RC           (1)_X2 -0.347821 0.14935   NA     NA
#>      RC         (1)_dose  0.541114 0.13250   NA     NA
#>      RC (1)_dose_squared -0.028978 0.03377   NA     NA
#>      RC  (2)_(Intercept) -0.007547 0.08795   NA     NA
#>      RC           (2)_X1 -0.513675 0.08620   NA     NA
#>      RC           (2)_X2  0.705782 0.10738   NA     NA
#>      RC         (2)_dose  0.555006 0.11504   NA     NA
#>      RC (2)_dose_squared -0.037842 0.03053   NA     NA
#>     ERC  (1)_(Intercept) -1.139984 0.11278   NA     NA
#>     ERC           (1)_X1  0.524098 0.10651   NA     NA
#>     ERC           (1)_X2 -0.351142 0.14952   NA     NA
#>     ERC         (1)_dose  0.561788 0.12424   NA     NA
#>     ERC (1)_dose_squared -0.031891 0.02990   NA     NA
#>     ERC  (2)_(Intercept) -0.008660 0.08626   NA     NA
#>     ERC           (2)_X1 -0.511536 0.08638   NA     NA
#>     ERC           (2)_X2  0.703688 0.10757   NA     NA
#>     ERC         (2)_dose  0.563142 0.10587   NA     NA
#>     ERC (2)_dose_squared -0.036409 0.02606   NA     NA
#>    MCML  (1)_(Intercept) -1.121541 0.11214   NA     NA
#>    MCML           (1)_X1  0.522503 0.10638   NA     NA
#>    MCML           (1)_X2 -0.349944 0.14943   NA     NA
#>    MCML         (1)_dose  0.526846 0.12549   NA     NA
#>    MCML (1)_dose_squared -0.027194 0.03020   NA     NA
#>    MCML  (2)_(Intercept) -0.001584 0.08614   NA     NA
#>    MCML           (2)_X1 -0.513787 0.08621   NA     NA
#>    MCML           (2)_X2  0.703779 0.10746   NA     NA
#>    MCML         (2)_dose  0.559807 0.10680   NA     NA
#>    MCML (2)_dose_squared -0.041118 0.02628   NA     NA
#>     FMA  (1)_(Intercept) -1.125692 0.11269   NA     NA
#>     FMA           (1)_X1  0.522203 0.10653   NA     NA
#>     FMA           (1)_X2 -0.349524 0.14951   NA     NA
#>     FMA         (1)_dose  0.536663 0.12823   NA     NA
#>     FMA (1)_dose_squared -0.030264 0.03136   NA     NA
#>     FMA  (2)_(Intercept) -0.001039 0.08607   NA     NA
#>     FMA           (2)_X1 -0.513380 0.08602   NA     NA
#>     FMA           (2)_X2  0.704601 0.10763   NA     NA
#>     FMA         (2)_dose  0.557269 0.10747   NA     NA
#>     FMA (2)_dose_squared -0.040745 0.02652   NA     NA
#>     BMA  (1)_(Intercept) -1.120533 0.11510 1.02 173.00
#>     BMA           (1)_X1  0.518102 0.11473 1.00 330.00
#>     BMA           (1)_X2 -0.342415 0.14116 1.01 663.00
#>     BMA         (1)_dose  0.522811 0.12793 1.04  73.00
#>     BMA (1)_dose_squared -0.024286 0.03270 1.01  73.00
#>     BMA  (2)_(Intercept)  0.003372 0.09478 1.00 101.00
#>     BMA           (2)_X1 -0.522597 0.08709 1.00 364.00
#>     BMA           (2)_X2  0.708877 0.10811 1.00 462.00
#>     BMA         (2)_dose  0.554817 0.12798 1.01  47.00
#>     BMA (2)_dose_squared -0.037946 0.03326 1.01  45.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.multinomial)
#>                            RC          ERC        MCML          FMA
#> (1)_(Intercept)  -1.134879146 -1.139983536 -1.12154130 -1.125692410
#> (1)_X1            0.521885281  0.524097727  0.52250322  0.522202730
#> (1)_X2           -0.347820786 -0.351142280 -0.34994376 -0.349524397
#> (1)_dose          0.541114276  0.561787528  0.52684585  0.536663279
#> (1)_dose_squared -0.028978278 -0.031891085 -0.02719420 -0.030263819
#> (2)_(Intercept)  -0.007546883 -0.008659617 -0.00158420 -0.001039462
#> (2)_X1           -0.513675252 -0.511536376 -0.51378683 -0.513379776
#> (2)_X2            0.705781705  0.703687594  0.70377938  0.704600522
#> (2)_dose          0.555005580  0.563142229  0.55980729  0.557268591
#> (2)_dose_squared -0.037841810 -0.036408828 -0.04111845 -0.040744704
#>                           BMA
#> (1)_(Intercept)  -1.120532838
#> (1)_X1            0.518102027
#> (1)_X2           -0.342415237
#> (1)_dose          0.522811057
#> (1)_dose_squared -0.024285677
#> (2)_(Intercept)   0.003371856
#> (2)_X1           -0.522596807
#> (2)_X2            0.708876654
#> (2)_dose          0.554817132
#> (2)_dose_squared -0.037945537
```

Without the quadratic term (`deg=1`):

``` r

set.seed(44)
fit.ameras.multinomial.lin <- ameras(Y.multinomial~
                                       dose(V1:V10, deg=1, model="EXP")+X1+X2, 
                                     data = ameras_simulated, family="multinomial",
                                     methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                                     niter.BMA = 5000, nburnin.BMA = 1000)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.multinomial.lin)
#> Call:
#> ameras(formula = Y.multinomial ~ dose(V1:V10, deg = 1, model = "EXP") + 
#>     X1 + X2, data = ameras_simulated, family = "multinomial", 
#>     methods = c("RC", "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, 
#>     niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 12 min 37.6 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method     Fit  CI   Total
#>      RC   1.054 0.0   1.054
#>     ERC 520.111 0.0 520.111
#>    MCML   6.994 0.0   6.994
#>     FMA   8.985 0.0   8.985
#>     BMA 220.443 0.0 220.443
#> 
#> Summary of coefficients by method:
#> 
#>  Method            Term Estimate      SE Rhat  n.eff
#>      RC (1)_(Intercept) -1.10156 0.10093   NA     NA
#>      RC          (1)_X1  0.52203 0.10628   NA     NA
#>      RC          (1)_X2 -0.34710 0.14929   NA     NA
#>      RC        (1)_dose  0.45264 0.05805   NA     NA
#>      RC (2)_(Intercept)  0.04417 0.07667   NA     NA
#>      RC          (2)_X1 -0.51312 0.08614   NA     NA
#>      RC          (2)_X2  0.70793 0.10728   NA     NA
#>      RC        (2)_dose  0.43049 0.05170   NA     NA
#>     ERC (1)_(Intercept) -1.10285 0.10195   NA     NA
#>     ERC          (1)_X1  0.52577 0.10650   NA     NA
#>     ERC          (1)_X2 -0.35176 0.14953   NA     NA
#>     ERC        (1)_dose  0.46441 0.06099   NA     NA
#>     ERC (2)_(Intercept)  0.03947 0.07756   NA     NA
#>     ERC          (2)_X1 -0.51003 0.08634   NA     NA
#>     ERC          (2)_X2  0.70435 0.10749   NA     NA
#>     ERC        (2)_dose  0.44543 0.05364   NA     NA
#>    MCML (1)_(Intercept) -1.09147 0.10115   NA     NA
#>    MCML          (1)_X1  0.52239 0.10633   NA     NA
#>    MCML          (1)_X2 -0.34934 0.14941   NA     NA
#>    MCML        (1)_dose  0.44410 0.05912   NA     NA
#>    MCML (2)_(Intercept)  0.05917 0.07624   NA     NA
#>    MCML          (2)_X1 -0.51290 0.08614   NA     NA
#>    MCML          (2)_X2  0.70604 0.10735   NA     NA
#>    MCML        (2)_dose  0.41753 0.05156   NA     NA
#>     FMA (1)_(Intercept) -1.09114 0.10101   NA     NA
#>     FMA          (1)_X1  0.52245 0.10612   NA     NA
#>     FMA          (1)_X2 -0.34937 0.14960   NA     NA
#>     FMA        (1)_dose  0.44381 0.05893   NA     NA
#>     FMA (2)_(Intercept)  0.05869 0.07627   NA     NA
#>     FMA          (2)_X1 -0.51272 0.08608   NA     NA
#>     FMA          (2)_X2  0.70611 0.10708   NA     NA
#>     FMA        (2)_dose  0.41769 0.05137   NA     NA
#>     BMA (1)_(Intercept) -1.09319 0.09280 1.00 245.00
#>     BMA          (1)_X1  0.52119 0.10307 1.02 390.00
#>     BMA          (1)_X2 -0.34994 0.15277 1.01 447.00
#>     BMA        (1)_dose  0.44801 0.05670 1.00 254.00
#>     BMA (2)_(Intercept)  0.05267 0.07548 1.00 324.00
#>     BMA          (2)_X1 -0.51037 0.08339 1.01 373.00
#>     BMA          (2)_X2  0.70371 0.11185 1.01 650.00
#>     BMA        (2)_dose  0.42386 0.05084 1.00 313.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.multinomial.lin)
#>                          RC         ERC        MCML         FMA         BMA
#> (1)_(Intercept) -1.10156112 -1.10285018 -1.09147154 -1.09114142 -1.09318983
#> (1)_X1           0.52203186  0.52577389  0.52239330  0.52245186  0.52118788
#> (1)_X2          -0.34709866 -0.35175606 -0.34933932 -0.34937267 -0.34993934
#> (1)_dose         0.45263847  0.46441427  0.44410129  0.44380519  0.44801466
#> (2)_(Intercept)  0.04416972  0.03946571  0.05916562  0.05869433  0.05266985
#> (2)_X1          -0.51311892 -0.51003494 -0.51290413 -0.51271584 -0.51036888
#> (2)_X2           0.70793136  0.70434790  0.70604308  0.70611143  0.70370686
#> (2)_dose         0.43049029  0.44543353  0.41753398  0.41768779  0.42386430
```

## Conditional logistic regression

For conditional logistic regression, the set number variable is
specified through a `strata` term in the formula. Again, we first fit
models including a quadratic exposure term by setting `deg=2`.

``` r

set.seed(3301)
fit.ameras.clogit <- ameras(Y.clogit~dose(V1:V10, deg=2, model="EXP")+X1+X2+
                              strata(setnr), data = ameras_simulated, family="clogit",
                            methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                            niter.BMA = 5000, nburnin.BMA = 1000)
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.clogit)
#> Call:
#> ameras(formula = Y.clogit ~ dose(V1:V10, deg = 2, model = "EXP") + 
#>     X1 + X2 + strata(setnr), data = ameras_simulated, family = "clogit", 
#>     methods = c("RC", "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, 
#>     niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 2 min 53.7 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method    Fit  CI  Total
#>      RC  2.544 0.0  2.544
#>     ERC 58.742 0.0 58.742
#>    MCML  7.899 0.0  7.899
#>     FMA 27.726 0.0 27.726
#>     BMA 76.838 0.0 76.838
#> 
#> Summary of coefficients by method:
#> 
#>  Method         Term Estimate      SE Rhat  n.eff
#>      RC           X1  0.54553 0.08896   NA     NA
#>      RC           X2 -0.53392 0.11711   NA     NA
#>      RC         dose  0.68029 0.10131   NA     NA
#>      RC dose_squared -0.05146 0.02242   NA     NA
#>     ERC           X1  0.61917 0.09205   NA     NA
#>     ERC           X2 -0.51784 0.11993   NA     NA
#>     ERC         dose  0.35155 0.08030   NA     NA
#>     ERC dose_squared  0.03687 0.01013   NA     NA
#>    MCML           X1  0.55083 0.08923   NA     NA
#>    MCML           X2 -0.53547 0.11712   NA     NA
#>    MCML         dose  0.69334 0.09315   NA     NA
#>    MCML dose_squared -0.05581 0.01950   NA     NA
#>     FMA           X1  0.55052 0.08917   NA     NA
#>     FMA           X2 -0.53471 0.11713   NA     NA
#>     FMA         dose  0.69461 0.09617   NA     NA
#>     FMA dose_squared -0.05610 0.02045   NA     NA
#>     BMA           X1  0.54909 0.09212 1.00 800.00
#>     BMA           X2 -0.53845 0.12233 1.00 800.00
#>     BMA         dose  0.70058 0.10236 1.00 154.00
#>     BMA dose_squared -0.05764 0.02212 1.00 131.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.clogit)
#>                       RC         ERC        MCML         FMA         BMA
#> X1            0.54552627  0.61917374  0.55082666  0.55052070  0.54908986
#> X2           -0.53391889 -0.51784345 -0.53546549 -0.53471237 -0.53844738
#> dose          0.68029437  0.35155174  0.69333718  0.69461086  0.70058151
#> dose_squared -0.05145934  0.03687427 -0.05581249 -0.05609925 -0.05764133
```

Without the quadratic term (`deg=1`):

``` r

set.seed(4401)
fit.ameras.clogit.lin <- ameras(Y.clogit~dose(V1:V10, deg=1, model="EXP")+X1+X2+
                                  strata(setnr), data = ameras_simulated, family="clogit",
                                methods=c("RC", "ERC", "MCML", "FMA", "BMA"), 
                                niter.BMA = 5000, nburnin.BMA = 1000)
#> Warning in assemble_frequentist_fit_result(fit = fit, parnames = parnames, :
#> Hessian was not invertible or inverse was not positive definite, variance
#> matrix could not be obtained
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
#> |-------------|-------------|-------------|-------------|
#> |-------------------------------------------------------|
```

``` r

summary(fit.ameras.clogit.lin)
#> Call:
#> ameras(formula = Y.clogit ~ dose(V1:V10, deg = 1, model = "EXP") + 
#>     X1 + X2 + strata(setnr), data = ameras_simulated, family = "clogit", 
#>     methods = c("RC", "ERC", "MCML", "FMA", "BMA"), nburnin.BMA = 1000, 
#>     niter.BMA = 5000)
#> 
#> Rows: 3000
#> 
#> Total CPU runtime: 1 min 56.3 s
#> 
#> CPU runtime in seconds by method:
#> 
#>  Method    Fit  CI  Total
#>      RC  1.594 0.0  1.594
#>     ERC 26.809 0.0 26.809
#>    MCML  3.608 0.0  3.608
#>     FMA 13.657 0.0 13.657
#>     BMA 70.584 0.0 70.584
#> 
#> Summary of coefficients by method:
#> 
#>  Method Term Estimate      SE Rhat  n.eff
#>      RC   X1   0.5463 0.08890   NA     NA
#>      RC   X2  -0.5231 0.11692   NA     NA
#>      RC dose   0.4725 0.04268   NA     NA
#>     ERC   X1   0.6405      NA   NA     NA
#>     ERC   X2  -0.4907      NA   NA     NA
#>     ERC dose   0.3430      NA   NA     NA
#>    MCML   X1   0.5514 0.08905   NA     NA
#>    MCML   X2  -0.5191 0.11710   NA     NA
#>    MCML dose   0.4575 0.04293   NA     NA
#>     FMA   X1   0.5515 0.08918   NA     NA
#>     FMA   X2  -0.5186 0.11723   NA     NA
#>     FMA dose   0.4578 0.04287   NA     NA
#>     BMA   X1   0.5468 0.08828 1.00 806.00
#>     BMA   X2  -0.5265 0.11725 1.00 907.00
#>     BMA dose   0.4578 0.04323 1.00 549.00
#> 
#> Note: confidence intervals not yet computed. Use add_confint() to add them.
```

``` r

coef(fit.ameras.clogit.lin)
#>              RC        ERC       MCML        FMA        BMA
#> X1    0.5463374  0.6405011  0.5514108  0.5515131  0.5467938
#> X2   -0.5230641 -0.4906780 -0.5190952 -0.5186443 -0.5265150
#> dose  0.4724948  0.3429971  0.4575164  0.4578075  0.4577984
```

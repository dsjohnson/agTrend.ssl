<!-- README.md is generated from README.Rmd. Please edit that file -->

# agTrend.ssl: Aggregated Abundance Trends using GAMs

<!-- ```{=html} -->

<!-- <p align="center"> -->

<!--   <img src="logo/walk_logo.png" height="250" align="middle"/>  -->

<!--   &nbsp; &nbsp; &nbsp; &nbsp; -->

<!--   <img src="logo/noaa_fisheries.png" height="175" align="middle"/> -->

<!-- </p> -->

<!-- ``` -->

`agTrend.ssl` estimates regional and population-wide abundance trends
for Steller sea lions (*Eumetopias jubatus*) across Alaska and the U.S.
West Coast from site-level aerial and ground survey counts. Because
individual rookeries and haulouts are not surveyed in every year—and
missing surveys are not temporally aligned across sites—summing raw
observed counts directly across a region introduces severe missing-data
bias.

To address this, `agTrend.ssl` fits hierarchical penalized Generalized
Additive Models (GAMs) with a Tweedie response distribution via
[`mgcv`](https://cran.r-project.org/package=mgcv) to interpolate missing
site-level observations. By drawing from the approximate posterior
predictive distribution of site counts, the package aggregates abundance
trajectories across arbitrary spatial hierarchies (such as Rookery
Cluster Areas, management regions, or Distinct Population Segments) and
computes log-linear annual percent growth rates as derived posterior
parameters. This workflow propagates both smooth parameter uncertainty
and local abundance process variability into final regional summaries
and trend credible intervals.

## Core Workflow

| Function | Role in Pipeline |
|:---|:---|
| `proc.data()` | Reads and reshapes `ALLCOUNTS` Excel workbooks (`wdps` / `edps`, `pup` / `nonpup`), standardizes site metadata, and flags oblique photography survey years. |
| `fit.gam()` | Fits a multi-site penalized Tweedie location-scale-shape GAM (`mgcv::twlss`) via REML, with customizable formulas for mean, power, and dispersion and optional multi-threading (`nthreads`). |
| `sample.abund()` | Simulates posterior predictive (`N.pred`) and realized (`N.real`) site-by-year count matrices across a target year sequence. |
| `ag.abund()` | Aggregates site-level posterior count matrices across one or more grouping variables (e.g., `"region"`, `c("region", "rca")`, or total DPS). |
| `ag.summary()` | Summarizes site or aggregated posterior distributions into point estimates (`stat = "median"` or `"mean"`), posterior standard deviations, and Highest Posterior Density (HPD) intervals. |
| `ag.trend()` | Projects posterior log-abundance draws onto a calendar-year linear trend over a specified `timeframe` to estimate annual percent growth rates and fitted exponential trendlines. |

## Installation

Install `remotes` if needed, then install `agTrend.ssl` from GitHub:

``` r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("dsjohnson/agTrend.ssl")
```

## Statistical Methodology

### Hierarchical Tweedie Imputation Model

Unlike the original `agTrend` framework, `agTrend.ssl` models the
observed sea lion count
![y\_{st}](https://latex.codecogs.com/png.latex?y_%7Bst%7D "y_{st}") at
site ![s](https://latex.codecogs.com/png.latex?s "s") in survey year
![t](https://latex.codecogs.com/png.latex?t "t") using a three-parameter
Tweedie distribution:

![y\_{st} \sim \text{Tweedie}(\mu\_{st}, p_s, \phi_s)](https://latex.codecogs.com/png.latex?y_%7Bst%7D%20%5Csim%20%5Ctext%7BTweedie%7D%28%5Cmu_%7Bst%7D%2C%20p_s%2C%20%5Cphi_s%29 "y_{st} \sim \text{Tweedie}(\mu_{st}, p_s, \phi_s)")

with mean
![\mathbb{E}\[y\_{st}\] = \mu\_{st}](https://latex.codecogs.com/png.latex?%5Cmathbb%7BE%7D%5By_%7Bst%7D%5D%20%3D%20%5Cmu_%7Bst%7D "\mathbb{E}[y_{st}] = \mu_{st}")
and variance
![\text{Var}(y\_{st}) = \phi_s \mu\_{st}^{p_s}](https://latex.codecogs.com/png.latex?%5Ctext%7BVar%7D%28y_%7Bst%7D%29%20%3D%20%5Cphi_s%20%5Cmu_%7Bst%7D%5E%7Bp_s%7D "\text{Var}(y_{st}) = \phi_s \mu_{st}^{p_s}").
Restricting the power parameter to
![1 \< p_s \< 2](https://latex.codecogs.com/png.latex?1%20%3C%20p_s%20%3C%202 "1 < p_s < 2")
yields a compound Poisson–Gamma distribution that naturally handles
exact zero counts alongside overdispersed positive counts.

In standard hierarchical specifications, the log-mean abundance
trajectory is modeled with an overall temporal smooth
![f(t)](https://latex.codecogs.com/png.latex?f%28t%29 "f(t)"), a
site-specific factor smooth
![f_s(t)](https://latex.codecogs.com/png.latex?f_s%28t%29 "f_s(t)"), and
an optional photographic offset
![o\_{st}](https://latex.codecogs.com/png.latex?o_%7Bst%7D "o_{st}"):

![\log \mu\_{st} = o\_{st} + \beta\_{\mu,0} + f(t) + f_s(t)](https://latex.codecogs.com/png.latex?%5Clog%20%5Cmu_%7Bst%7D%20%3D%20o_%7Bst%7D%20%2B%20%5Cbeta_%7B%5Cmu%2C0%7D%20%2B%20f%28t%29%20%2B%20f_s%28t%29 "\log \mu_{st} = o_{st} + \beta_{\mu,0} + f(t) + f_s(t)")

Wiggliness in the global and site-level smooths is penalized via REML
smoothing parameters
![\lambda](https://latex.codecogs.com/png.latex?%5Clambda "\lambda") and
![\lambda\_{\text{site}}](https://latex.codecogs.com/png.latex?%5Clambda_%7B%5Ctext%7Bsite%7D%7D "\lambda_{\text{site}}")
(with a shared penalty
![\lambda\_{\text{site}}](https://latex.codecogs.com/png.latex?%5Clambda_%7B%5Ctext%7Bsite%7D%7D "\lambda_{\text{site}}")
across sites so site trajectories share a common degree of smoothness;
by default, `fit.gam()` uses the compact factor-smooth basis
`count ~ s(year, site, bs = "fs", m = 1)`). When `obl.corr = TRUE`, the
model includes the fixed offset
![o\_{st} = -0.03903366 \cdot \text{obl}\_{st}](https://latex.codecogs.com/png.latex?o_%7Bst%7D%20%3D%20-0.03903366%20%5Ccdot%20%5Ctext%7Bobl%7D_%7Bst%7D "o_{st} = -0.03903366 \cdot \text{obl}_{st}")
to adjust for the approximately
![3.83\\](https://latex.codecogs.com/png.latex?3.83%5C%25 "3.83\%")
lower expected count in early oblique 35mm photographs (`obl = 1`)
relative to vertical medium-format photographs (`obl = 0`).

The Tweedie power
(![p_s](https://latex.codecogs.com/png.latex?p_s "p_s")) and dispersion
(![\phi_s](https://latex.codecogs.com/png.latex?%5Cphi_s "\phi_s"))
parameters are modeled on transformed link scales using random effects:

![\text{logit}(p_s - 1) = \beta\_{p,0} + \epsilon\_{p,s}, \quad \epsilon\_{p,s} \sim \mathcal{N}(0, \tau_p^2)](https://latex.codecogs.com/png.latex?%5Ctext%7Blogit%7D%28p_s%20-%201%29%20%3D%20%5Cbeta_%7Bp%2C0%7D%20%2B%20%5Cepsilon_%7Bp%2Cs%7D%2C%20%5Cquad%20%5Cepsilon_%7Bp%2Cs%7D%20%5Csim%20%5Cmathcal%7BN%7D%280%2C%20%5Ctau_p%5E2%29 "\text{logit}(p_s - 1) = \beta_{p,0} + \epsilon_{p,s}, \quad \epsilon_{p,s} \sim \mathcal{N}(0, \tau_p^2)")

![\log \phi_s = \beta\_{\phi,0} + \epsilon\_{\phi,s}, \quad \epsilon\_{\phi,s} \sim \mathcal{N}(0, \tau\_\phi^2)](https://latex.codecogs.com/png.latex?%5Clog%20%5Cphi_s%20%3D%20%5Cbeta_%7B%5Cphi%2C0%7D%20%2B%20%5Cepsilon_%7B%5Cphi%2Cs%7D%2C%20%5Cquad%20%5Cepsilon_%7B%5Cphi%2Cs%7D%20%5Csim%20%5Cmathcal%7BN%7D%280%2C%20%5Ctau_%5Cphi%5E2%29 "\log \phi_s = \beta_{\phi,0} + \epsilon_{\phi,s}, \quad \epsilon_{\phi,s} \sim \mathcal{N}(0, \tau_\phi^2)")

These random-effect structures allow site-specific variance behavior
while shrinking sparse sites toward a shared baseline. For smaller
datasets (such as eDPS pups), `alt.mod` can pool variance parameters at
coarser spatial scales (e.g., `p.form = ~ s(region, bs = "re")`).

### Predicted vs. Realized Abundance and Trend Estimation

From the fitted GAM coefficients
![\hat{\boldsymbol{\beta}}](https://latex.codecogs.com/png.latex?%5Chat%7B%5Cboldsymbol%7B%5Cbeta%7D%7D "\hat{\boldsymbol{\beta}}")
and unconditional covariance matrix
![\mathbf{V}](https://latex.codecogs.com/png.latex?%5Cmathbf%7BV%7D "\mathbf{V}"),
`sample.abund()` draws parameter vectors
![\boldsymbol{\beta}^{(m)} \sim \mathcal{N}(\hat{\boldsymbol{\beta}}, \mathbf{V})](https://latex.codecogs.com/png.latex?%5Cboldsymbol%7B%5Cbeta%7D%5E%7B%28m%29%7D%20%5Csim%20%5Cmathcal%7BN%7D%28%5Chat%7B%5Cboldsymbol%7B%5Cbeta%7D%7D%2C%20%5Cmathbf%7BV%7D%29 "\boldsymbol{\beta}^{(m)} \sim \mathcal{N}(\hat{\boldsymbol{\beta}}, \mathbf{V})")
and simulates two parallel count matrices for each site:

- **Predicted abundance (`N.pred`):** Full posterior predictive Tweedie
  draws across every year in `yrs`, capturing smooth parameter
  uncertainty plus local abundance process variability.
- **Realized abundance (`N.real`):** Substitutes the observed survey
  count (multiplied by
  ![\exp(0.03903366 \cdot \text{obl}\_{st})](https://latex.codecogs.com/png.latex?%5Cexp%280.03903366%20%5Ccdot%20%5Ctext%7Bobl%7D_%7Bst%7D%29 "\exp(0.03903366 \cdot \text{obl}_{st})")
  when `obl.corr = TRUE`) in years when site
  ![s](https://latex.codecogs.com/png.latex?s "s") was actually
  surveyed, while retaining posterior predictive draws in unsurveyed
  years.

When `ag.trend()` is called over `timeframe = c(t_1, t_2)`, each
posterior draw of log-aggregated abundance (adding
![0.5](https://latex.codecogs.com/png.latex?0.5 "0.5") only if zero
counts occur within `timeframe`) is regressed on calendar year via
ordinary least squares to obtain posterior draws of the slope
![\beta_1^{(m)}](https://latex.codecogs.com/png.latex?%5Cbeta_1%5E%7B%28m%29%7D "\beta_1^{(m)}")
and annual percent growth rate
![100 \times (\exp(\beta_1^{(m)}) - 1)](https://latex.codecogs.com/png.latex?100%20%5Ctimes%20%28%5Cexp%28%5Cbeta_1%5E%7B%28m%29%7D%29%20-%201%29 "100 \times (\exp(\beta_1^{(m)}) - 1)").

### Point Summaries and Hierarchical Additivity (`stat = "median"` vs. `stat = "mean"`)

Both `ag.summary()` and `ag.trend()` accept `stat = c("median", "mean")`
to control how posterior distributions are summarized into point
estimates (`est.pred`, `est.real`, and `Est`):

- **`stat = "median"` (default):** Reports the marginal posterior
  median. Because log-link GAM extrapolations and Tweedie draws are
  right-skewed—particularly in years following a site’s last observed
  survey—the median is robust to heavy upper tails and stays
  well-centered within the HPD credible interval. Because quantiles are
  nonlinear operators
  (![\text{median}(\sum_i X_i) \neq \sum_i \text{median}(X_i)](https://latex.codecogs.com/png.latex?%5Ctext%7Bmedian%7D%28%5Csum_i%20X_i%29%20%5Cneq%20%5Csum_i%20%5Ctext%7Bmedian%7D%28X_i%29 "\text{median}(\sum_i X_i) \neq \sum_i \text{median}(X_i)")),
  the sum of site-level medians generally sits below the regional
  median, and the sum of regional medians generally sits slightly below
  the DPS-total median. When reporting medians, aggregate posterior
  draws first with `ag.abund()` rather than summing lower-level
  `est.pred` columns.
- **`stat = "mean"`:** Reports the marginal posterior mean. Because
  expectation is linear
  (![\mathbb{E}\[\sum_i X_i\] = \sum_i \mathbb{E}\[X_i\]](https://latex.codecogs.com/png.latex?%5Cmathbb%7BE%7D%5B%5Csum_i%20X_i%5D%20%3D%20%5Csum_i%20%5Cmathbb%7BE%7D%5BX_i%5D "\mathbb{E}[\sum_i X_i] = \sum_i \mathbb{E}[X_i]")),
  posterior mean abundance estimates sum identically across sites,
  regions, and population totals for any given Monte Carlo sample. Use
  `stat = "mean"` when cross-level additivity is needed in summary
  tables, after checking that multi-year spline extrapolations do not
  produce extreme upper-tail draws.

## Example: Analysis of wDPS Pup Trends

### 1. Reading and Processing Survey Data

``` r
library(agTrend.ssl)
library(tidyverse)

# Process wDPS pup counts and retain sites with at least 2 surveys and 2 positive counts
wdpspup <- proc.data(allcounts = "ALLCOUNTS_v8.xlsx", age = "pup", dps = "wdps") %>%
  mutate(region = factor(region)) %>%
  filter(n.survey > 1, n.nonzero > 1)

# Extract distinct site-level grouping metadata
site.info <- wdpspup %>%
  select(site, region, rca) %>%
  distinct()
```

### 2. Fitting the Hierarchical Tweedie GAM

Attempting to fit the default model (`k = 10` per site factor smooth) on
the 72 filtered wDPS pup sites produces more basis coefficients than
observed survey counts:

``` r
fit_default <- fit.gam(data = wdpspup, obl.corr = FALSE)
#> Error in gam(mod, data = data, family = twlss(), select = TRUE, ...):
#>   Model has more coefficients than data
```

We can reduce the basis dimension via `alt.mod` by setting `k = 8` for
both the global smooth and site-level factor smooths (removing roughly
![2 + 72 \times 2 = 146](https://latex.codecogs.com/png.latex?2%20%2B%2072%20%5Ctimes%202%20%3D%20146 "2 + 72 \times 2 = 146")
basis coefficients compared with `k = 10`). For large non-pup datasets
(such as wDPS non-pups with \>200 sites), you can also set
`obl.corr = TRUE` and pass `nthreads > 1` to parallelize REML
estimation:

``` r
fit <- fit.gam(
  data = wdpspup,
  obl.corr = FALSE,
  alt.mod = list(
    mu.form  = count ~ s(year, k = 8) + s(year, site, bs = "fs", k = 8),
    p.form   = ~ s(site, bs = "re"),
    phi.form = ~ s(site, bs = "re")
  )
)
```

*Tip:* Additional dataset-specific examples across age classes and DPS
units are available in
[`examples/`](https://github.com/dsjohnson/agTrend.ssl/tree/master/examples).

### 3. Imputing Missing Surveys and Comparing Medians vs. Means

Next, we simulate posterior predictive and realized abundance draws
across `1989:2019`. Here we draw `size = 1000` samples for speed;
production stock assessments typically use `size = 5000` or `10000`
(with `ncores > 1` supported for parallel parameter sampling):

``` r
set.seed(123)
N <- sample.abund(fit, wdpspup, yrs = 1989:2019, size = 1000, add.site.data = site.info)
N.summ <- ag.summary(N, ci.prob = 0.9)

head(N)
#> # A tibble: 6 × 7
#>   site               data              surv.times N.pred   N.real   region   rca
#>   <chr>              <list>            <list>     <list>   <list>   <fct>  <dbl>
#> 1 ADAK/LAKE POINT    <tibble [31 × 2]> <int [10]> <dbl[…]> <dbl[…]> C ALEU     4
#> 2 ADUGAK             <tibble [31 × 2]> <int [13]> <dbl[…]> <dbl[…]> E ALEU     6
#> 3 AGATTU             <tibble [31 × 2]> <int [15]> <dbl[…]> <dbl[…]> W ALEU     1
#> 4 AGLIGADAK          <tibble [31 × 2]> <int [9]>  <dbl[…]> <dbl[…]> C ALEU     5
#> 5 AIKTAK             <tibble [31 × 2]> <int [9]>  <dbl[…]> <dbl[…]> E ALEU     6
#> 6 AKUN/BILLINGS HEAD <tibble [31 × 2]> <int [14]> <dbl[…]> <dbl[…]> E ALEU     6
head(N.summ)
#> # A tibble: 6 × 13
#>   site      year count region   rca est.pred se.pred ci.pred.lower ci.pred.upper
#>   <chr>    <int> <dbl> <fct>  <dbl>    <dbl>   <dbl>         <dbl>         <dbl>
#> 1 ADAK/LA…  1989    NA C ALEU     4     260.    41.5          194.          322.
#> 2 ADAK/LA…  1990   137 C ALEU     4     238.    38.7          184.          308.
#> 3 ADAK/LA…  1991    NA C ALEU     4     228.    36.9          166.          284.
#> 4 ADAK/LA…  1992    NA C ALEU     4     228.    35.0          176.          287.
#> 5 ADAK/LA…  1993    NA C ALEU     4     236.    34.7          187.          301.
#> 6 ADAK/LA…  1994   327 C ALEU     4     249.    35.9          194.          310.
#> # ℹ 4 more variables: est.real <dbl>, se.real <dbl>, ci.real.lower <dbl>,
#> #   ci.real.upper <dbl>
```

We can aggregate the site-level posterior draws to management regions
(`"region"`), multi-variable strata (`c("region", "rca")`), or the
entire wDPS population, and see how `stat = "mean"` restores cross-level
additivity compared with `stat = "median"`:

``` r
reg.N  <- ag.abund(N, "region")
wdps.N <- N %>% mutate(dps = "wDPS") %>% ag.abund("dps")

# Default posterior median summaries (robust to right-skewed predictive tails)
reg.summ  <- ag.summary(reg.N, ci.prob = 0.9, stat = "median")
wdps.summ <- ag.summary(wdps.N, ci.prob = 0.9, stat = "median")

# Posterior mean summaries (additive across site, regional, and total levels)
N.summ.mean    <- ag.summary(N, ci.prob = 0.9, stat = "mean")
reg.summ.mean  <- ag.summary(reg.N, ci.prob = 0.9, stat = "mean")
wdps.summ.mean <- ag.summary(wdps.N, ci.prob = 0.9, stat = "mean")

tibble(
  level      = c("Sum of sites", "Sum of regions", "wDPS total"),
  median_est = c(
    sum(filter(N.summ, year == 2019)$est.pred),
    sum(filter(reg.summ, year == 2019)$est.pred),
    filter(wdps.summ, year == 2019)$est.pred
  ),
  mean_est   = c(
    sum(filter(N.summ.mean, year == 2019)$est.pred),
    sum(filter(reg.summ.mean, year == 2019)$est.pred),
    filter(wdps.summ.mean, year == 2019)$est.pred
  )
)
#> # A tibble: 3 × 3
#>   level          median_est mean_est
#>   <chr>               <dbl>    <dbl>
#> 1 Sum of sites       11478.   11617.
#> 2 Sum of regions     11591.   11617.
#> 3 wDPS total         11602.   11617.
```

### 4. Estimating and Plotting Regional Trends

Finally, we estimate regional annual percent growth rates over
`2000:2019` with 95% HPD credible intervals:

``` r
reg.tr <- ag.trend(reg.N, timeframe = c(2000, 2019), ci.prob = 0.95)

reg.tr$growth %>% arrange(type, region)
#> # A tibble: 12 × 5
#>    region type        Est lower  upper
#>    <fct>  <chr>     <dbl> <dbl>  <dbl>
#>  1 C ALEU predicted -1.65 -2.35 -0.943
#>  2 C GULF predicted  2.66  1.97  3.33 
#>  3 E ALEU predicted  2.64  2.21  3.17 
#>  4 E GULF predicted  2.69  1.89  3.59 
#>  5 W ALEU predicted -6.98 -7.60 -6.29 
#>  6 W GULF predicted  3.18  2.62  3.67 
#>  7 C ALEU realized  -1.58 -2.17 -1.06 
#>  8 C GULF realized   2.67  2.34  3.00 
#>  9 E ALEU realized   2.66  2.38  2.97 
#> 10 E GULF realized   2.66  2.30  3.01 
#> 11 W ALEU realized  -7.01 -7.44 -6.52 
#> 12 W GULF realized   3.28  3.05  3.54
```

Because `ag.trend()` retains the posterior MCMC draws in `$sample`, you
can also evaluate direct posterior probability statements—such as the
posterior probability that predicted growth in a region exceeded
![0\\](https://latex.codecogs.com/png.latex?0%5C%25 "0\%") per year:

``` r
reg.tr$sample %>%
  transmute(
    region,
    prob_positive_growth = map_dbl(growth.pred, ~ mean(as.numeric(.x) > 0))
  )
#> # A tibble: 6 × 2
#>   region prob_positive_growth
#>   <fct>                 <dbl>
#> 1 C ALEU                    0
#> 2 C GULF                    1
#> 3 E ALEU                    1
#> 4 E GULF                    1
#> 5 W ALEU                    0
#> 6 W GULF                    1
```

Plotting the regional predicted abundance trajectories (gray), 2000–2019
fitted log-linear trendlines (dark red), and realized abundance in
surveyed years (points and 90% HPD bars):

``` r
ggplot(data = reg.summ) +
  geom_ribbon(
    aes(x = year, ymin = ci.pred.lower, ymax = ci.pred.upper),
    alpha = 0.1
  ) +
  geom_path(
    aes(x = year, y = est.pred),
    alpha = 0.2,
    linewidth = 1
  ) +
  geom_ribbon(
    data = filter(reg.tr$fitted, type == "predicted"),
    aes(x = year, ymin = lower, ymax = upper),
    alpha = 0.2,
    fill = "darkred"
  ) +
  geom_path(
    data = filter(reg.tr$fitted, type == "predicted"),
    aes(x = year, y = Est),
    color = "darkred",
    linewidth = 1.2
  ) +
  geom_pointrange(
    data = filter(reg.summ, surveyed == 1),
    aes(x = year, y = est.real, ymin = ci.real.lower, ymax = ci.real.upper)
  ) +
  labs(x = "Year", y = "Pup Count") +
  facet_wrap(~ region, nrow = 3, scales = "free_y")
```

![](README-trend_fig-1.png)<!-- -->

## Disclaimer

<img src="logo/noaa_fisheries.png" alt="NOAA Fisheries" width="160" />

*This software package is developed and maintained by scientists at the
NOAA Fisheries Alaska Fisheries Science Center and should be considered
a fundamental research communication. The recommendations and
conclusions presented here are those of the authors and this software
should not be construed as official communication by NMFS, NOAA, or the
U.S. Dept. of Commerce. In addition, reference to trade names does not
imply endorsement by the National Marine Fisheries Service, NOAA. While
the best efforts have been made to insure the highest quality, tools
such as this are under constant development and are subject to change.*

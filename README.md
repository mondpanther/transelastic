# transelastic <img src="man/figures/logo.png" align="right" height="120" alt="" />

Firm-level short-run own- and cross-price elasticities of any set of variable inputs, and firm-specific markups, from a translog revenue function — the estimator behind Martin and Tomaselli, *Who loses jobs when energy prices rise? Firm-level elasticities and the targeting of support*. Built for labour, energy and materials with capital quasi-fixed (the defaults), it takes any number of variable inputs with any labels, so it applies to any question about how one input responds to another's price in the short run.

**Website and interactive Monte Carlo lab:** https://mondpanther.github.io/transelastic/

## What it does

From a firm panel with revenue, input bills and input quantities, `translog_gmm()` estimates the curvature of a homogeneous translog revenue function and the persistence of productivity, by substituting the firms' first-order conditions into the estimating equation before estimation: the FOCs replace the first-order coefficients by observed revenue shares and, applied once more, remove the firm-specific markup. No proxy for productivity, no first stage. The same FOCs then return, for every firm-year, the markup over marginal cost (up to returns to scale) and the full matrix of own- and cross-price elasticities of the variable inputs.

`simulate_translog_panel()` builds synthetic panels from a known technology in which firms solve their FOCs exactly, so the true elasticities are known; `mc_translog()` runs the Monte Carlo.

## Install

```r
# install.packages("remotes")
remotes::install_github("mondpanther/transelastic")
```

Base R only (no dependencies beyond `stats`).

## Example

```r
library(transelastic)
tl    <- translog_tech_ces(rho_ces = -0.3, A_override = list(LE = -0.01))
panel <- simulate_translog_panel(N = 300, years = 2015:2022, tl = tl)
fit   <- translog_gmm(panel)               # inputs L, E, M with K quasi-fixed (defaults)
fit
round(tl$A[1:3, 1:3], 4)      # truth
coef_table(fit)

# any inputs and labels
tl4  <- translog_tech_ces(c(Lab = .25, Ene = .05, Mat = .35, Srv = .15, Cap = .2), rho_ces = -0.3)
p4   <- simulate_translog_panel(N = 300, years = 2015:2022, tl = tl4, sd_w_fe = c(Ene = 1))
fit4 <- translog_gmm(p4, inputs = c("Lab", "Ene", "Mat", "Srv"), fixed = "Cap")
```

Your own data: one row per firm-year with `id`, `year`, log revenue `r`, the log quantity of each input and the bill of each variable input in the money units of revenue (by default columns `l, e, m, k` and `le, ee, me`; `x =`, `bill =`, `k =`, `r =` name other columns). Estimate sector by sector; `lasso = "bic"` lets the data decide which curvature terms to keep; `predict_firm()` gives markups and elasticities for every firm-year.

## Repository layout

- `R/` — the package
- `tests/` — testthat
- `site/` — Quarto website incl. the shinylive Monte Carlo lab (`site/app/app.R`); `Rscript site/build_app_page.R && quarto render site` rebuilds `docs/`
- `docs/` — the rendered site, served by GitHub Pages (Settings → Pages → branch `main`, folder `/docs`)

## Licence

MIT. Please cite the paper if you use the estimator.

# MC-PLS for multilevel SEMs

Simulation study comparing the multilevel MC-PLS estimator in `plssem`
(`pls(..., cluster = )`) with Mplus BAYES, ML and WLSMV (via `modsem::modsem_mplus()`),
using continuous and ordinal indicators, in a two-level random intercept SEM.

## Population model

The random intercept model of Depaoli & Clifton (2015, Figure 1): a latent
covariate (X) and a latent outcome (Y) at both levels, each measured by three
indicators. The residual variances of the indicators are free (non-zero) at
both levels. In their (unstandardized) model the loadings and paths are 1, and
with ICC = .02 the variances are .98 (X, residual of Y) and 1.74 (indicator
residuals) within, and .02 and .035 between. All parameters are standardized
at each level here:

| Parameter          | Within (level 1) | Between (level 2) |
|--------------------|------------------|-------------------|
| Loadings X (3)     | .600             | .603              |
| Loadings Y (3)     | .728             | .730              |
| Structural         | `Yw ~ .707 Xw`   | `Yb ~ .707 Xb`    |

- The ICC (the same for all indicators) is a design factor. The standardized
  parameters at each level are the same for all ICCs.
- The latent variables have different names at each level (`*w`/`*b`), as
  Mplus requires.
- The data are generated without standardizing the latent variables in each
  sample (see `without_lv_standardization()` in `R/utils.R`), and the
  thresholds are applied to the latent response variables, which are
  standardized in the population (`sim_ord_data(..., standardize = FALSE)`).

## Design

| Factor                 | Levels                                          |
|------------------------|-------------------------------------------------|
| Cluster size (n)       | 5, 10, 20                                       |
| Number of clusters (k) | 40, 50, 100, 200                                |
| ICC                    | .02, .05, .10, .20, .40                         |
| Data                   | continuous, 2 categories, 4 categories          |

- This gives 3 × 4 × 5 × 3 = 180 cells, with R = 200 replications per `run.id`.
- n, k and the ICCs follow Depaoli & Clifton (2015).
- Binary data are cut at 0 (as in Depaoli & Clifton, 2015). The four
  categories use the thresholds of Holtmann et al. (2016): -.5, 0 and .5 for a
  latent response variable with variance 3.08, i.e., -.285, 0 and .285 when
  standardized (proportions of about .39, .11, .11 and .39).

## Estimators

- **MC-PLS:** `plssem::pls()` with 500 bootstrap samples for the SEs.
- **Bayes:** Mplus `ESTIMATOR = BAYES` with default priors and
  `FBITERATIONS = 50000`, i.e., a fixed number of 50,000 iterations with the
  first half as burn-in, as in Depaoli & Clifton (2015).
- **ML:** Mplus `ESTIMATOR = MLR` (as in Depaoli & Clifton, 2015), only for
  continuous data. With ordinal indicators ML requires eight dimensions of
  numerical integration (Depaoli & Clifton, 2015), and isn't feasible.
- **WLSMV:** Mplus `ESTIMATOR = WLSMV`, only for ordinal data, as in Depaoli &
  Clifton (2015, WLSM for binary data) and Holtmann et al. (2016).

Both standardized and unstandardized estimates are recorded. True values are
only defined for the standardized ones, so `true` is `NA` for the
unstandardized rows. Level-2 parameters have the suffix `.l2`. The ICCs
(`icc.*`) are only estimated by MC-PLS. The `method` column is `MC-PLS`,
`Bayes`, `ML` or `WLSMV`.

## Inadmissible solutions

See `analyze.R`. As in Slupphaug et al. (2026), poor point estimates and poor
standard errors are distinguished, separately for each estimator:

- A solution is inadmissible if the estimator failed or flagged it as
  inadmissible, or if a standardized loading or path is missing or exceeds one
  in absolute value. MC-PLS estimates at the bound of the root-finding
  algorithm (e.g., a loading of 0.999) are the best attainable solution, and
  thus admissible.
- The standard errors of an (admissible) solution are inadmissible if a
  standardized loading or path has a missing SE or an SE above one.

Bias is computed from the admissible solutions, and the SE/SD ratio and the
coverage from the solutions with admissible SEs (the SD from all admissible
solutions). The SE/SD ratio and the coverage are only reported for cells with
at least 100 replications with admissible SEs.

## References

- Depaoli, S., & Clifton, J. P. (2015). A Bayesian approach to multilevel
  structural equation modeling with continuous and dichotomous outcomes.
  *Structural Equation Modeling, 22*(3), 327–351.
  https://doi.org/10.1080/10705511.2014.937849
- Holtmann, J., Koch, T., Lochner, K., & Eid, M. (2016). A comparison of ML,
  WLSMV, and Bayesian methods for multilevel structural equation models in
  small samples: A simulation study. *Multivariate Behavioral Research, 51*(5),
  661–680. https://doi.org/10.1080/00273171.2016.1208074

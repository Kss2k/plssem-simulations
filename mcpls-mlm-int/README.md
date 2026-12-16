# MC-PLS for multilevel SEMs with latent interactions and a binary outcome

Simulation study comparing the multilevel MC-PLS estimator in `plssem`
(`pls(..., cluster = )`) with Mplus BAYES, with default (Bayes) and
informative (Bayes-IN) priors (via `modsem::modsem_mplus()`). It uses the
two-level SEMs with a within-level, cross-level or between-level latent
interaction of Cox & Kelcey (2025), where the latent outcome is replaced by a
single binary observed outcome `y`.

## Population models

Cox & Kelcey (2025, Figure 1, Table 1). In the within and cross models there
are three factors at each level: X and Z have three continuous indicators
each, and Y has the single binary indicator `y`. In the between model, X and Z
and their indicators are located solely at the between level (their Eq. 6 and
Figure 1c), so `y` is the only variable at both levels. In their unstandardized model, the loadings are 1, the factor
variances are 1, and Cov(X, Z) = .25 at both levels. The residual variances of
the indicators and of Y are .8 (within) and .2 (between). The main effects are
.4 and the interaction is .2. All parameters are standardized at each level
here (see `sim.R`):

| Model   | Level 1 (within)               | Level 2 (between)              |
|---------|--------------------------------|--------------------------------|
| within  | `Yw ~ .359 Xw + .359 Zw + .179 Xw:Zw` | `Yb ~ .516 Xb + .516 Zb`  |
| cross   | `Yw ~ .359 Xw + .359 Zw + .180 Xw:Zb` | `Yb ~ .516 Xb + .516 Zb`  |
| between | only `y` (no predictors)        | `Yb ~ .499 Xb + .499 Zb + .250 Xb:Zb` |

- **Loadings:** .745 (within) and .913 (between). The between-only indicators
  of the between model also have loadings of .913.
- **ICCs:** .40 for the indicators of X and Z in the within and cross models.
  The ICC of y\* follows from the model: .326 for the within and cross models,
  .445 for the between model.
- **Interaction scaling:** the interaction is the effect of the product of the
  standardized factors. With a cross-level product, the within level variance
  of Y is pooled over the clusters (Var(Xw Zb) = 1).
- **Thresholds:** y is cut from its latent response variable, which is
  standardized in the population (`sim_ord_data(..., standardize = FALSE)`).

## Design

| Factor                 | Levels                                                    |
|------------------------|-----------------------------------------------------------|
| Model                  | within, cross, between                                    |
| Cluster size (n)       | 20, 50                                                    |
| Number of clusters (k) | 30, 60, 90                                                |
| Threshold of y         | 0 (Symmetric), .36 (Moderate), 1.04 (Extreme), −.36 (Alt.Mod), −1.04 (Alt.Ext) |

- **Cells:** 3 × 2 × 3 × 5 = 90 cells, with R = 200 replications per `run.id`.
- **Sample sizes:** n and k follow Cox & Kelcey (2025).
- **Thresholds:** these are the binary conditions of Slupphaug, Mehmetoglu &
  Mittner (2026), based on Rhemtulla et al. (2012). The Alt.\* conditions
  mirror the others, except for the sign of the interaction relative to the
  main effects.

## Estimators

- **MC-PLS:** `plssem::pls()` with delta-method SEs from 5 Monte-Carlo
  Jacobians (`mc.delta.jacobian.k = 5`). The covariance matrix of the
  auxiliary statistics is estimated in one of two ways, with the same seed, so
  the point estimates are identical:
  - **`MC-PLS-Boot`:** a cluster bootstrap with 500 draws.
  - **`MC-PLS-Jack`:** a delete-1-cluster jackknife, i.e., k replicates.
  - **Outcome:** `y` is specified as a single-indicator composite at each
    level (`Yw <~ y`, `Yb <~ y`). The standardized loading of a
    single-indicator factor (`=~`) is 1, so it would always end at the bound
    of the root-finding algorithm.
- **Bayes:** Mplus `ESTIMATOR = BAYES` with default priors (v3: except for the
  loadings, see below). The ANALYSIS
  settings come from Cox & Kelcey's Mplus scripts (OSF): a maximum of 20,000
  iterations, `VARIANCE = 0.01` and `burnin = (10000)`.
  - **Identification (v2):** the first loading of each factor is fixed to 1
    (marker variable), with free factor variances at both levels. In v1 (as
    in Cox & Kelcey) the factor variances were fixed to 1. Then the sign of
    the between-level moderator (Zb) of the cross-level model isn't
    identified: the chains often ended in mirrored modes (non-convergence),
    and 14% of the converged fits had the mirrored solution. In a pilot (30
    cross-level data sets), the marker identification increased convergence
    from 10/30 to 21/30, without sign flips. More iterations (50,000) didn't
    help, and sign-anchoring priors on the loadings (with the variances fixed
    to 1) helped less (16–17/30).
  - **Loading priors (v3):** weakly informative N(1, 1) priors on the
    non-marker loadings (both levels), and default priors otherwise. With the
    marker identification alone (v2), 18% of the cross-level fits didn't
    converge, and 1.6% of the converged fits ended in a degenerate mode with
    a reversed sign of Zb (its variance close to zero, and loadings of about
    −2.6 for z2 and z3). In a pilot with 108 cross-level data sets of v2 (42
    reversed, 42 non-converged, 24 normal), the priors gave 100/108 converged
    fits without reversed signs, against 66/108 (42 reversed) without them.
    An IG(2, .5) prior on the between-level factor variances helped less
    (72/108, 6 reversed), positivity constraints on the loadings of Zb
    similarly (98/108, but 10 crashed runs), and effects coding isn't
    available with `ESTIMATOR = BAYES`.
  - **Minimum iterations:** `BITERATIONS = 20000 (5000)`, i.e., at least 5,000
    iterations (Cox & Kelcey: `20000 (0)`). Otherwise the chains can stop early
    with a small effective sample size.
  - **Non-convergence:** a fit that doesn't reach the PSR criterion within
    20,000 iterations returns no estimates and is recorded as failed.
  - **`VARIANCE = 0.01`:** the cross-level model needs it. Without it, the
    chains didn't converge within 20,000 iterations, even with k = 300.
  - **`burnin`:** it didn't change the chains in our tests.
  - **Not copied:** their between-level `x21 x22 x23 on x21@0;`, which didn't
    change the chains either.
- **Bayes-IN:** as Bayes (also with marker identification), but with the
  priors of Cox & Kelcey's BAYES-IN script:
  - **Loadings:** N(1, .8) (within) and N(1, .2) (between) for the non-marker
    loadings, as in their script (the prior variance is the residual variance
    of the indicators in their metric). With their population values (loadings
    and factor variances of 1) the marker identification coincides with
    theirs, and relative loadings don't depend on the scale of the indicators.
  - **Paths:** N(pop, 1), with pop in our (marker) metric: .775 for the main
    effects and .671 for the interaction (within and cross-level models), and
    .490 and .268 (between-level model).
  - **Between-level residual variance of y\*:** IG(3, 0.5), with mean .25 (the
    true value), as in their IG(3, 2 * pop).
- **Standardized Mplus estimates:** computed in MODEL CONSTRAINT (`:=`), using
  the definitions of the true values (see `mplus_syntax()`). With a binary y
  (probit), Mplus fixes the within-level residual variance of y\* to 1.

Result files of v1 (variances fixed to 1), v2 (marker identification) and v3
(v2 with N(1, 1) loading priors for Bayes) are distinguished by their `run.id`
(`results-v1-*`, `results-v2-*` and `results-v3-*`, with different seeds);
`analyze.R` reads one version (`version`).

The `method` column is `MC-PLS-Boot`, `MC-PLS-Jack`, `Bayes` or `Bayes-IN`. Level-2 parameters
have the suffix `.l2`. The ICCs (`icc.*`) are only estimated by MC-PLS.

## References

- Cox, K., & Kelcey, B. (2025). Comparing Bayesian estimation and
  structural-after-measurement approaches for structural equation models with
  latent interactions and complex data structures. *Behavior Research Methods,
  57*, 320.
- Rhemtulla, M., Brosseau-Liard, P. É., & Savalei, V. (2012). When can
  categorical variables be treated as continuous? *Psychological Methods,
  17*(3), 354–373.
- Slupphaug, K. S., Mehmetoglu, M., & Mittner, M. (2026). Consistent estimates
  from biased estimators: Monte-Carlo consistent partial least squares for
  latent interaction models with ordinal indicators.

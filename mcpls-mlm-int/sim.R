# ──────────────────────────────────────────────────────────────────────────────
# Setup
# ──────────────────────────────────────────────────────────────────────────────
devtools::load_all() # load custom utils

library(mvtnorm)
library(tidyr)
library(dplyr)
library(modsem) # v.1.0.25
library(plssem) # v.0.2.1

.root_info   <- set_project_root()
setwd("mcpls-mlm-int")

# Absolute path, so parallel workers (which do not inherit the master's working
# directory) read/write results in the right place regardless of their wd.
PROJECT_ROOT <- .root_info$project.root
RESULTS_DIR <- normalizePath("results", mustWork = FALSE)
dir.create(RESULTS_DIR, showWarnings = FALSE)

# Log file for this session. A new file is created at each startup (so the logs
# of previous sessions are kept), and each (parallel) worker appends a line for
# every finished iteration, as the live output of the workers isn't visible when
# running in parallel. Follow it with e.g. `tail -f logs/log-<stamp>.txt`.
LOG_DIR  <- normalizePath("logs", mustWork = FALSE)
dir.create(LOG_DIR, showWarnings = FALSE)
LOG_FILE <- file.path(LOG_DIR, sprintf("log-%s.txt", format(Sys.time(), "%Y-%m-%d-%H-%M-%S")))

write_log <- function(...) {
  line <- sprintf("[%s | pid %d] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  Sys.getpid(), paste0(...))
  cat(line, "\n", file = LOG_FILE, append = TRUE, sep = "")
}

write_log("Session started")

# Run settings. Edit these before sourcing/running this script in R.
checkIfExists <- TRUE
R             <- 200L
run.id        <- NULL

parallel  <- TRUE
n.workers <- 12

# ──────────────────────────────────────────────────────────────────────────────
# Model+Parameters
# ──────────────────────────────────────────────────────────────────────────────

# Where the different parts of the setup come from:
#
# - Population models (structure and parameter values): Cox & Kelcey (2025,
#   Figure 1 and Table 1), i.e., two-level SEMs with a within-level (Xw:Zw),
#   cross-level (Xw:Zb) or between-level (Xb:Zb) latent interaction. Unlike
#   Cox & Kelcey, the latent outcome (Y, three indicators) is replaced by a
#   single binary observed outcome (y). The standardized parameters are
#   computed from their unstandardized values below.
# - Design (number of clusters k and cluster size n): Cox & Kelcey (2025,
#   "Data generation"), n2 = 30, 60, 90 and n1 = 20, 50.
# - Two-level decomposition: each indicator is the sum of an (independent)
#   within and between component, scaled such that the ICC is
#   Var(y^B) / (Var(y^B) + Var(y^W)). See `sim_cont_data()` in `R/utils.R`.
# - Categorization: y is cut from a continuous latent response variable
#   (Muthén, 1984), standardized in the population. The thresholds of the
#   binary conditions of Slupphaug, Mehmetoglu & Mittner (2026), which follow
#   Rhemtulla et al. (2012). The indicators of X and Z are continuous.
# - Estimators:
#   - MC-PLS: 500 bootstrap samples for the standard errors, as in Slupphaug,
#     Mehmetoglu & Mittner (2026).
#   - Bayes (Mplus): Mplus default (diffuse) priors, with the ANALYSIS
#     settings of Cox & Kelcey's (2025) Mplus scripts (OSF):
#     BITERATIONS = 20000 (0), i.e., a maximum of 20,000 iterations to reach
#     the (default) PSR convergence criterion, VARIANCE = 0.01 and
#     burnin = (10000). Fits which don't converge don't produce estimates.
#     The factors are identified by fixing their variances to one (at both
#     levels), as in Cox & Kelcey (2025).
#     - VARIANCE = 0.01 is needed for the cross-level model: without it the
#       chains didn't converge in 20,000 iterations even with k = 300 (with
#       it, after about 5,600). burnin = (10000) didn't change the chains.
#     - Not copied: their scripts also contain `x21 x22 x23 on x21@0;` at the
#       between level (a fixed zero regression of the moderator's
#       indicators), which didn't change the chains either.
#   - Bayes-IN (Mplus): as Bayes, but with the informative priors of Cox &
#     Kelcey's BAYES-IN script, rescaled to our metric (see `mplus_syntax()`):
#     N(pop, theta) for the loadings, where theta is the residual variance of
#     the indicators at that level, N(pop, 1) for the paths, and IG(3, 2 * pop)
#     (i.e., a mean equal to the true value) for the between level residual
#     variance of y.
#   - The standardized Mplus estimates are computed in MODEL CONSTRAINT (`:=`),
#     using the same definitions as for the true values (see
#     `mplus_syntax()`). Mplus's own standardization isn't used, as it isn't
#     available for (cross-level) latent interactions.
# - Not from the literature: the single binary outcome, the thresholds, and
#   standardizing all parameters at each level; the latent variables aren't
#   standardized in each sample (see `without_lv_standardization()` in
#   `R/utils.R`).
#
# References:
#   Cox, K., & Kelcey, B. (2025). Comparing Bayesian estimation and
#     structural-after-measurement approaches for structural equation models
#     with latent interactions and complex data structures. Behavior Research
#     Methods, 57, 320.
#   Muthén, B. (1984). A general structural equation model with dichotomous,
#     ordered categorical, and continuous latent variable indicators.
#     Psychometrika, 49(1), 115-132.
#   Rhemtulla, M., Brosseau-Liard, P. É., & Savalei, V. (2012). When can
#     categorical variables be treated as continuous? A comparison of robust
#     continuous and categorical SEM estimation methods under suboptimal
#     conditions. Psychological Methods, 17(3), 354-373.
#   Slupphaug, K. S., Mehmetoglu, M., & Mittner, M. (2026). Consistent
#     estimates from biased estimators: Monte-Carlo consistent partial least
#     squares for latent interaction models with ordinal indicators.

# Population values of Cox & Kelcey (2025, Table 1). The factors (X, Z) have
# unit variances at both levels, the loadings are 1, and the residual
# variances of the indicators and of the outcome are .8 (within) and .2
# (between). This reproduces their reported R^2 (about 33% within and 66%
# between, with the interaction explaining about 3% of the within variance).
CK <- list(
  lambda  = 1,    # loadings
  theta.w = 0.8,  # residual variances of the indicators, within
  theta.b = 0.2,  # residual variances of the indicators, between
  cov     = 0.25, # Cov(X, Z), both levels
  beta    = 0.4,  # main effects, both levels
  inter   = 0.2,  # interaction
  sigma2  = 0.8,  # residual variance of Y, within
  tau2    = 0.2   # residual variance of Y, between
)

# Explained variance of two correlated predictors with equal effects, and of
# the product of two (standardized) factors. For a within-level or
# between-level product Var(XZ) = 1 + Cov(X, Z)^2, and for a cross-level
# product Var(Xw Zb) = 1, as Xw and Zb are independent. The products are
# uncorrelated with the main effects (normal factors with mean zero).
var_main <- 2 * CK$beta^2 + 2 * CK$beta^2 * CK$cov
var_prod <- c(within = 1 + CK$cov^2, cross = 1, between = 1 + CK$cov^2)

# Variances of Y at each level, by model. In the between model Y has no
# predictors at the within level (Cox & Kelcey, 2025, Eq. 6).
var_w <- c(
  within  = var_main + CK$inter^2 * var_prod[["within"]] + CK$sigma2,
  cross   = var_main + CK$inter^2 * var_prod[["cross"]]  + CK$sigma2,
  between = CK$sigma2
)

var_b <- c(
  within  = var_main + CK$tau2,
  cross   = var_main + CK$tau2,
  between = var_main + CK$inter^2 * var_prod[["between"]] + CK$tau2
)

# Standardized loadings (the same for all indicators) and ICCs
lambda.w <- CK$lambda / sqrt(CK$lambda^2 + CK$theta.w)
lambda.b <- CK$lambda / sqrt(CK$lambda^2 + CK$theta.b)
icc.ind  <- (CK$lambda^2 + CK$theta.b) / (2 * CK$lambda^2 + CK$theta.w + CK$theta.b)
icc.y    <- var_b / (var_w + var_b)

round(c(lambda.w = lambda.w, lambda.b = lambda.b, icc.ind = icc.ind), 3)
#> lambda.w lambda.b  icc.ind
#>    0.745    0.913    0.400
round(icc.y, 3)
#>  within   cross between
#>   0.326   0.326   0.445

# Standardized paths. The interaction is standardized with the standard
# deviations of X and Z (i.e., as the effect of the product of the
# standardized factors), as in `plssem`.
std_w <- \(b, m) b / sqrt(var_w[[m]])
std_b <- \(b, m) b / sqrt(var_b[[m]])

# The population syntax (used for simulating the data with `plssem`), where
# all parameters are standardized at each level. Mplus requires different
# names for the latent variables at each level, so we use `*w` (within) and
# `*b` (between). In the cross-level model Zb is the moderator.
population_syntax <- function(paths.l1, paths.l2) {
  f <- \(x) sprintf("%.4f", x)
  sprintf('
    level: 1
      Xw =~ %1$s * x1 + %1$s * x2 + %1$s * x3
      Zw =~ %1$s * z1 + %1$s * z2 + %1$s * z3
      Yw =~ 1 * y
      Xw ~~ %3$s * Zw
      %4$s
    level: 2
      Xb =~ %2$s * x1 + %2$s * x2 + %2$s * x3
      Zb =~ %2$s * z1 + %2$s * z2 + %2$s * z3
      Yb =~ 1 * y
      Xb ~~ %3$s * Zb
      %5$s
  ', f(lambda.w), f(lambda.b), f(CK$cov), paths.l1, paths.l2)
}

path_syntax <- function(lhs, rhs, est) {
  if (!length(rhs)) return("")
  paste0(lhs, " ~ ", paste0(sprintf("%.4f * %s", est, rhs), collapse = " + "))
}

# Paths of each model (unstandardized values of Cox & Kelcey), see
# Cox & Kelcey (2025, Eqs. 3, 5 and 6)
paths <- list(
  within = list(
    l1 = c(Xw = CK$beta, Zw = CK$beta, `Xw:Zw` = CK$inter),
    l2 = c(Xb = CK$beta, Zb = CK$beta)
  ),
  cross = list(
    l1 = c(Xw = CK$beta, Zw = CK$beta, `Xw:Zb` = CK$inter),
    l2 = c(Xb = CK$beta, Zb = CK$beta)
  ),
  between = list(
    l1 = numeric(0L),
    l2 = c(Xb = CK$beta, Zb = CK$beta, `Xb:Zb` = CK$inter)
  )
)

# Mplus syntax with labels, where the standardized parameters are computed
# in MODEL CONSTRAINT (`:=`), with the same definitions as the true values.
# For a binary y (probit), Mplus fixes the within level residual variance of
# y* to one. `std.map` maps the `:=` parameters to the parameter names of
# `plssem` (see `par_keys()`). Mplus names are at most 8 characters. As the
# factor variances are fixed to one, the covariances of X and Z are already
# correlations, and are taken from the unstandardized solution (a copy in
# MODEL CONSTRAINT only triggers Mplus warnings about perfectly correlated
# parameters).
mplus_syntax <- function(l1, l2) {
  ind <- c("x1", "x2", "x3", "z1", "z2", "z3")
  lv  <- c("X", "X", "X", "Z", "Z", "Z")

  measurement <- function(lev) {
    lab <- paste0("l", lev, 1:6) # loadings
    res <- paste0("t", lev, 1:6) # residual variances
    lvs <- paste0(lv, lev)
    out <- c(
      sprintf("%1$s =~ NA*%2$s + %3$s", unique(lvs), ind[c(1, 4)],
              tapply(paste0(lab, "*", ind), lvs, paste0, collapse = " + ")[unique(lvs)]),
      paste0(ind, " ~~ ", res, "*", ind),
      paste0(unique(lvs), " ~~ 1*", unique(lvs)),
      sprintf("X%1$s ~~ c%1$s*Z%1$s", lev)
    )

    std  <- sprintf("sl%1$s%2$d := l%1$s%2$d / sqrt(l%1$s%2$d^2 + t%1$s%2$d)", lev, 1:6)
    keys <- paste0(lvs, "=~", ind)

    if (lev == "b") keys <- paste0(keys, ".l2")
    names(keys) <- sprintf("sl%s%d", lev, 1:6)

    list(syntax = out, std = std, keys = keys)
  }

  # Explained variance of y (Mplus metric), given the labels of the paths
  explained <- function(lab, lev) {
    main <- lab[c(paste0("X", lev), paste0("Z", lev))]
    prod <- lab[setdiff(names(lab), names(main))]

    terms <- c(
      sprintf("%s^2", main),
      sprintf("2*%s*%s*c%s", main[[1L]], main[[2L]], lev)
    )

    if (length(prod)) {
      vprod <- if (names(prod) == "Xw:Zb") "1" else sprintf("(1 + c%s^2)", lev)
      terms <- c(terms, sprintf("%s^2*%s", prod, vprod))
    }

    paste0(terms, collapse = " + ")
  }

  mw <- measurement("w")
  mb <- measurement("b")

  labels <- \(prefix, x) stats::setNames(sprintf("%s%d", prefix, seq_along(x)), names(x))
  lab1   <- labels("b", l1)
  lab2   <- labels("g", l2)

  # In the between model y has no predictors at the within level. A fixed
  # path keeps y at both levels (otherwise it is treated as a between level
  # variable).
  struct1 <- if (length(l1)) {
    sprintf("y ~ %s", paste0(lab1, "*", names(l1), collapse = " + "))
  } else {
    "y ~ 0*Xw"
  }

  struct2 <- c(
    sprintf("y ~ %s", paste0(lab2, "*", names(l2), collapse = " + ")),
    "y ~~ ty*y"
  )

  std <- c(mw$std, mb$std)
  keys <- c(mw$keys, mb$keys)

  if (length(l1)) {
    std <- c(std, sprintf("VW := %s + 1", explained(lab1, "w")),
             sprintf("s%1$s := %1$s / sqrt(VW)", lab1))
    keys <- c(keys, stats::setNames(paste0("Yw~", names(l1)), paste0("s", lab1)))
  }

  std <- c(std, sprintf("VB := %s + ty", explained(lab2, "b")),
           sprintf("s%1$s := %1$s / sqrt(VB)", lab2))
  keys <- c(keys, stats::setNames(paste0("Yb~", names(l2), ".l2"), paste0("s", lab2)))

  syntax <- paste0(c(
    "level: 1", mw$syntax, struct1,
    "level: 2", mb$syntax, struct2,
    "", std
  ), collapse = "\n")

  # True values in the Mplus metric (factor variances of one, and a within
  # level residual variance of y* of one), for the priors of Bayes-IN
  sy  <- sqrt(CK$sigma2)
  pop <- c(
    stats::setNames(rep(lambda.w * sqrt(1 - icc.ind), 6), paste0("lw", 1:6)),
    stats::setNames(rep(lambda.b * sqrt(icc.ind), 6), paste0("lb", 1:6)),
    stats::setNames(l1 / sy, lab1),
    stats::setNames(l2 / sy, lab2)
  )

  # Priors of Cox & Kelcey's BAYES-IN script, where the loadings (1) have
  # N(1, .8) (within) and N(1, .2) (between) priors, i.e., with the residual
  # variances of the indicators as prior variances, the paths N(pop, 1)
  # priors, and the residual variances of Y IG(3, 2 * pop) priors (e.g.,
  # IG(3, .4) between). Here the indicators have a total variance of one
  # instead of three, so the loadings are .577 with residual variances of
  # .267 (within) and .067 (between). The within level residual variance of
  # y* is fixed (probit).
  theta.w.m <- (1 - icc.ind) * (1 - lambda.w^2)
  theta.b.m <- icc.ind * (1 - lambda.b^2)
  ty.m      <- CK$tau2 / CK$sigma2

  prior.var <- c(
    stats::setNames(rep(theta.w.m, 6), paste0("lw", 1:6)),
    stats::setNames(rep(theta.b.m, 6), paste0("lb", 1:6)),
    stats::setNames(rep(1, length(lab1) + length(lab2)), c(lab1, lab2))
  )

  priors <- c(
    as.list(sprintf("N(%.4f, %.4f)", pop, prior.var[names(pop)])) |> stats::setNames(names(pop)),
    list(ty = sprintf("IG(3, %.4f)", 2 * ty.m)) # mean = .25 (the true value)
  )

  list(syntax = syntax, std.map = keys, priors = priors, pop.mplus = pop)
}

models <- lapply(stats::setNames(nm = names(paths)), FUN = \(m) {
  l1 <- paths[[m]]$l1
  l2 <- paths[[m]]$l2

  syntax <- population_syntax(
    paths.l1 = path_syntax("Yw", names(l1), std_w(l1, m)),
    paths.l2 = path_syntax("Yb", names(l2), std_b(l2, m))
  )

  mplus <- mplus_syntax(l1, l2)

  list(
    syntax       = syntax,
    syntax.est   = get_estimation_syntax(syntax),
    syntax.mplus = mplus$syntax,
    std.map      = mplus$std.map,
    priors       = mplus$priors,
    icc          = c(stats::setNames(rep(icc.ind, 6), c(paste0("x", 1:3), paste0("z", 1:3))),
                     y = icc.y[[m]])
  )
})


# The true values are only known for the standardized parameters, but
# we also record the unstandardized estimates. Parameters at level 2
# get a `.l2` suffix (as in `plssem`). The ICCs are only estimated by MC-PLS.
# The (fixed) loadings of the single indicator y are dropped.
get_true_values <- function(syntax, icc = NULL) {
  levels <- split_levels(modsemify(syntax))

  std <- do.call(rbind, lapply(1:2, FUN = \(l) {
    pt <- levels[[l]]
    pt <- pt[pt$op %in% c("=~", "~", "~~") & !(pt$op == "=~" & pt$rhs == "y"), , drop = FALSE]

    data.frame(
      par   = paste0(pt$lhs, pt$op, pt$rhs, if (l == 2L) ".l2" else ""),
      true  = as.numeric(pt$mod),
      level = l
    )
  }))

  ustd <- std
  ustd$true <- NA_real_

  out <- rbind(
    cbind(std, type = "standardized"),
    cbind(ustd, type = "unstandardized")
  )

  # ICCs of the (latent response) indicators, only estimated by MC-PLS
  if (length(icc)) {
    out <- rbind(out, data.frame(
      par   = paste0("icc.", names(icc)),
      true  = unname(icc),
      level = NA_integer_,
      type  = "standardized"
    ))
  }

  out$key <- paste(out$type, out$par, sep = ":")
  out
}


# Thresholds of the binary conditions of Slupphaug, Mehmetoglu & Mittner
# (2026), following Rhemtulla et al. (2012), applied to the latent response
# variable of y (standardized in the population). The proportions of y = 1
# are about .50 (Symmetric), .36 (Moderate), .15 (Extreme), .64 (Alt.Mod)
# and .85 (Alt.Ext). As y* is symmetric, Alt.* mirror the corresponding
# conditions, except for the sign of the interaction relative to the main
# effects.
list_thresholds <- list(
  Symmetric = list(`2` = c( 0.00)),
  Moderate  = list(`2` = c( 0.36)),
  Extreme   = list(`2` = c( 1.04)),
  Alt.Mod   = list(`2` = c(-0.36)),
  Alt.Ext   = list(`2` = c(-1.04))
)


# Design from Cox & Kelcey (2025)
n <- c(20, 50)     # within cluster sample size (n1)
k <- c(30, 60, 90) # number of clusters (n2)

# Data conditions (only binary y)
data.conditions <- data.frame(
  ncat = "2",
  skew = names(list_thresholds)
)

# Set up selection indices which are crossed
idx.model <- seq_along(models)
idx.n     <- seq_along(n)
idx.k     <- seq_along(k)
idx.data  <- seq_len(NROW(data.conditions))

IDX <- expand.grid(
  model = idx.model,
  n     = idx.n,
  k     = idx.k,
  data  = idx.data
)

IDX$ncat <- data.conditions$ncat[IDX$data]
IDX$skew <- data.conditions$skew[IDX$data]

# ──────────────────────────────────────────────────────────────────────────────
# Estimators
# ──────────────────────────────────────────────────────────────────────────────

# Keys for matching the estimates to the true values, see `get_true_values()`
par_keys <- function(par, type) {
  paste0(type, ":", par$lhs, par$op, par$rhs, ifelse(par$level %in% 2, ".l2", ""))
}


est_pls <- function(model, data, ...) {
  fit <- plssem::pls(model, data, ...)

  spar <- as.data.frame(plssem::parameter_estimates(fit))
  upar <- as.data.frame(plssem::unstandardized_estimates(fit))

  coef <- rbind(
    cbind(spar$est, spar$se, spar$ci.lower, spar$ci.upper),
    cbind(upar$est, upar$se, upar$ci.lower, upar$ci.upper)
  )

  rownames(coef) <- c(par_keys(spar, "standardized"), par_keys(upar, "unstandardized"))
  colnames(coef) <- c("est", "se", "ci.lower", "ci.upper")

  # ICCs, with (Wald) confidence intervals
  for (p in "icc") {
    x <- fit@params[[p]]
    if (!length(x)) next

    x.se <- fit@params[[paste0(p, ".se")]]
    x.se <- if (is.null(x.se)) rep(NA_real_, length(x)) else unname(x.se[names(x)])

    x.coef <- cbind(est = unname(x), se = x.se, ci.lower = unname(x) - qnorm(0.975) * x.se,
                    ci.upper = unname(x) + qnorm(0.975) * x.se)
    rownames(x.coef) <- paste0("standardized:", p, ".", names(x))
    coef <- rbind(coef, x.coef)
  }

  # NOTE: `checkIfParTableIsAdmissible()` doesn't work for multilevel models
  attr(coef, "admissible") <- is_admissible(fit)

  # Parameters at the bounds of the root-finding algorithm (best attainable
  # solution within the bounds; reported by plssem > 0.2.1)
  at.bound <- fit@status$at.bound
  if (!is.null(at.bound))
    attr(coef, "at.bound") <- c(paste0("standardized:", at.bound), paste0("unstandardized:", at.bound))

  coef
}


# `std.map` maps the standardized (`:=`) parameters to their keys, see
# `mplus_syntax()`. In the unstandardized solution the outcome y is renamed
# to Yw (level 1) and Yb (level 2), to match the names of `plssem`.
est_mplus <- function(model, data, std.map, ...) {
  fit <- modsem::modsem_mplus(model, data, ...)

  par <- as.data.frame(modsem::parameter_estimates(fit))

  # Mplus is case insensitive, so we map the names back to the
  # (case sensitive) names in the model
  mod   <- modsemify(model)
  vars0 <- setdiff(union(mod$lhs, mod$rhs), "level")
  remap <- function(x) {
    y <- vars0[match(tolower(x), tolower(vars0))]
    ifelse(is.na(y), x, y)
  }

  for (nm in c("lhs", "rhs"))
    par[[nm]] <- remap(par[[nm]])

  isStd <- par$op == ":=" & tolower(par$lhs) %in% tolower(names(std.map))
  spar  <- par[isStd, , drop = FALSE]
  upar  <- par[par$op != ":=", , drop = FALSE]

  upar$lhs[upar$lhs == "y" & upar$level %in% 1] <- "Yw"
  upar$lhs[upar$lhs == "y" & upar$level %in% 2] <- "Yb"

  # The covariances of the factors (with unit variances) are correlations
  isCor <- upar$op == "~~" & upar$lhs != upar$rhs & upar$lhs %in% c("Xw", "Xb") &
    upar$rhs %in% c("Zw", "Zb")
  spar <- rbind(spar, upar[isCor, , drop = FALSE])

  # The confidence intervals are the 95% (posterior) credible intervals
  coef <- rbind(
    cbind(spar$est, spar$std.error, spar$ci.lower, spar$ci.upper),
    cbind(upar$est, upar$std.error, upar$ci.lower, upar$ci.upper)
  )

  # Mplus prints 999 for undefined values, and asterisks for values which
  # are too large
  coef <- matrix(suppressWarnings(as.numeric(coef)), nrow = NROW(coef))
  coef[coef %in% 999] <- NA
  coef[is.na(coef[, 1L]) | is.na(coef[, 2L]), 3:4] <- NA

  keys.std <- ifelse(spar$op == ":=", std.map[match(tolower(spar$lhs), tolower(names(std.map)))],
                     substring(par_keys(spar, ""), 2L))
  rownames(coef) <- c(paste0("standardized:", keys.std), par_keys(upar, "unstandardized"))
  colnames(coef) <- c("est", "se", "ci.lower", "ci.upper")

  # Non-converged models don't produce estimates (i.e., `modsem_mplus()` fails)
  attr(coef, "admissible") <- NROW(spar) == length(std.map) + 2L &&
    all(is.finite(coef[seq_len(NROW(spar)), "est"]))

  coef
}


run_estimators <- function(methods,
                           data_i,
                           ordered,
                           model,
                           true,
                           id,
                           n.i,
                           k.i,
                           skew,
                           ncat,
                           model.id,
                           seed) {
  methods <- match.arg(
    methods,
    choices = c("MC-PLS", "Bayes", "Bayes-IN"),
    several.ok = TRUE
  )

  extra <- list(k = k.i, icc.y = model$icc[["y"]])

  run_one <- function(method) {
    switch(
      method,
      "MC-PLS" = get_output(
        func          = est_pls,
        data          = data_i,
        cluster       = "cluster",
        ordered       = ordered,
        bootstrap     = TRUE,
        boot.R        = 500,
        model         = model$syntax.est,
        true          = true,
        extra         = extra,
        method        = "MC-PLS",
        boot.ncores   = 2,
        boot.parallel = "multicore",
        verbose       = FALSE,
        id            = id,
        n             = n.i,
        skew          = skew,
        ncat          = ncat,
        model.id      = model.id,
        seed          = seed
      ),

      # Mplus BAYES with default priors (Cox & Kelcey's BAYES), and with
      # informative priors (Cox & Kelcey's BAYES-IN). The ANALYSIS settings of
      # Cox & Kelcey's scripts: a maximum of 20,000 iterations to reach the
      # (default) PSR convergence criterion, VARIANCE = 0.01 and a burn-in.
      "Bayes" = ,
      "Bayes-IN" = get_output(
        func             = est_mplus,
        data             = data_i,
        cluster          = "cluster",
        model            = model$syntax.mplus,
        std.map          = model$std.map,
        priors           = if (method == "Bayes-IN") model$priors else NULL,
        true             = true,
        extra            = extra,
        cleanup          = TRUE,
        method           = method,
        processors       = 2,
        categorical      = ordered,
        estimator        = "bayes",
        analysis.options = list(BITERATIONS = "20000 (0)", VARIANCE = "0.01",
                                burnin = "(10000)"),
        n                = n.i,
        id               = id,
        skew             = skew,
        ncat             = ncat,
        model.id         = model.id,
        seed             = seed
      )
    )
  }

  stats::setNames(lapply(methods, run_one), methods)
}


drop_csv_row_names <- function(x) {
  if (NROW(x) && names(x)[[1L]] %in% c("", "X", "X.1")) {
    x <- x[-1L]
  }

  x
}


# ──────────────────────────────────────────────────────────────────────────────
# Run Simulation
# ──────────────────────────────────────────────────────────────────────────────
K             <- NROW(IDX)
total         <- R * K


# ── Parallelisation ───────────────────────────────────────────────────────────
# Set `parallel <- TRUE` to evaluate the R batches concurrently with the
# `future` package. Each batch (one value of the outer `i` index) is fully
# independent: it derives its iteration ids from `i`, sets its own per-iteration
# seeds, and writes its own results CSV. The batches can therefore run in any
# order / in parallel and still reproduce the sequential output exactly.

# The run.id specifies the circumstance the script is running under
# v1-test is for testing. The other run.ids (see below) specify
# different computers running parallel simulations. They of course
# need different seeds, to generate unique results.

LOCAL_SEEDS <- c(
  "v1-test"    = 5972684,
  "v1-tuf"     = 672402,
  "v1-promax"  = 4389613,
  "v1-rebekka" = 3073548
)

if (is.null(run.id)) {
  cat("What run.id do you want to use? Available:\n")
  print(names(LOCAL_SEEDS))
  run.id.idx <- as.integer(readLines(n=1))
  run.id <- names(LOCAL_SEEDS)[[run.id.idx]]
}

write_log(sprintf(
  "run.id = %s, R = %d, cells = %d, iterations = %d, parallel = %s, workers = %d",
  run.id, R, K, total, parallel, if (parallel) n.workers else 1L
))

# The run.id specifies what seed we set
set.seed(LOCAL_SEEDS[[run.id]])

# each iteration has it own seed, such that we can reproduce a specific
# iterartion in isolation (if desired). This seed is appended to the output.
seeds <- floor(runif(total, min = 0, max = 9999999))

# Run a single batch `i` (one full pass over IDX) and return its results.
# Self-contained so it can be called sequentially or dispatched to a future
# worker: ids and seeds are derived from `i`, and it writes its own CSV.
run_batch <- function(i) {
  results.i  <- NULL
  filePrefix <- paste("results", run.id, i, sep = "-")

  files <- dir(RESULTS_DIR)
  match <- startsWith(files, paste0(filePrefix, "-"))

  if (checkIfExists && any(match)) {
    message(sprintf(
      "Skipping iteration batch %d, as it has already been run...", i)
    )
    write_log(sprintf("batch %d: skipped (already run)", i))

    results.i <- read.csv(file.path(RESULTS_DIR, files[which(match)[[1L]]]))
    results.i <- results.i[-1] # drop rownames
    return(results.i)
  }

  for (j in seq_len(NROW(IDX))) {

    idx.modj  <- IDX$model[[j]]
    idx.nj    <- IDX$n[[j]]
    idx.kj    <- IDX$k[[j]]
    idx.skewj <- IDX$skew[[j]]
    idx.ncatj <- IDX$ncat[[j]]

    # `id` is derived from (i, j) so each batch is independent and the ids match
    # the sequential run exactly.
    id    <- (i - 1L) * K + j
    skew  <- as.character(idx.skewj)
    ncat  <- as.character(idx.ncatj)
    n.i   <- n[[idx.nj]]
    k.i   <- k[[idx.kj]]
    model <- models[[idx.modj]]
    seed  <- seeds[[id]]
    true  <- get_true_values(model$syntax, icc = model$icc)

    print_sep()
    cat(sprintf("i=%i, j=%i, id=%i, total=%i, seed = %i\n", i, j, id, total, seeds[id]))
    print_sep()

    set.seed(seeds[id])

    thr <- list_thresholds[[skew]][[ncat]]

    # Only y is cut. The threshold is applied to its (unstandardized) latent
    # response variable, which has a population variance of 1
    data_i <- sim_ord_data(
      syntax      = model$syntax,
      icc         = model$icc,
      cluster     = "cluster",
      n           = n.i,
      k           = k.i,
      thr         = thr,
      choose      = "y",
      standardize = FALSE
    )

    ordered <- "y"

    print_sep()
    cat(sprintf("Iteration %d/%d:\n", id, total))
    print_sep()

    results.ij <- run_estimators(
      methods  = c("MC-PLS", "Bayes", "Bayes-IN"),
      data_i   = data_i,
      ordered  = ordered,
      model    = model,
      true     = true,
      id       = id,
      n.i      = n.i,
      k.i      = k.i,
      skew     = skew,
      ncat     = ncat,
      model.id = idx.modj,
      seed     = seeds[id]
    )

    print(plssem:::plssemParTable(do.call(rbind, unname(results.ij))))
    results.i <- rbind(results.i, do.call(rbind, unname(results.ij)))

    # A failed method has no estimates (see `get_output()`)
    status <- vapply(results.ij, FUN.VALUE = character(1L), FUN = \(r) {
      if (all(is.na(r$est))) "FAILED"
      else if (all(r$admissible)) "admissible"
      else "INADMISSIBLE"
    })

    write_log(sprintf(
      "batch %d, iteration %d/%d (id = %d): model = %s, n = %d, k = %d, ncat = %s, skew = %s | %s",
      i, j, K, id, names(models)[[idx.modj]], n.i, k.i, ncat, skew,
      paste(sprintf("%s: %.1fs, %s", names(results.ij),
                    vapply(results.ij, \(r) r$time[[1L]], numeric(1L)), status),
            collapse = " | ")
    ))
  }

  stamp <- substr(Sys.time(), 1, 16) |>
    stringr::str_replace_all(" ", "-") |>
    stringr::str_replace_all(":", "-")

  filename.sub <- file.path(RESULTS_DIR, sprintf("%s-%s.csv", filePrefix, stamp))
  write.csv(results.i, filename.sub)
  write_log(sprintf("batch %d: finished, wrote %s", i, basename(filename.sub)))

  results.i
}


if (parallel) {
  library(future)
  library(future.apply)

  # Source the project utilities as plain globals so `future` exports them to
  # the workers cleanly, rather than via the devtools::load_all() shadow package
  # (whose name contains a "-" and cannot be attached by name in a worker).
  source(file.path(PROJECT_ROOT, "R", "utils.R"))

  oplan <- plan(multisession, workers = n.workers)
  on.exit(plan(oplan), add = TRUE)

  message(sprintf("Running %d batches across %d workers...", R, n.workers))

  results_list <- future.apply::future_lapply(
    seq_len(R),
    run_batch,
    future.seed     = TRUE,
    future.packages = c("modsem", "plssem", "mvtnorm", "tidyr",
                        "dplyr", "purrr", "stringr", "stats")
  )

} else {
  results_list <- lapply(seq_len(R), run_batch)
}

# Each batch already wrote its own CSV; this is just the in-memory aggregate.
results <- do.call(rbind, results_list)
write_log("Session finished")

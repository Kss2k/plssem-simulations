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
setwd("mcpls-mlm")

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
# - Population model (structure and parameter values): Depaoli & Clifton
#   (2015, Figure 1). The standardized loadings and paths are computed from
#   their unstandardized values below.
# - Design (n, k and the ICCs): Depaoli & Clifton (2015, "Design"). They
#   additionally varied the invariance of the loadings across levels and the
#   priors, which we don't.
# - Two-level decomposition: each indicator is the sum of an (independent)
#   within and between component, y_ij = y^W_ij + y^B_j (Muthén, 1994;
#   Depaoli & Clifton, 2015, Eq. 2), scaled such that the ICC is
#   Var(y^B) / (Var(y^B) + Var(y^W)) (Depaoli & Clifton, 2015, Eq. 7). See
#   `sim_cont_data()` in `R/utils.R` and `plssem:::combineMultilevelData()`.
# - Categorization: the ordinal indicators are cut from continuous latent
#   response variables (Muthén, 1984). The ICCs, loadings and paths therefore
#   refer to the latent response variables.
#   - Binary: cut at 0, as in Depaoli & Clifton (2015, p. 331).
#   - Four categories: the thresholds of Holtmann et al. (2016, Table 1),
#     rescaled to standardized latent response variables (see below).
# - Estimators:
#   - Bayes (Mplus): 50,000 iterations with the first half as burn-in, as in
#     Depaoli & Clifton (2015, "Design"). They used one chain, we use the
#     Mplus default of two. We use the Mplus default priors (Depaoli & Clifton
#     compared diffuse and (weakly) informative priors).
#   - ML (Mplus MLR): as in Depaoli & Clifton (2015, "Estimator"), only for
#     continuous data. With ordinal data ML requires eight dimensions of
#     integration, and isn't feasible (Depaoli & Clifton, 2015, footnote 2;
#     see also Holtmann et al., 2016, p. 663).
#   - WLSMV (Mplus): only for ordinal data, as in Depaoli & Clifton (2015,
#     WLSM for binary data) and Holtmann et al. (2016).
#   - MC-PLS: 500 bootstrap samples for the standard errors, as in Slupphaug,
#     Mehmetoglu & Mittner (2026).
# - Not from the literature: all parameters are standardized at each level,
#   and the ICC is varied without changing them (Depaoli & Clifton instead
#   changed the variances); the latent variables aren't standardized in each
#   sample (see `without_lv_standardization()` in `R/utils.R`).
#
# References:
#   Depaoli, S., & Clifton, J. P. (2015). A Bayesian approach to multilevel
#     structural equation modeling with continuous and dichotomous outcomes.
#     Structural Equation Modeling, 22(3), 327-351.
#     https://doi.org/10.1080/10705511.2014.937849
#   Holtmann, J., Koch, T., Lochner, K., & Eid, M. (2016). A comparison of ML,
#     WLSMV, and Bayesian methods for multilevel structural equation models in
#     small samples: A simulation study. Multivariate Behavioral Research,
#     51(5), 661-680. https://doi.org/10.1080/00273171.2016.1208074
#   Muthén, B. (1984). A general structural equation model with dichotomous,
#     ordered categorical, and continuous latent variable indicators.
#     Psychometrika, 49(1), 115-132.
#   Muthén, B. O. (1994). Multilevel covariance structure analysis.
#     Sociological Methods & Research, 22(3), 376-398.
#   Slupphaug, K. S., Mehmetoglu, M., & Mittner, M. (2026). Consistent
#     estimates from biased estimators: Monte-Carlo consistent partial least
#     squares for latent interaction models with ordinal indicators.

# Random intercept model from Depaoli & Clifton (2015, Figure 1): a latent
# covariate (X) and a latent outcome (Y) at both levels, each measured by three
# indicators, with free (non-zero) residual variances at both levels. In their
# (unstandardized) model the loadings and the structural paths are 1.0, and
# with an ICC of .02 the variances are:
#   within:  Var(Xw) = 0.98, Var(zeta_Yw) = 0.98, Var(eps) = 1.74
#   between: Var(Xb) = 0.02, Var(zeta_Yb) = 0.02, Var(eps) = 0.035
# The standardized parameters (each level is standardized here) are thus:
sqrt(0.98 / (0.98 + 1.74)) # x, within
#> [1] 0.6002450
sqrt(1.96 / (1.96 + 1.74)) # y, within
#> [1] 0.7278253
sqrt(0.02 / (0.02 + 0.035)) # x, between
#> [1] 0.6030227
sqrt(0.04 / (0.04 + 0.035)) # y, between
#> [1] 0.7302967
sqrt(0.98 / 1.96)           # paths, both levels
#> [1] 0.7071068
# The ICC is varied (.02, .05, .10, .20, .40) while the standardized
# parameters at each level are kept fixed.
#
# Mplus requires different names for the latent variables at each level, so
# we use `*w` (within) and `*b` (between).
models <- list(
  random_intercept = list(
    syntax = '
      level: 1
         Xw =~ 0.600 * x1 + 0.600 * x2 + 0.600 * x3
         Yw =~ 0.728 * y1 + 0.728 * y2 + 0.728 * y3
         Yw  ~ 0.707 * Xw
      level: 2
         Xb =~ 0.603 * x1 + 0.603 * x2 + 0.603 * x3
         Yb =~ 0.730 * y1 + 0.730 * y2 + 0.730 * y3
         Yb  ~ 0.707 * Xb
    ',
    ovs = c("x1", "x2", "x3", "y1", "y2", "y3"),
    # For Mplus BAYES the between level factors are identified by fixing their
    # (residual) variances to one, instead of fixing the first loadings. With
    # the first loadings fixed, the Gibbs sampler often gets stuck with a
    # between level variance of (practically) zero, and exploding loadings
    # and paths (i.e., standardized estimates of zero), even with ICC = .40.
    # The standardized solution is unaffected by the choice of identification.
    syntax.bayes = '
      level: 1
         Xw =~ x1 + x2 + x3
         Yw =~ y1 + y2 + y3
         Yw  ~ Xw
      level: 2
         Xb =~ NA * x1 + x2 + x3
         Yb =~ NA * y1 + y2 + y3
         Yb  ~ Xb
         Xb ~~ 1 * Xb
         Yb ~~ 1 * Yb
    '
  )
)

# Estimation syntax of each model
for (m in names(models)) {
  models[[m]]$syntax.est <- get_estimation_syntax(models[[m]]$syntax)
}


# The true values are only known for the standardized parameters, but
# we also record the unstandardized estimates. Parameters at level 2
# get a `.l2` suffix (as in `plssem`). The ICCs are only estimated by MC-PLS.
get_true_values <- function(syntax, icc = NULL) {
  levels <- split_levels(modsemify(syntax))

  std <- do.call(rbind, lapply(1:2, FUN = \(l) {
    pt <- levels[[l]]
    pt <- pt[pt$op %in% c("=~", "~", "~~"), , drop = FALSE]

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


# Binary data are cut at 0 (i.e., the median), as in Depaoli & Clifton (2015).
# The four-point data use the thresholds of Holtmann et al. (2016, Table 1),
# -0.5, 0 and 0.5. In their categorical model the latent response variables
# have between loadings of 0.8, within loadings of 1.2, unit factor variances
# and a within residual variance of 1 (theta parameterization), i.e., a
# variance of 0.8^2 + 1.2^2 + 1 = 3.08 (and an ICC of .64 / 3.08 = .21, which
# they report as .20). For the standardized latent response variables used
# here, the thresholds are thus:
round(c(-0.5, 0, 0.5) / sqrt(3.08), 3)
#> [1] -0.285  0.000  0.285
# giving proportions of about .39, .11, .11 and .39.
list_thresholds <- list(
  Symmetric = list(`2` = c(0.00)),
  Holtmann  = list(`4` = c(-0.285, 0.00, 0.285))
)


# Design from Depaoli & Clifton (2015)
n   <- c(5, 10, 20)                     # within cluster sample size
k   <- c(40, 50, 100, 200)              # number of clusters
icc <- c(0.02, 0.05, 0.10, 0.20, 0.40)  # ICC of all the indicators

# Data conditions. Continuous data (ncat = "Inf") has no thresholds.
data.conditions <- data.frame(
  ncat = c("Inf",  "2",         "4"),
  skew = c("None", "Symmetric", "Holtmann")
)

# Set up selection indices which are crossed
idx.model <- seq_along(models)
idx.n     <- seq_along(n)
idx.k     <- seq_along(k)
idx.icc   <- seq_along(icc)
idx.data  <- seq_len(NROW(data.conditions))

IDX <- expand.grid(
  model = idx.model,
  n     = idx.n,
  k     = idx.k,
  icc   = idx.icc,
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


est_mplus <- function(model, data, ...) {
  fit <- modsem::modsem_mplus(model, data, ...)

  upar <- as.data.frame(modsem::parameter_estimates(fit))
  spar <- as.data.frame(modsem::standardized_estimates(fit))

  # Mplus is case insensitive, so we map the names back to the
  # (case sensitive) names in the model
  mod   <- modsemify(model)
  vars0 <- setdiff(union(mod$lhs, mod$rhs), "level")
  remap <- function(x) {
    y <- vars0[match(tolower(x), tolower(vars0))]
    ifelse(is.na(y), x, y)
  }

  for (nm in c("lhs", "rhs")) {
    upar[[nm]] <- remap(upar[[nm]])
    spar[[nm]] <- remap(spar[[nm]])
  }

  # The confidence intervals are the 95% (posterior) credible intervals for
  # BAYES, and (Wald) confidence intervals for ML and WLSMV
  coef <- rbind(
    cbind(spar$est, spar$std.error, spar$ci.lower, spar$ci.upper),
    cbind(upar$est, upar$std.error, upar$ci.lower, upar$ci.upper)
  )

  # Mplus prints 999 for undefined values (e.g., standardized estimates with
  # a negative variance), and asterisks for values which are too large
  coef <- matrix(suppressWarnings(as.numeric(coef)), nrow = NROW(coef))
  coef[coef %in% 999] <- NA
  coef[is.na(coef[, 1L]) | is.na(coef[, 2L]), 3:4] <- NA # (Wald) intervals of undefined values

  rownames(coef) <- c(par_keys(spar, "standardized"), par_keys(upar, "unstandardized"))
  colnames(coef) <- c("est", "se", "ci.lower", "ci.upper")

  # Non-converged models don't produce estimates (i.e., `modsem_mplus()` fails)
  attr(coef, "admissible") <- all(is.finite(coef[seq_len(NROW(spar)), "est"]))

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
                           icc.i,
                           skew,
                           ncat,
                           model.id,
                           seed) {
  methods <- match.arg(
    methods,
    choices = c("MC-PLS", "Bayes", "ML", "WLSMV"),
    several.ok = TRUE
  )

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
        extra         = list(k = k.i, icc = icc.i),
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

      # Mplus BAYES
      "Bayes" = get_output(
        func             = est_mplus,
        data             = data_i,
        cluster          = "cluster",
        model            = model$syntax.bayes,
        true             = true,
        extra            = list(k = k.i, icc = icc.i),
        cleanup          = TRUE,
        method           = "Bayes",
        processors       = 2,
        categorical      = ordered,
        estimator        = "bayes",
        # As in Depaoli & Clifton (2015): a fixed number of 50,000 iterations,
        # where the first half is discarded as burn-in (Mplus default)
        analysis.options = list(FBITERATIONS = "50000"),
        n                = n.i,
        id               = id,
        skew             = skew,
        ncat             = ncat,
        model.id         = model.id,
        seed             = seed
      ),

      # Mplus ML with robust standard errors (MLR), as in Depaoli & Clifton
      # (2015). Only used for continuous data, as ordinal data would require
      # eight dimensions of numerical integration.
      "ML" = get_output(
        func             = est_mplus,
        data             = data_i,
        cluster          = "cluster",
        model            = model$syntax.est,
        true             = true,
        extra            = list(k = k.i, icc = icc.i),
        cleanup          = TRUE,
        method           = "ML",
        estimator        = "mlr",
        n                = n.i,
        id               = id,
        skew             = skew,
        ncat             = ncat,
        model.id         = model.id,
        seed             = seed
      ),

      # Mplus WLSMV, only for ordinal data. As in Depaoli & Clifton (2015,
      # WLSM for binary data) and Holtmann et al. (2016, WLSMV)
      "WLSMV" = get_output(
        func             = est_mplus,
        data             = data_i,
        cluster          = "cluster",
        model            = model$syntax.est,
        true             = true,
        extra            = list(k = k.i, icc = icc.i),
        cleanup          = TRUE,
        method           = "WLSMV",
        categorical      = ordered,
        estimator        = "wlsmv",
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
  "v1-test"    = 1848823,
  "v1-tuf"     = 7023740,
  "v1-promax"  = 5733263,
  "v1-rebekka" = 1680519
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
    idx.iccj  <- IDX$icc[[j]]
    idx.skewj <- IDX$skew[[j]]
    idx.ncatj <- IDX$ncat[[j]]

    # `id` is derived from (i, j) so each batch is independent and the ids match
    # the sequential run exactly.
    id    <- (i - 1L) * K + j
    skew  <- as.character(idx.skewj)
    ncat  <- as.character(idx.ncatj)
    n.i   <- n[[idx.nj]]
    k.i   <- k[[idx.kj]]
    icc.i <- icc[[idx.iccj]]
    model <- models[[idx.modj]]
    seed  <- seeds[[id]]
    true  <- get_true_values(model$syntax, icc = stats::setNames(rep(icc.i, length(model$ovs)), model$ovs))

    print_sep()
    cat(sprintf("i=%i, j=%i, id=%i, total=%i, seed = %i\n", i, j, id, total, seeds[id]))
    print_sep()

    set.seed(seeds[id])

    if (ncat == "Inf") {
      data_i <- sim_cont_data(
        syntax  = model$syntax,
        icc     = icc.i,
        cluster = "cluster",
        n       = n.i,
        k       = k.i
      )

      ordered <- NULL

    } else {
      thr <- list_thresholds[[skew]][[ncat]]

      # The thresholds are applied to the (unstandardized) latent response
      # variables, which have a population mean of 0 and variance of 1
      data_i <- sim_ord_data(
        syntax      = model$syntax,
        icc         = icc.i,
        cluster     = "cluster",
        n           = n.i,
        k           = k.i,
        thr         = thr,
        standardize = FALSE
      )

      ordered <- setdiff(colnames(data_i), "cluster")
    }

    print_sep()
    cat(sprintf("Iteration %d/%d:\n", id, total))
    print_sep()

    results.ij <- run_estimators(
      methods  = if (ncat == "Inf") c("MC-PLS", "Bayes", "ML") else c("MC-PLS", "Bayes", "WLSMV"),
      data_i   = data_i,
      ordered  = ordered,
      model    = model,
      true     = true,
      id       = id,
      n.i      = n.i,
      k.i      = k.i,
      icc.i    = icc.i,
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
      "batch %d, iteration %d/%d (id = %d): model = %s, n = %d, k = %d, icc = %.2f, ncat = %s, skew = %s | %s",
      i, j, K, id, names(models)[[idx.modj]], n.i, k.i, icc.i, ncat, skew,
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

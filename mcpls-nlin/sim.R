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
setwd("mcpls-nlin")

# Absolute path, so parallel workers (which do not inherit the master's working
# directory) read/write results in the right place regardless of their wd.
PROJECT_ROOT <- .root_info$project.root
RESULTS_DIR <- normalizePath("results", mustWork = FALSE)

# Run settings. Edit these before sourcing/running this script in R.
reestimate <- FALSE
reestimate.methods <- c("MC-OrdPLSc", "PLS")
reestimate.files <- character()
# reestimate.files <- list.files("results", pattern = "^results-v0-test.*[.]csv$", full.names = TRUE)

checkIfExists <- TRUE
R             <- 400L
run.id        <- NULL

parallel  <- TRUE
n.workers <- 12

# Methods estimated in a new run. "MC-OrdPLSc" uses the delta method with a
# resample  of the auxiliary PLS fit, and "MC-OrdPLSc-JK" the delta method with
# a (delete-1) jackknife of the auxiliary PLS fit.
run.methods <- c("MC-OrdPLSc", "MC-OrdPLSc-JK", "PLSc", "PLS", "Mplus")
probe.methods <- setdiff(run.methods, "Mplus") # methods for the probe model

# Link function for the latent responses in LMS-CAT (Mplus). The data are
# generated with normal errors, so "probit" is the correctly specified link.
mplus.link <- "probit"

# ──────────────────────────────────────────────────────────────────────────────
# Model+Parameters
# ──────────────────────────────────────────────────────────────────────────────

# Formula for composite reliability:
cr <- function(...) (sum(c(...))^2)/(sum(c(...))^2 + sum(1-c(...)^2))
cr(0.4, 0.8, 0.8)
#> [1] 0.7194245
cr(0.6, 0.6, 0.8)
#> [1] 0.7092199
cr(0.4, 0.7, 0.9)
#> [1] 0.7220217

models <- c(
  # loadings targeting cr slightly above 0.7
  'X =~ 0.4 * x1 + 0.8 * x2 + 0.8 * x3
   Z =~ 0.6 * z1 + 0.6 * z2 + 0.8 * z3
   Y =~ 0.4 * y1 + 0.7 * y2 + 0.9 * y3
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 *  Z',
  # reliability 0.9^2, 3 indicators
  'X =~ 0.9 * x1 + 0.9 * x2 + 0.9 * x3
   Z =~ 0.9 * z1 + 0.9 * z2 + 0.9 * z3
   Y =~ 0.9 * y1 + 0.9 * y2 + 0.9 * y3
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 * Z',
  # reliability 0.8^2, 3 indicators
  'X =~ 0.8 * x1 + 0.8 * x2 + 0.8 * x3
   Z =~ 0.8 * z1 + 0.8 * z2 + 0.8 * z3
   Y =~ 0.8 * y1 + 0.8 * y2 + 0.8 * y3
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 * Z',
  # reliability 0.5^2, 3 indicators
  'X =~ 0.5 * x1 + 0.5 * x2 + 0.5 * x3
   Z =~ 0.5 * z1 + 0.5 * z2 + 0.5 * z3
   Y =~ 0.5 * y1 + 0.5 * y2 + 0.5 * y3
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 * Z',
  # reliability 0.9^2, 2 indicators
  'X =~ 0.9 * x1 + 0.9 * x2 
   Z =~ 0.9 * z1 + 0.9 * z2 
   Y =~ 0.9 * y1 + 0.9 * y2 
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 * Z',
  # reliability 0.8^2, 2 indicators
  'X =~ 0.8 * x1 + 0.8 * x2
   Z =~ 0.8 * z1 + 0.8 * z2
   Y =~ 0.8 * y1 + 0.8 * y2
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 * Z',
  # reliability 0.5^2, 3 indicators
  'X =~ 0.6 * x1 + 0.5 * x2
   Z =~ 0.6 * z1 + 0.5 * z2
   Y =~ 0.6 * y1 + 0.5 * y2
   Y  ~ 0.4 *  X + 0.5 *  Z + 0.3 * X:Z
   X ~~ 0.2 * Z',
  # Probe model (v2): three correlated predictors, with both an interaction
  # and a quadratic effect. Loadings target cr slightly above 0.7.
  'X =~ 0.4 * x1 + 0.8 * x2 + 0.8 * x3
   Z =~ 0.6 * z1 + 0.6 * z2 + 0.8 * z3
   W =~ 0.5 * w1 + 0.7 * w2 + 0.8 * w3
   Y =~ 0.4 * y1 + 0.7 * y2 + 0.9 * y3
   Y  ~ 0.3 * X + 0.3 * Z + 0.2 * W + 0.2 * X:Z + 0.15 * X:X
   X ~~ 0.3 * Z
   X ~~ 0.3 * W
   Z ~~ 0.3 * W'
)


# Based on Rhemtulla et al., 2012 and Schubert et al., 2018
list_thresholds <- list(
  Symmetric = list(
    `2` = c( 0.00),
    `3` = c(-0.83,  0.83),
    `4` = c(-1.25,  0.00,  1.25),
    `5` = c(-1.50, -0.50,  0.50, 1.50),
    `6` = c(-1.60, -0.83,  0.00, 0.83, 1.60),
    `7` = c(-1.79, -1.07, -0.36, 0.36, 1.07, 1.79)
  ),
  Moderate = list(
    `2` = c( 0.36),
    `3` = c(-0.50,  0.76),
    `4` = c(-0.31,  0.79,  1.66),
    `5` = c(-0.70,  0.39,  1.16,  2.05),
    `6` = c(-1.05,  0.08,  0.81,  1.44,  2.33),
    `7` = c(-1.43, -0.43,  0.38,  0.94,  1.44,  2.54)
  ),
  Extreme = list(
    `2` = c( 1.04),
    `3` = c( 0.58,  1.13),
    `4` = c( 0.28,  0.71,  1.23),
    `5` = c( 0.05,  0.44,  0.84,  1.34),
    `6` = c(-0.13,  0.25,  0.61,  0.99,  1.48),
    `7` = c(-0.25,  0.13,  0.47,  0.81,  1.18,  1.64)
  ),
  Alt.Mod = list(
    `2` = c(-0.36),
    `3` = c(-0.76,  0.50),
    `4` = c(-1.66, -0.79,  0.31),
    `5` = c(-2.05, -1.16, -0.39,  0.70),
    `6` = c(-2.33, -1.44, -0.81, -0.08,  1.05),
    `7` = c(-2.54, -1.44, -0.94, -0.38,  0.43,  1.43)
  ),
  Alt.Ext = list(
    `2` = c(-1.04),
    `3` = c(-1.13, -0.58),
    `4` = c(-1.23, -0.71, -0.28),
    `5` = c(-1.34, -0.84, -0.44, -0.05),
    `6` = c(-1.48, -0.99, -0.61, -0.25,  0.13),
    `7` = c(-1.64, -1.18, -0.81, -0.47, -0.13,  0.25)
  )
)


n <- c(300, 1000)

# Set up selection indices which are crossed
# idx.model <- c(5, 6) # two indicators, rel = 0.8^2 and 0.6^2
idx.model <- 1
idx.n     <- seq_along(n)
idx.ncat  <- c("2", "3", "5", "7")
idx.skew  <- c("Symmetric", "Moderate", "Extreme", "Alt.Mod", "Alt.Ext")

IDX <- expand.grid(
  model = idx.model,
  n     = idx.n,
  ncat  = idx.ncat,
  skew  = idx.skew
)

# The probe model is estimated on a reduced grid, without LMS-CAT (Mplus)
idx.probe.model <- 8
IDX.probe <- expand.grid(
  model = idx.probe.model,
  n     = idx.n,
  ncat  = c("2", "5"),
  skew  = c("Symmetric", "Extreme")
)

IDX <- rbind(
  cbind(IDX, probe = FALSE),
  cbind(IDX.probe, probe = TRUE)
)

# ──────────────────────────────────────────────────────────────────────────────
# Estimators
# ──────────────────────────────────────────────────────────────────────────────

METHODS <- c("MC-OrdPLSc", "MC-OrdPLSc-JK", "PLSc", "PLS", "Mplus")

est_pls <- function(model, data, ...) {
  fit <- plssem::pls(model, data, ...)
  par <- plssem::parameter_estimates(fit)

  coef <- cbind(par$est, par$se)
  rownames(coef) <- paste0(par$lhs, par$op, par$rhs)
  colnames(coef) <- c("est", "se")

  par.admissible <- checkIfParTableIsAdmissible(par)
  fit.admissible <- is_admissible(fit) # fit.admissible should be sufficient
                                       # but we check both (just in case) # fit.admissible should be sufficient

  if (!par.admissible && fit.admissible) {
    warning("pars are inadmissible! But fit says it's admissible!")
  } else if (!par.admissible && !fit.admissible) {
    warning("both pars and fit are inadmissible!")
  } else if (par.admissible && !fit.admissible) {
    warning("pars are admissible! But fit says it's inadmissible!")
  }

  attr(coef, "admissible") <- fit.admissible && par.admissible

  # Identification diagnostic for MC-PLS: the reciprocal condition number of
  # the Jacobian of the binding function. Parameters at their bounds are
  # excluded, as their finite-difference derivatives are computed with a step
  # shrunk to the distance to the bound, and are dominated by Monte-Carlo noise
  combined <- tryCatch(plssem:::combinedModel(fit), error = \(e) NULL)
  J0 <- if (!is.null(combined)) combined@params$Jacobian0

  if (!is.null(J0)) {
    at.bound <- intersect(combined@status$at.bound, colnames(J0))
    interior <- setdiff(colnames(J0), at.bound)

    attr(coef, "n.at.bound") <- length(at.bound)
    attr(coef, "jac.rcond")  <- tryCatch(
      rcond(J0[interior, interior, drop = FALSE]),
      error = \(e) NA_real_
    )
  }

  coef
}


est_mplus <- function(model, data, ...) {
  fit <- modsem::modsem_mplus(model, data, ...)

  mod <- modsemify(model)
  par <- modsem::standardized_estimates(fit)

  # Mplus is case insenstitive, so we have to account for that
  vars0 <- union(mod$lhs, mod$rhs)
  vars1 <- union(par$lhs, par$rhs)
  
  # Create mapping from upper to lower
  is.upper <- tolower(vars1) %in% vars0
  mapping <- stats::setNames(vars1, nm = vars1)
  mapping[is.upper] <- tolower(mapping[is.upper])

  # Map upper to lower
  par$lhs <- mapping[par$lhs]
  par$rhs <- mapping[par$rhs]

  coef <- cbind(par$est, par$std.error)
  rownames(coef) <- paste0(par$lhs, par$op, par$rhs)
  colnames(coef) <- c("est", "se")

  attr(coef, "admissible") <- checkIfParTableIsAdmissible(par)

  coef
}


run_estimators <- function(methods,
                           data_i,
                           ordered,
                           model,
                           id,
                           n.i,
                           skew,
                           ncat,
                           model.id,
                           seed) {
  methods <- match.arg(
    methods,
    choices = METHODS,
    several.ok = TRUE
  )

  run_one <- function(method) {
    switch(
      method,
      "MC-OrdPLSc" = get_output(
        func          = est_pls,
        data          = data_i,
        ordered       = ordered,
        resample      = TRUE,
        boot.R        = 500,
        model         = model,
        method        = "MC-OrdPLSc",
        id            = id,
        n             = n.i,
        skew          = skew,
        ncat          = ncat,
        model.id      = model.id,
        seed          = seed,
        resample.parallel = "multicore",
        resample.ncores = 2
      ),

      "MC-OrdPLSc-JK" = get_output(
        func            = est_pls,
        data            = data_i,
        ordered         = ordered,
        resample        = TRUE,
        resample.method = "jackknife",
        model           = model,
        method          = "MC-OrdPLSc-JK",
        id              = id,
        n               = n.i,
        skew            = skew,
        ncat            = ncat,
        model.id        = model.id,
        seed            = seed,
        resample.parallel   = "multicore",
        resample.ncores =   2
      ),

      "PLSc" = get_output(
        func          = est_pls,
        data          = data_i,
        resample      = TRUE,
        boot.R        = 500,
        model         = model,
        method        = "PLSc",
        consistent    = TRUE,
        n             = n.i,
        id            = id,
        skew          = skew,
        ncat          = ncat,
        model.id      = model.id,
        seed          = seed,
        resample.parallel = "multicore",
        resample.ncores   = 2
      ),

      "PLS" = get_output(
        func          = est_pls,
        data          = data_i,
        model         = model,
        resample      = TRUE,
        boot.R        = 500,
        method        = "PLS",
        consistent    = FALSE,
        n             = n.i,
        id            = id,
        skew          = skew,
        ncat          = ncat,
        model.id      = model.id,
        seed          = seed,
        resample.parallel = "multicore",
        resample.ncores   = 2
      ),

      "Mplus" = get_output(
        func        = est_mplus,
        data        = data_i,
        model       = model,
        cleanup     = TRUE,
        method      = "Mplus",
        processors  = 2,
        categorical = ordered,
        analysis.options = list(LINK = toupper(mplus.link)),
        n           = n.i,
        id          = id,
        skew        = skew,
        ncat        = ncat,
        model.id    = model.id,
        seed        = seed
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


resolve_results_file <- function(path) {
  candidates <- c(
    path,
    file.path(PROJECT_ROOT, path),
    file.path(RESULTS_DIR, basename(path))
  )
  candidates <- unique(candidates)
  hit <- file.exists(candidates)

  if (!any(hit)) {
    stop(sprintf("Could not find results file: %s", path), call. = FALSE)
  }

  normalizePath(candidates[which(hit)[[1L]]], mustWork = TRUE)
}


replace_reestimated_rows <- function(old, new, methods) {
  old$key <- paste(old$id, old$method, old$par, sep = "\r")
  new$key <- paste(new$id, new$method, new$par, sep = "\r")

  old_pos <- match(new$key, old$key)
  replace <- !is.na(old_pos)

  old[old_pos[replace], names(new)] <- new[replace, names(new)]
  out <- rbind(old[names(old) != "key"], new[!replace, names(old)[names(old) != "key"]])

  rownames(out) <- NULL
  out
}


reestimate_file <- function(path, methods) {
  path <- resolve_results_file(path)
  message(sprintf("Re-estimating %s in %s", paste(methods, collapse = ", "), path))

  old <- drop_csv_row_names(read.csv(path))
  required <- c("id", "seed", "n", "skew", "ncat", "model.id", "method", "par")
  missing <- setdiff(required, names(old))

  if (length(missing)) {
    stop(
      sprintf("Results file is missing required columns: %s", paste(missing, collapse = ", ")),
      call. = FALSE
    )
  }

  settings <- unique(old[old$method %in% methods, c("id", "seed", "n", "skew", "ncat", "model.id")])
  if (!NROW(settings)) {
    warning(sprintf("No rows matching selected method(s) in %s", path))
    return(invisible(old))
  }

  new_list <- vector("list", NROW(settings))

  for (k in seq_len(NROW(settings))) {
    setting <- settings[k, ]

    id       <- as.integer(setting$id)
    seed     <- as.integer(setting$seed)
    n.i      <- as.integer(setting$n)
    skew     <- as.character(setting$skew)
    ncat     <- as.character(setting$ncat)
    model.id <- as.integer(setting$model.id)
    model    <- models[[model.id]]

    print_sep()
    cat(sprintf(
      "Re-estimation %d/%d: id=%i, seed=%i, n=%i, skew=%s, ncat=%s, model.id=%i\n",
      k, NROW(settings), id, seed, n.i, skew, ncat, model.id
    ))
    print_sep()

    set.seed(seed)
    thr <- list_thresholds[[skew]][[ncat]]
    data_i <- sim_ord_data(syntax = model, thr = thr, n = n.i)
    ordered <- colnames(data_i)

    results <- run_estimators(
      methods  = methods,
      data_i   = data_i,
      ordered  = ordered,
      model    = model,
      id       = id,
      n.i      = n.i,
      skew     = skew,
      ncat     = ncat,
      model.id = model.id,
      seed     = seed
    )

    new_list[[k]] <- do.call(rbind, unname(results))
    print(plssem:::plssemParTable(new_list[[k]]))
  }

  updated <- replace_reestimated_rows(old, do.call(rbind, new_list), methods)
  write.csv(updated, path)
  message(sprintf("Updated %s", path))

  invisible(updated)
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
# v0-test is for testing. The other run.ids (see below) specify
# different computers running parallel simulations. They of course
# need different seeds, to generate unique results.

LOCAL_SEEDS <- c(
  "v1-test"   = 5340956,
  "v1-vivo"   = 9144416,
  "v1-tuf"    = 1210967,
  "v1-promax" = 2983429,
  # v2: rerun with the jackknife variant of MC-OrdPLSc and LMS-CAT with a
  # probit link
  "v2-test"   = 2983143,
  "v2-rebekka" = 5463456
)

if (reestimate) {
  if (!length(reestimate.files)) {
    stop(
      "Set reestimate.files to one or more existing results CSVs.",
      call. = FALSE
    )
  }

  reestimate.methods <- match.arg(
    reestimate.methods,
    choices = METHODS,
    several.ok = TRUE
  )

  results <- lapply(reestimate.files, reestimate_file, methods = reestimate.methods)

} else {

if (is.null(run.id)) {
  cat("What run.id do you want to use? Available:\n")
  lhs <- format(seq_along(LOCAL_SEEDS), justify = "left")
  rhs <- format(names(LOCAL_SEEDS), justify = "right")
  cat(sprintf("[%s] %s\n", lhs, rhs), sep = "")
  run.id.idx <- as.integer(readLines(n=1))
  run.id <- names(LOCAL_SEEDS)[[run.id.idx]]
}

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

    results.i <- read.csv(file.path(RESULTS_DIR, files[which(match)[[1L]]]))
    results.i <- results.i[-1] # drop rownames
    return(results.i)
  }

  for (j in seq_len(NROW(IDX))) {

    idx.modj  <- IDX$model[[j]]
    idx.nj    <- IDX$n[[j]]
    idx.skewj <- IDX$skew[[j]]
    idx.ncatj <- IDX$ncat[[j]]

    # `id` is derived from (i, j) so each batch is independent and the ids match
    # the sequential run exactly.
    id    <- (i - 1L) * K + j
    skew  <- as.character(idx.skewj)
    ncat  <- as.character(idx.ncatj)
    n.i   <- n[[idx.nj]]
    model <- models[[idx.modj]]
    seed  <- seeds[[id]]

    print_sep()
    cat(sprintf("i=%i, j=%i, id=%i, total=%i, seed = %i\n", i, j, id, total, seeds[id]))
    print_sep()

    set.seed(seeds[id])
    thr <- list_thresholds[[skew]][[ncat]]
    data_i <- sim_ord_data(syntax = model, thr = thr, n = n.i)
    ordered <- colnames(data_i)

    print_sep()
    cat(sprintf("Iteration %d/%d:\n", id, total))
    print_sep()

    results.ij <- run_estimators(
      methods  = if (IDX$probe[[j]]) probe.methods else run.methods,
      data_i   = data_i,
      ordered  = ordered,
      model    = model,
      id       = id,
      n.i      = n.i,
      skew     = skew,
      ncat     = ncat,
      model.id = idx.modj,
      seed     = seeds[id]
    )

    print(plssem:::plssemParTable(do.call(rbind, unname(results.ij))))
    results.i <- rbind(results.i, do.call(rbind, unname(results.ij)))
  }

  stamp <- substr(Sys.time(), 1, 16) |>
    stringr::str_replace_all(" ", "-") |>
    stringr::str_replace_all(":", "-")

  filename.sub <- file.path(RESULTS_DIR, sprintf("%s-%s.csv", filePrefix, stamp))
  write.csv(results.i, filename.sub)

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

}

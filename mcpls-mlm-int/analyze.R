devtools::load_all()
set_project_root()

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)

testfiles <- FALSE
rdir <- "mcpls-mlm-int/results/"
# Version of the simulation (see `LOCAL_SEEDS` in `sim.R`): v1 = Mplus with the
# factor variances fixed to one, v2 = Mplus with marker identification, v3 =
# v2 with N(1, 1) priors on the loadings for Bayes. Falls back to v2 (with a
# warning) until there are v3 results.
version <- "v3"
files <- dir(rdir)
files <- files[endsWith(files, ".csv")]
if (!testfiles) files <- files[!grepl("test", files) & !grepl("extra", files)]
if (!any(startsWith(files, paste0("results-", version, "-")))) {
  warning("No ", version, " results yet, using v2!")
  version <- "v2"
}
files <- files[startsWith(files, paste0("results-", version, "-"))]
time.run.id <- paste0(version, "-rebekka") # computation times are only compared within one machine

paths <- paste0(rdir, files)
ids   <- stats::setNames(paste(
  stringr::str_extract(files, "^results-(v[0-9]+-[A-Za-z]+)-([0-9]+)-", group = 1),
  stringr::str_extract(files, "^results-(v[0-9]+-[A-Za-z]+)-([0-9]+)-", group = 2),
  sep = "-"
), nm = files)

read <- function(path) {
  name <- last(stringr::str_split_1(path, "/"))
  df <- read.csv(path)
  # Mplus prints `*********` for numbers which are too large for its output
  # format (e.g., in degenerate solutions), these are set to `NA`
  for (v in c("est", "se", "ci.lower", "ci.upper"))
    df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
  df$at.bound <- as.logical(df$at.bound)
  id <- ids[[name]]
  df$id <- paste0(id, "-", df$id)
  df
}


# The two MC-PLS variants differ only in the estimate of the covariance matrix
# of the auxiliary statistics (cluster bootstrap or delete-1 cluster
# jackknife), so their point estimates are identical (see `sim.R`).
methods_ordered <- c("MC-PLS-Boot", "MC-PLS-Jack", "Bayes", "Bayes-IN")
models_ordered  <- c("within", "cross", "between")
skew_levels     <- c("Symmetric", "Moderate", "Extreme", "Alt.Mod", "Alt.Ext")
skew_labels     <- c("Symmetric", "Moderate", "Extreme", "Alt. Moderate", "Alt. Extreme")

# Minimum number of admissible replications in a cell for reporting the SE/SD
# ratio and the coverage: half of the replications per cell (100 out of
# R = 200 when the simulation is complete)
MIN_REPS <- NULL # set after reading the results

# Only the standardized estimates have true values. The ICCs (`icc.*`) are only
# estimated by MC-PLS (they are always NA for the Mplus estimators)
df <- do.call(rbind, lapply(paths, read)) |>
  filter(type == "standardized", !(!startsWith(method, "MC-PLS") & startsWith(par, "icc."))) |>
  mutate(
    bias   = est - true,
    method = factor(method, levels = methods_ordered),
    model  = factor(models_ordered[model.id], levels = models_ordered),
    skew   = factor(skew, levels = skew_levels, labels = skew_labels)
  )

R_CELL   <- max(count(distinct(df, id, method, model, skew, n, k), method, model, skew, n, k)$n)
MIN_REPS <- R_CELL / 2

# As in Slupphaug et al. (2026), we distinguish between poor point estimates
# and poor standard errors (separately for each estimator):
#
# - `admissible` (point estimates): the estimator didn't fail or flag the
#   solution as inadmissible (MC-PLS: e.g., a non positive definite construct
#   correlation matrix; Mplus: no estimates, i.e., the PSR convergence
#   criterion wasn't met within the maximum number of iterations), and no
#   standardized loading or path is missing or exceeds one in absolute value.
#   The MC-PLS root-finding algorithm is bounded, and estimates at the bound
#   (e.g., a loading of 0.999) are the best attainable solution within the
#   bounds of the problem, and thus admissible.
# - `admissible.se` (standard errors): the solution is admissible, and no
#   standardized loading or path has a missing standard error or a standard
#   error above one.
#
# For Bayes, an inadmissible solution is (almost) always a non-converged
# solution, which is reported as such (as in Cox & Kelcey, 2025).
df <- df |>
  group_by(id, method) |>
  mutate(
    is.lvpar      = !startsWith(par, "icc."),
    admissible    = all(admissible) & !any(is.lvpar & (is.na(est) | abs(est) > 1)),
    admissible.se = admissible & !any(is.lvpar & (is.na(se) | se > 1)),
    any.at.bound  = any(at.bound %in% TRUE)
  ) |>
  ungroup()

# Parameter labels (plotmath), following Cox & Kelcey (2025): beta for the
# within level paths, gamma for the between level paths, the interaction is
# beta[3] (within and cross-level) or gamma[3] (between level). The loadings
# of X (x1-x3) are lambda[1-3], and of Z (z1-z3) lambda[4-6].
par2tex <- c(
  `Yw~Xw`       = "beta[1]",
  `Yw~Zw`       = "beta[2]",
  `Yw~Xw:Zw`    = "beta[3]",
  `Yw~Xw:Zb`    = "beta[3]",
  `Yb~Xb.l2`    = "gamma[1]",
  `Yb~Zb.l2`    = "gamma[2]",
  `Yb~Xb:Zb.l2` = "gamma[3]",
  `Xw~~Zw`      = "psi^W",
  `Xb~~Zb.l2`   = "psi^B",
  stats::setNames(sprintf("lambda[%d]^W", 1:6), paste0(c("Xw=~x", "Xw=~x", "Xw=~x", "Zw=~z", "Zw=~z", "Zw=~z"), c(1:3, 1:3))),
  stats::setNames(sprintf("lambda[%d]^B", 1:6), paste0(c("Xb=~x", "Xb=~x", "Xb=~x", "Zb=~z", "Zb=~z", "Zb=~z"), c(1:3, 1:3), ".l2")),
  stats::setNames(c(sprintf("ICC[%d]", 1:6), "ICC[y]"), paste0("icc.", c("x1", "x2", "x3", "z1", "z2", "z3", "y")))
)

# The interaction of each model
par_interaction <- c(within = "Yw~Xw:Zw", cross = "Yw~Xw:Zb", between = "Yb~Xb:Zb.l2")

# Parameter groups, for the summary tables
par_group <- function(par) {
  case_when(
    startsWith(par, "icc.") ~ "ICC",
    grepl("=~", par)        ~ "Loading",
    grepl(":", par)         ~ "Interaction",
    grepl("~~", par)        ~ "Covariance",
    TRUE                    ~ "Main effect"
  )
}

par_level <- function(par) {
  case_when(
    startsWith(par, "icc.") ~ "",
    endsWith(par, ".l2")    ~ "Between",
    TRUE                    ~ "Within"
  )
}

# ──────────────────────────────────────────────────────────────────────────────
# Inadmissible (Bayes: non-converged) solutions
# ──────────────────────────────────────────────────────────────────────────────
# Replications are dropped separately for each estimator (not jointly), so the
# replications of one estimator are not selected by the failures of the other.
tbl_inadmissible <- df |>
  distinct(id, method, model, skew, n, k, admissible, admissible.se, any.at.bound) |>
  group_by(method, model, skew, n, k) |>
  summarize(
    nruns         = n(),
    ninadmissible = sum(!admissible),
    p             = 100 * mean(!admissible),
    p.se          = 100 * mean(!admissible.se), # including inadmissible solutions
    p.at.bound    = 100 * mean(any.at.bound),   # MC-PLS only
    .groups       = "drop"
  )

# Failure (non-convergence) rates by model, k and n, averaged over the
# thresholds (cf. Cox & Kelcey, 2025, Table 2)
tbl_failure_paper <- tbl_inadmissible |>
  group_by(model, k, n, method) |>
  summarize(p = sum(ninadmissible) / sum(nruns), .groups = "drop") |>
  mutate(p = sprintf("%.1f%%", 100 * p)) |>
  pivot_wider(names_from = method, values_from = p) |>
  arrange(model, n, k)

print(tbl_failure_paper, n = 50)

# ──────────────────────────────────────────────────────────────────────────────
# Summaries and plots
# ──────────────────────────────────────────────────────────────────────────────
# Bias is mean based when inadmissible solutions are dropped, and median based
# when they are kept. As in Slupphaug et al. (2026), the mean SE and the
# coverage are computed from the solutions with admissible standard errors
# (`admissible.se`), and the SD from all admissible solutions. The SE/SD ratio
# and the coverage are only reported for cells with at least `MIN_REPS`
# replications with admissible standard errors.
summarize_paper <- function(param, mod = models_ordered, drop.inadmissible = TRUE) {
  E <- if (drop.inadmissible) mean else median

  df |>
    filter(par %in% param, model %in% mod, !is.na(est), !(drop.inadmissible & !admissible)) |>
    group_by(method, model, skew, n, k, par, true) |>
    summarize(
      reps     = n(),
      reps.se  = sum(admissible.se),
      bias     = E(bias, na.rm = TRUE),
      sd       = sd(est, na.rm = TRUE),
      mcse     = sd / sqrt(reps), # Monte Carlo SE of the (mean) bias
      se       = mean(se[admissible.se], na.rm = TRUE),
      ratio    = se / sd,
      # coverage of the 95% confidence (MC-PLS) or credible (Bayes) intervals
      coverage = mean((ci.lower <= true & true <= ci.upper)[admissible.se], na.rm = TRUE),
      .groups  = "drop"
    ) |>
    mutate(
      rel.bias = bias / true,
      enough   = reps >= MIN_REPS,
      ratio    = ifelse(reps.se >= MIN_REPS, ratio, NA_real_),
      coverage = ifelse(reps.se >= MIN_REPS, coverage, NA_real_)
    )
}

paper_theme <- function() {
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title    = element_blank()
  )
}

# The same colour and shape for each estimator in all figures (Okabe-Ito). In
# the bias figures, MC-PLS-Jack is dropped (same point estimates as
# MC-PLS-Boot), and MC-PLS-Boot is labelled MC-PLS.
method_colours <- c(`MC-PLS-Boot` = "#D55E00", `MC-PLS-Jack` = "#E69F00", Bayes = "#0072B2", `Bayes-IN` = "#56B4E9")
method_shapes  <- c(`MC-PLS-Boot` = 16, `MC-PLS-Jack` = 1, Bayes = 17, `Bayes-IN` = 2)
method_labels  <- c(`MC-PLS-Boot` = "MC-PLS (bootstrap)", `MC-PLS-Jack` = "MC-PLS (jackknife)", Bayes = "Bayes", `Bayes-IN` = "Bayes-IN")
label_mcpls    <- replace(method_labels, "MC-PLS-Boot", "MC-PLS") # point estimates only
scale_method   <- function(labels = method_labels) list(
  scale_colour_manual(values = method_colours, labels = labels, drop = TRUE),
  scale_shape_manual(values = method_shapes, labels = labels, drop = TRUE)
)

# Facet labels: rows = threshold, columns = cluster size
label_cells <- function(x) {
  mutate(x,
    rowlab = skew,
    collab = factor(sprintf("n = %d", n), levels = sprintf("n = %d", sort(unique(df$n))))
  )
}

# One figure per parameter and model: rows = threshold, columns = n, x = k.
# Bias is shown with +/- 1 MCSD. Cells with fewer than `MIN_REPS` admissible
# replications are shown with transparent points.
plot_bias_paper <- function(param, mod, drop.inadmissible = TRUE) {
  dodge <- position_dodge(width = 0.5)

  summarize_paper(param, mod, drop.inadmissible = drop.inadmissible) |>
    filter(method != "MC-PLS-Jack") |>
    droplevels() |>
    label_cells() |>
    ggplot(aes(x = factor(k), y = bias, colour = method, group = method,
               ymin = bias - sd, ymax = bias + sd)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_errorbar(position = dodge, width = 0.4, linewidth = 0.4) +
    geom_point(aes(shape = method, alpha = enough), position = dodge, size = 2) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
    scale_method(labels = label_mcpls) +
    facet_grid(rows = vars(rowlab), cols = vars(collab)) +
    ylab(if (drop.inadmissible) "Bias" else "Median Bias") +
    xlab("Number of clusters (k)") +
    paper_theme()
}

plot_se_sd_ratio_paper <- function(param, mod) {
  summarize_paper(param, mod) |>
    droplevels() |>
    label_cells() |>
    ggplot(aes(x = factor(k), y = ratio, colour = method, shape = method, group = method)) +
    annotate("rect",
      xmin = -Inf, xmax = Inf, ymin = 0.9, ymax = 1.1,
      fill = "grey", alpha = 0.4
    ) +
    geom_line(linewidth = 0.5, na.rm = TRUE) +
    geom_point(size = 2, na.rm = TRUE) +
    scale_method() +
    facet_grid(rows = vars(rowlab), cols = vars(collab)) +
    coord_cartesian(ylim = c(0.25, 2)) +
    ylab("SE/SD") +
    xlab("Number of clusters (k)") +
    paper_theme()
}

plot_coverage_paper <- function(param, mod) {
  # Monte Carlo error of the coverage of a 95% interval, with R_CELL replications
  mc.se <- sqrt(0.95 * 0.05 / R_CELL)

  summarize_paper(param, mod) |>
    droplevels() |>
    label_cells() |>
    ggplot(aes(x = factor(k), y = coverage, colour = method, shape = method, group = method)) +
    annotate("rect",
      xmin = -Inf, xmax = Inf, ymin = 0.95 - 2 * mc.se, ymax = 0.95 + 2 * mc.se,
      fill = "grey", alpha = 0.4
    ) +
    geom_hline(yintercept = 0.95, linewidth = 0.3) +
    geom_line(linewidth = 0.5, na.rm = TRUE) +
    geom_point(size = 2, na.rm = TRUE) +
    scale_method() +
    facet_grid(rows = vars(rowlab), cols = vars(collab)) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    coord_cartesian(ylim = c(0.7, 1)) +
    ylab("Coverage (95% interval)") +
    xlab("Number of clusters (k)") +
    paper_theme()
}

# Percentage of inadmissible (Bayes: non-converged) solutions, by model (rows)
# and n (columns), averaged over the thresholds. MC-PLS-Jack is dropped (same
# point estimates as MC-PLS-Boot).
plot_inadmissible_paper <- function(measure = c("p", "p.se")) {
  measure <- match.arg(measure)

  tbl_inadmissible |>
    filter(measure == "p.se" | method != "MC-PLS-Jack") |>
    group_by(method, model, n, k) |>
    summarize(value = mean(.data[[measure]]), .groups = "drop") |>
    droplevels() |>
    mutate(collab = factor(sprintf("n = %d", n), levels = sprintf("n = %d", sort(unique(df$n))))) |>
    ggplot(aes(x = factor(k), y = value, colour = method, shape = method, group = method)) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 2) +
    scale_method(labels = if (measure == "p") label_mcpls else method_labels) +
    facet_grid(rows = vars(model), cols = vars(collab),
               labeller = labeller(model = \(x) paste(tools::toTitleCase(x), "model"))) +
    scale_y_continuous(limits = c(0, 100)) +
    ylab(if (measure == "p") "Inadmissible or non-converged solutions (%)" else "Solutions without admissible SEs (%)") +
    xlab("Number of clusters (k)") +
    paper_theme()
}

# Figures for the manuscript, as named lists (by model). The interaction is
# beta[3] (within and cross-level) or gamma[3] (between level).
for_models <- function(f, ...) lapply(stats::setNames(nm = models_ordered), f, ...)

plot_inadmissible_main  <- plot_inadmissible_paper("p")
plot_inadmissible_se    <- plot_inadmissible_paper("p.se")
plot_bias_int           <- for_models(\(m) plot_bias_paper(par_interaction[[m]], m))
plot_bias_int_all       <- for_models(\(m) plot_bias_paper(par_interaction[[m]], m, drop.inadmissible = FALSE))
plot_se_sd_ratio_int    <- for_models(\(m) plot_se_sd_ratio_paper(par_interaction[[m]], m))
plot_coverage_int       <- for_models(\(m) plot_coverage_paper(par_interaction[[m]], m))
plot_bias_gb            <- for_models(\(m) plot_bias_paper("Yb~Xb.l2", m))
plot_se_sd_ratio_gb     <- for_models(\(m) plot_se_sd_ratio_paper("Yb~Xb.l2", m))
plot_coverage_gb        <- for_models(\(m) plot_coverage_paper("Yb~Xb.l2", m))
plot_bias_lx1b          <- for_models(\(m) plot_bias_paper("Xb=~x1.l2", m))
plot_bias_bw            <- for_models(\(m) plot_bias_paper("Yw~Xw", m))[c("within", "cross")]

# Relative bias, SE/SD and coverage by model, level and parameter group,
# averaged over the cells (and the parameters of each group). The SE/SD ratio
# and the coverage only include cells with enough replications with admissible
# SEs. The bias of MC-PLS-Jack is the same as for MC-PLS-Boot.
tbl_summary_paper <- summarize_paper(names(par2tex)) |>
  mutate(group = par_group(par), level = par_level(par)) |>
  group_by(model, level, group, method) |>
  summarize(
    `Rel. bias` = mean(rel.bias),
    `SE/SD`     = mean(ratio, na.rm = TRUE),
    Coverage    = mean(coverage, na.rm = TRUE),
    Cells       = sum(!is.na(ratio)),
    .groups     = "drop"
  ) |>
  mutate(across(c(`SE/SD`, Coverage), \(x) ifelse(is.nan(x), NA_real_, x)))

# Bias of the interaction by threshold and k (MC-PLS-Boot, Bayes and
# Bayes-IN), with the Monte Carlo SE of the bias, averaged over n
tbl_bias_int_paper <- bind_rows(for_models(\(m) summarize_paper(par_interaction[[m]], m))) |>
  filter(method != "MC-PLS-Jack") |>
  group_by(model, method, skew, k) |>
  summarize(bias = mean(bias), mcse = sqrt(sum(mcse^2)) / n(), .groups = "drop")

# Computation time
plot_time_paper <- df |>
  filter(grepl(time.run.id, id)) |>
  distinct(id, method, model, n, k, time) |>
  mutate(n = factor(n), k = factor(k)) |>
  group_by(method, model, n, k) |>
  summarize(mean = mean(time, na.rm = TRUE), .groups = "drop") |>
  ggplot(aes(x = k, y = mean, colour = method, shape = method,
             linetype = n, group = interaction(method, n))) +
  geom_line() +
  geom_point(size = 2) +
  scale_method() +
  scale_y_log10() +
  scale_linetype_discrete(name = "Cluster size (n)") +
  facet_wrap(~model, labeller = labeller(model = \(x) paste(tools::toTitleCase(x), "model"))) +
  ylab("Mean Computation Time (seconds)") +
  xlab("Number of clusters (k)") +
  theme_bw() +
  theme(legend.position = "bottom")

time_summary_paper <- df |>
  distinct(id, method, model, n, k, time) |>
  group_by(method, model) |>
  summarize(mean = mean(time, na.rm = TRUE), median = median(time, na.rm = TRUE),
            min = min(time, na.rm = TRUE), max = max(time, na.rm = TRUE), .groups = "drop")

# Number of admissible replications per cell
reps_paper <- df |>
  filter(admissible) |>
  distinct(id, method, model, skew, n, k) |>
  count(method, model, skew, n, k, name = "reps")

if (FALSE) {
  print(plot_inadmissible_main)
  print(plot_bias_int$cross)
  print(plot_se_sd_ratio_int$between)
  print(plot_coverage_int$within)
  print(plot_time_paper)
  print(tbl_summary_paper, n = 200)
}

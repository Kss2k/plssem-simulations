devtools::load_all()
set_project_root()

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)

testfiles <- FALSE
rdir <- "mcpls-mlm/results/"
time.run.id <- "v1-rebekka" # computation times are only compared within one machine
files <- dir(rdir)
files <- files[endsWith(files, ".csv")]
if (!testfiles) files <- files[!grepl("test", files) & !grepl("extra", files)]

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
  id <- ids[[name]]
  df$id <- paste0(id, "-", df$id)
  df
}


methods_ordered <- c("MC-PLS", "Bayes", "ML", "WLSMV") # Mplus: Bayes, ML (continuous data) and WLSMV (ordinal data)
cond_levels     <- c("Continuous", "2 categories", "4 categories")

# Minimum number of admissible replications (out of R = 200) in a cell for
# reporting the SE/SD ratio and the coverage
MIN_REPS <- 100

# Only the standardized estimates have true values. The ICCs (`icc.*`) are only
# estimated by MC-PLS (they are always NA for the Mplus estimators)
df <- do.call(rbind, lapply(paths, read)) |>
  filter(type == "standardized", !(method != "MC-PLS" & startsWith(par, "icc."))) |>
  mutate(
    bias   = est - true,
    method = factor(method, levels = methods_ordered, labels = methods_ordered),
    cond   = factor(case_when(
      ncat == "Inf" ~ "Continuous",
      TRUE          ~ sprintf("%s categories", ncat)
    ), levels = cond_levels)
  )

# As in Slupphaug et al. (2026), we distinguish between poor point estimates
# and poor standard errors (separately for each estimator):
#
# - `admissible` (point estimates): the estimator didn't fail or flag the
#   solution as inadmissible (MC-PLS: e.g., a non positive definite construct
#   correlation matrix; Mplus: no (finite) estimates, e.g., when ML or WLSMV
#   doesn't converge), and no standardized loading or path is missing or
#   exceeds one in absolute value (e.g., Heywood cases for ML and WLSMV). The
#   MC-PLS root-finding algorithm is bounded, and estimates at the bound (e.g.,
#   a loading of 0.999) are the best attainable solution within the bounds of
#   the problem, and thus admissible.
# - `admissible.se` (standard errors): the solution is admissible, and no
#   standardized loading or path has a missing standard error or a standard
#   error above one (e.g., MC-PLS solutions at the bound, or Mplus solutions
#   where the between level factor variance collapses to zero).
#
# A between level ICC (or variance) close to zero is not an inadmissible
# solution in itself.
df <- df |>
  group_by(id, method) |>
  mutate(
    is.lvpar      = !startsWith(par, "icc."),
    admissible    = all(admissible) & !any(is.lvpar & (is.na(est) | abs(est) > 1)),
    admissible.se = admissible & !any(is.lvpar & (is.na(se) | se > 1))
  ) |>
  ungroup()

par2tex <- list(
  `Yw~Xw`     = "gamma^W",
  `Yb~Xb.l2`  = "gamma^B",
  `Xw=~x1`    = "lambda[1]^W",
  `Xw=~x2`    = "lambda[2]^W",
  `Yw=~y1`    = "lambda[4]^W",
  `Yw=~y2`    = "lambda[5]^W",
  `Xb=~x1.l2` = "lambda[1]^B",
  `Xb=~x2.l2` = "lambda[2]^B",
  `Yb=~y1.l2` = "lambda[4]^B",
  `Yb=~y2.l2` = "lambda[5]^B",
  `icc.x1`    = "ICC[1]",
  `icc.x2`    = "ICC[2]",
  `icc.x3`    = "ICC[3]",
  `icc.y1`    = "ICC[4]",
  `icc.y2`    = "ICC[5]",
  `icc.y3`    = "ICC[6]"
)

# ──────────────────────────────────────────────────────────────────────────────
# Inadmissible solutions
# ──────────────────────────────────────────────────────────────────────────────
# Replications are dropped separately for each estimator (not jointly), so the
# replications of one estimator are not selected by the failures of the other.
tbl_inadmissible <- df |>
  distinct(id, method, cond, n, k, icc, admissible, admissible.se) |>
  group_by(method, cond, n, k, icc) |>
  summarize(
    nruns         = n(),
    ninadmissible = sum(!admissible),
    p             = 100 * mean(!admissible),
    p.se          = 100 * mean(!admissible.se), # including inadmissible solutions
    .groups       = "drop"
  )

print(tbl_inadmissible, n = 500)

# ──────────────────────────────────────────────────────────────────────────────
# Summaries and plots
# ──────────────────────────────────────────────────────────────────────────────
# Bias is mean based when inadmissible solutions are dropped, and median based
# when they are kept. As in Slupphaug et al. (2026), the mean SE and the
# coverage are computed from the solutions with admissible standard errors
# (`admissible.se`), and the SD from all admissible solutions. The SE/SD ratio
# and the coverage are only reported for cells with at least `MIN_REPS`
# replications with admissible standard errors.
summarize_paper <- function(param, drop.inadmissible = TRUE) {
  E <- if (drop.inadmissible) mean else median

  df |>
    filter(par %in% param, !is.na(est), !(drop.inadmissible & !admissible)) |>
    group_by(method, cond, n, k, icc, par) |>
    summarize(
      reps     = n(),
      reps.se  = sum(admissible.se),
      bias     = E(bias, na.rm = TRUE),
      sd       = sd(est, na.rm = TRUE),
      se       = mean(se[admissible.se], na.rm = TRUE),
      ratio    = se / sd,
      # coverage of the 95% confidence (MC-PLS, ML, WLSMV) or credible (Bayes) intervals
      coverage = mean((ci.lower <= true & true <= ci.upper)[admissible.se], na.rm = TRUE),
      .groups  = "drop"
    ) |>
    mutate(
      enough   = reps >= MIN_REPS,
      ratio    = ifelse(reps.se >= MIN_REPS, ratio, NA_real_),
      coverage = ifelse(reps.se >= MIN_REPS, coverage, NA_real_),
      par      = factor(par, levels = param, labels = unlist(par2tex[param])),
      nk       = factor(sprintf("n = %d, k = %d", n, k),
                        levels = unlist(lapply(sort(unique(df$n)), \(n)
                          sprintf("n = %d, k = %d", n, sort(unique(df$k))))))
    )
}

paper_theme <- function() {
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title    = element_blank()
  )
}

# The same colour and shape for each estimator in all figures (Okabe-Ito)
method_colours <- c(`MC-PLS` = "#D55E00", Bayes = "#0072B2", ML = "#009E73", WLSMV = "#CC79A7")
method_shapes  <- c(`MC-PLS` = 16, Bayes = 17, ML = 15, WLSMV = 18)
scale_method   <- function() list(
  scale_colour_manual(values = method_colours, drop = FALSE),
  scale_shape_manual(values = method_shapes, drop = FALSE)
)

# Facet labels: rows = data condition x cluster size, columns = number of clusters
label_cells <- function(x) {
  mutate(x,
    rowlab = factor(sprintf("%s, n = %d", cond, n),
                    levels = unlist(lapply(cond_levels, \(c) sprintf("%s, n = %d", c, sort(unique(df$n)))))),
    collab = factor(sprintf("k = %d", k), levels = sprintf("k = %d", sort(unique(df$k))))
  )
}

# One figure per parameter: rows = data condition x n, columns = k, x = ICC.
# Bias is shown with +/- 1 MCSD. Cells with fewer than `MIN_REPS` admissible
# replications are shown with hollow points.
plot_bias_paper <- function(param, drop.inadmissible = TRUE) {
  dodge <- position_dodge(width = 0.6)

  summarize_paper(param, drop.inadmissible = drop.inadmissible) |>
    label_cells() |>
    ggplot(aes(x = factor(icc), y = bias, colour = method, group = method,
               ymin = bias - sd, ymax = bias + sd)) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_errorbar(position = dodge, width = 0.4, linewidth = 0.4) +
    geom_point(aes(shape = method, alpha = enough), position = dodge, size = 2) +
    scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
    scale_method() +
    facet_grid(rows = vars(rowlab), cols = vars(collab), scales = "free_y") +
    ylab(if (drop.inadmissible) "Bias" else "Median Bias") +
    xlab("ICC") +
    paper_theme()
}

plot_se_sd_ratio_paper <- function(param) {
  summarize_paper(param) |>
    label_cells() |>
    ggplot(aes(x = factor(icc), y = ratio, colour = method, shape = method, group = method)) +
    annotate("rect",
      xmin = -Inf, xmax = Inf, ymin = 0.9, ymax = 1.1,
      fill = "grey", alpha = 0.4
    ) +
    geom_line(linewidth = 0.5, na.rm = TRUE) +
    geom_point(size = 2, na.rm = TRUE) +
    scale_method() +
    facet_grid(rows = vars(rowlab), cols = vars(collab)) +
    coord_cartesian(ylim = c(0.5, 2.5)) +
    ylab("SE/SD") +
    xlab("ICC") +
    paper_theme()
}

plot_coverage_paper <- function(param) {
  # Monte Carlo error of the coverage of a 95% interval, with R = 200 replications
  mc.se <- sqrt(0.95 * 0.05 / 200)

  summarize_paper(param) |>
    label_cells() |>
    ggplot(aes(x = factor(icc), y = coverage, colour = method, shape = method, group = method)) +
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
    coord_cartesian(ylim = c(0.8, 1)) +
    ylab("Coverage (95% interval)") +
    xlab("ICC") +
    paper_theme()
}

# Percentage of inadmissible point estimates (`p`), or of solutions without
# admissible standard errors (`p.se`)
plot_inadmissible_paper <- function(measure = c("p", "p.se")) {
  measure <- match.arg(measure)

  tbl_inadmissible |>
    mutate(value = .data[[measure]]) |>
    label_cells() |>
    ggplot(aes(x = factor(icc), y = value, colour = method, shape = method, group = method)) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 2) +
    scale_method() +
    facet_grid(rows = vars(rowlab), cols = vars(collab)) +
    scale_y_continuous(limits = c(0, 100)) +
    ylab(if (measure == "p") "Inadmissible solutions (%)" else "Solutions without admissible SEs (%)") +
    xlab("ICC") +
    paper_theme()
}

# Figures for the manuscript
plot_inadmissible_main   <- plot_inadmissible_paper("p")
plot_inadmissible_se     <- plot_inadmissible_paper("p.se")
plot_bias_gw             <- plot_bias_paper("Yw~Xw")
plot_bias_gb             <- plot_bias_paper("Yb~Xb.l2")
plot_bias_lx1b           <- plot_bias_paper("Xb=~x1.l2")
plot_bias_ly1b           <- plot_bias_paper("Yb=~y1.l2")
plot_bias_lx1w           <- plot_bias_paper("Xw=~x1")
plot_bias_gw_all         <- plot_bias_paper("Yw~Xw", drop.inadmissible = FALSE)
plot_bias_gb_all         <- plot_bias_paper("Yb~Xb.l2", drop.inadmissible = FALSE)
plot_bias_lx1b_all       <- plot_bias_paper("Xb=~x1.l2", drop.inadmissible = FALSE)
plot_se_sd_ratio_gw      <- plot_se_sd_ratio_paper("Yw~Xw")
plot_se_sd_ratio_gb      <- plot_se_sd_ratio_paper("Yb~Xb.l2")
plot_se_sd_ratio_lx1b    <- plot_se_sd_ratio_paper("Xb=~x1.l2")
plot_coverage_gw         <- plot_coverage_paper("Yw~Xw")
plot_coverage_gb         <- plot_coverage_paper("Yb~Xb.l2")
plot_coverage_lx1b       <- plot_coverage_paper("Xb=~x1.l2")

# Intraclass correlations (MC-PLS only), averaged over the indicators and the
# n x k combinations (SE/SD and coverage only for cells with enough
# replications with admissible SEs)
tbl_icc_paper <- summarize_paper(paste0("icc.", c("x1", "x2", "x3", "y1", "y2", "y3"))) |>
  filter(method == "MC-PLS") |>
  group_by(Data = cond, ICC = icc) |>
  summarize(
    Bias       = mean(bias),
    `SE/SD`    = mean(ratio, na.rm = TRUE),
    Coverage   = mean(coverage, na.rm = TRUE),
    `Cells`    = sum(!is.na(ratio)) / 6, # out of 12 n x k combinations
    .groups    = "drop"
  ) |>
  mutate(across(c(`SE/SD`, Coverage), \(x) ifelse(is.nan(x), NA_real_, x)))

# Computation time
plot_time_paper <- df |>
  filter(grepl(time.run.id, id)) |>
  distinct(id, method, cond, n, k, time) |>
  mutate(n = factor(n), k = factor(k)) |>
  group_by(method, cond, n, k) |>
  summarize(mean = mean(time, na.rm = TRUE), .groups = "drop") |>
  ggplot(aes(x = k, y = mean, colour = method, shape = method,
             linetype = n, group = interaction(method, n))) +
  geom_line() +
  geom_point(size = 2) +
  scale_method() +
  scale_y_log10() +
  scale_linetype_discrete(name = "Cluster size (n)") +
  facet_wrap(~cond) +
  ylab("Mean Computation Time (seconds)") +
  xlab("Number of clusters (k)") +
  theme_bw() +
  theme(legend.position = "bottom")

time_summary_paper <- df |>
  distinct(id, method, cond, n, k, time) |>
  group_by(method, cond) |>
  summarize(mean = mean(time, na.rm = TRUE), min = min(time), max = max(time), .groups = "drop")

# Number of admissible replications per cell
reps_paper <- df |>
  filter(admissible) |>
  distinct(id, method, cond, n, k, icc) |>
  count(method, cond, n, k, icc, name = "reps")

if (FALSE) {
  print(plot_inadmissible_main)
  print(plot_bias_gb)
  print(plot_se_sd_ratio_gb)
  print(plot_coverage_gb)
  print(plot_time_paper)
}

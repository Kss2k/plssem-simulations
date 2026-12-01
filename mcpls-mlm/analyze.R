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
  stringr::str_extract(files, "^results-(v1-[A-Za-z]+)-([0-9]+)-", group = 1),
  stringr::str_extract(files, "^results-(v1-[A-Za-z]+)-([0-9]+)-", group = 2),
  sep = "-"
), nm = files)

read <- function(path) {
  name <- last(stringr::str_split_1(path, "/"))
  df <- read.csv(path)
  id <- ids[[name]]
  df$id <- paste0(id, "-", df$id)
  df
}


methods_ordered <- c("MC-PLS", "Mplus")

# In TWOLEVEL RANDOM, Mplus standardizes the within-level parameters within each
# cluster, and averages them over the clusters ("Averaged Over Clusters"). For the
# parameters involving the variance of `Yw` (which depends on the random slope)
# this differs from the population-averaged values in the population model. For
# `Yw~Xw` (and `rsd.s`) we use defined parameters in `sim.R` instead, for `Yw~Zw`
# and the loadings of `Yw` we instead compare Mplus against the cluster-averaged
# values, computed under the population model of Model 2.
cluster_averaged_true <- local({
  v <- \(b) b^2 + 0.4^2 + 2 * b * 0.4 * 0.25 + 0.44 # Var(Yw | slope = b)
  E <- \(g) integrate(\(b) g(b) * dnorm(b, 0.4, 0.4), -Inf, Inf, rel.tol = 1e-10)$value
  l <- 0.78
  c(`Yw~Zw`  = E(\(b) 0.4 / sqrt(v(b))),
    `Yw=~y1` = E(\(b) l * sqrt(v(b)) / sqrt(l^2 * v(b) + 1 - l^2)),
    `Yw=~y2` = E(\(b) l * sqrt(v(b)) / sqrt(l^2 * v(b) + 1 - l^2)),
    `Yw=~y3` = E(\(b) l * sqrt(v(b)) / sqrt(l^2 * v(b) + 1 - l^2)))
})

# Only the standardized estimates have true values. The ICCs (`icc.*`) are only
# estimated by MC-PLS (they are always NA for Mplus)
df <- do.call(rbind, lapply(paths, read)) |>
  filter(type == "standardized", !(method == "Mplus" & startsWith(par, "icc."))) |>
  mutate(
    true = ifelse(method == "Mplus" & model.id == 2 & par %in% names(cluster_averaged_true),
                  unname(cluster_averaged_true[par]), true),
    bias = est - true,
    method = factor(method,
      levels = methods_ordered,
      labels = methods_ordered
    ),
  ) |>
  group_by(id, method) |>
  mutate(
    parcombo = paste0(paste0(par, "=", true), collapse = ","),
    admissible.se = all(admissible) & !any(is.na(se) | se > 1) # check SEs when checking admissiblity
  )

# We try to split the simulations into sample size, and model parameter combos
# Within each we look at the performance
simsplit <- expand.grid(
  n = sort(unique(df$n)),
  k = sort(unique(df$k)),
  model.id = sort(unique(df$model.id)),
  drop.inadmissible = c(TRUE, FALSE)
)

par2tex <- list(
  `Yw~Xw`     = "gamma[1]^W",
  `Yw~Zw`     = "gamma[2]^W",
  `Yw~Xw:Zw`  = "gamma[3]^W",
  `Xw~~Zw`    = "phi^W",
  `Yb~Xb.l2`  = "gamma[1]^B",
  `Yb~Zb.l2`  = "gamma[2]^B",
  `Xb~~Zb.l2` = "phi^B",
  `s~Zb.l2`   = "gamma[s]^B",
  `rsd.s`     = "sigma[s]",
  `Yw=~y1`    = "lambda[7]^W",
  `Yw=~y2`    = "lambda[8]^W",
  `Yb=~y1.l2` = "lambda[7]^B",
  `Yb=~y2.l2` = "lambda[8]^B",
  `icc.x1`    = "ICC[1]",
  `icc.y1`    = "ICC[7]"
)

# Count inadmissibles
admissible <- group_by(df, id, method, model.id, ncat, skew, n, k) |> 
  summarize(admissible = unique(admissible)) |>
  group_by(method, model.id, ncat, skew, n, k) |> 
  summarize(nruns = length(admissible),
            ninadmissible = sum(!admissible),
            pinadmissible = sum(!admissible)/length(admissible))

print(admissible, n = 500)


EMPTY_LIST <- vector("list", NROW(simsplit))

plots_inadmissible      <- EMPTY_LIST
plots_time              <- EMPTY_LIST
plots_bias_l1_l2        <- EMPTY_LIST
plots_bias_b1           <- EMPTY_LIST
plots_bias_b1_b2        <- EMPTY_LIST
plots_bias_b2           <- EMPTY_LIST
plots_bias_b3           <- EMPTY_LIST
plots_bias_between      <- EMPTY_LIST
plots_bias_rslope       <- EMPTY_LIST
plots_se_sd_ratio_b1    <- EMPTY_LIST
plots_se_sd_ratio_b2    <- EMPTY_LIST
plots_se_sd_ratio_b3    <- EMPTY_LIST
plots_se_sd_ratio_b1_b2 <- EMPTY_LIST
plots_se_sd_ratio_between <- EMPTY_LIST
plots_se_sd_ratio_rslope  <- EMPTY_LIST
plots_se_sd_b1          <- EMPTY_LIST
plots_se_sd_b2          <- EMPTY_LIST
plots_se_sd_b3          <- EMPTY_LIST

for (i in seq_len(NROW(simsplit))) suppressMessages({
  cat(sprintf("%i...\n", i))
  # ----------------------------------------------------------------------------
  # Simulation settings
  # ----------------------------------------------------------------------------

  n.i <- simsplit$n[[i]]
  k.i <- simsplit$k[[i]]
  model.i <- simsplit$model.id[[i]]
  drop.inadmissible <- simsplit$drop.inadmissible[[i]]

  # ----------------------------------------------------------------------------
  # Inadmissible Solutions
  # ----------------------------------------------------------------------------

  dodge <- position_dodge(width = 0.9)
  pinadmissible <- admissible |>
    filter(n == n.i, k == k.i, model.id == model.i) |>
    ggplot(aes(x = ncat, y = pinadmissible, colour = method, fill = method)) +
    geom_col(alpha = 0.2, position = dodge) +
    facet_grid(rows = vars(skew), scales = "fixed") +
    # coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    # ggtitle(sprintf("Percentage inadmissible solutions (n=%i) model %d", n.i, model.i)) +
    ylab("Percentage inadmissible solutions") +
    xlab("Categories") +
    theme_bw()
  
  pinadmissible2 <- 
    admissible |> mutate(
      ncat = as.factor(ncat),
      pinadmissible = 100 * pinadmissible,
      pinadmissible.scaled = (pinadmissible - max(pinadmissible))^(1/8)
    ) |>
    filter(n == n.i, k == k.i, model.id == model.i) |>
    ggplot(aes(x = ncat, y = skew)) +
    geom_tile(aes(fill=pinadmissible)) +
    geom_text(aes(label=paste0(round(pinadmissible,1), "%"))) +
    facet_wrap(~method) +
    ylab("Percentage inadmissible solutions") +
    xlab("Categories") +
    scale_fill_gradient(low = "white", high = "red") +
    theme_bw()


  if (drop.inadmissible) {
    ids.is.admissible <- group_by(df, id) |>
      summarize(admissible = all(admissible))
    inadmissible.ids <- ids.is.admissible[
      !ids.is.admissible$admissible, "id", drop = TRUE
    ]

    df$inadmissible.id <- df$id %in% inadmissible.ids
    E <- mean

  } else {
    df$inadmissible.id <- df$id %in% FALSE
    E <- median
  }

  # ----------------------------------------------------------------------------
  # Bias Plots
  # ----------------------------------------------------------------------------

  dodge <- position_dodge(width = 0.9)
  plot_bias <- function(param = "Yw~Xw:Zw", ci.width = 1) {
  
    tbl <- filter(df,
      !inadmissible.id &
      par %in% param & n == n.i & k == k.i & model.id == model.i 
    ) |>
    group_by(
      method, ncat, skew, par
    ) |>
    summarize(
        bias       = E(bias, na.rm = TRUE),
        se         = sd(est, na.rm = TRUE),
        bias.lower = bias - ci.width * se,
        bias.upper = bias + ci.width * se
    ) |> 
    mutate(
      ncat = as.factor(ncat),
      par  = sapply(par, \(p) par2tex[[p]])
    )

    plot <- ggplot(tbl, aes(
      x = ncat,
      y = bias,
      colour = method,
      ymin = bias.lower,
      ymax = bias.upper,
      fill = method
    )) +
    geom_col(alpha = 0.2, position = dodge) +
    geom_errorbar(position = dodge, width = 0.25) +
    facet_grid(
      rows = vars(skew),
      cols = vars(par),
      scales = "fixed",
      labeller = label_parsed
    ) +
    # ggtitle(sprintf("n = %i, model = %i", n.i, model.i)) +
    ylab("Bias") +
    xlab("Categories") +
    theme_bw()

    min.y <- -0.5
    max.y <- 0.25
    if (any(tbl$bias.lower < min.y) || any(tbl$bias.upper > max.y))
      plot <- plot + coord_cartesian(ylim = c(min.y, max.y))

    plot
  }


  # ----------------------------------------------------------------------------
  # SD/SE ratio plots
  # ----------------------------------------------------------------------------
  plot_se_sd_ratio <- function(param = "Yw~Xw:Zw") {

    filter(
      df,
      !inadmissible.id &
      par %in% param & n == n.i & k == k.i & model.id == model.i 
    ) |>
      group_by(method, ncat, skew, par) |>
      summarize(
        se = mean(se[admissible.se], na.rm = TRUE),
        sd = sd(est, na.rm = TRUE),
        ratio = se / sd,
        .groups = "drop"
      ) |>
      mutate(
        ncat = factor(ncat),
        par = sapply(par, \(p) par2tex[[p]])
      ) |>
      ggplot(aes(
        x = ncat,
        y = ratio,
        colour = method,
        shape = method,
        group = method
      )) +
      geom_line(linewidth = 0.5) +
      geom_point(size = 2) +
      facet_grid(
        rows = vars(skew),
        cols = vars(par),
        scales = "fixed",
        labeller = label_parsed
      ) +
      ylim(0.8, 1.6) +
      annotate("rect",
        xmin = -Inf, xmax = Inf, ymin = 0.9, ymax = 1.1, 
        fill = "grey", alpha = 0.4
      ) +
      # ggtitle(sprintf("n = %i, model = %i", n.i, model.i)) +
      ylab("SE/SD") +
      xlab("Categories") +
      theme_bw()
  }

  # ----------------------------------------------------------------------------
  # SE + SD plots
  # ----------------------------------------------------------------------------
  plot_se_sd <- function(param = "Yw~Xw:Zw") {

    filter(
      df,
      !inadmissible.id &
      par == param[[1]] & n == n.i & k == k.i & model.id == model.i 
    ) |>
      group_by(method, ncat, skew, par) |>
      summarize(
        se = mean(se[admissible.se], na.rm = TRUE),
        sd = sd(est, na.rm = TRUE),
        .groups = "drop"
      ) |>
      pivot_longer(
        cols = c("sd", "se"),
        names_to = "measure",
        values_to = "values"
      ) |>
      mutate(
        ncat = factor(ncat),
        par = sapply(par, \(p) par2tex[[p]])
      ) |>
      ggplot(aes(
        x = ncat,
        y = values,
        colour = method,
        shape = method,
        group = interaction(method, measure),
        linetype = measure
      )) +
      geom_line(linewidth = 0.5, position = position_dodge(width = 0.15)) +
      geom_point(size = 2) +
      facet_grid(
        rows = vars(skew),
        cols = vars(par),
        scales = "fixed",
        labeller = label_parsed
      ) +
      # ggtitle(sprintf("n = %i, model = %i", n.i, model.i)) +
      ylab("SE/SD") +
      xlab("Categories") +
      theme_bw()
  }

  # ----------------------------------------------------------------------------
  # Computation Time
  # ----------------------------------------------------------------------------

  dodge <- position_dodge(width = 0.9)
  timeplot <-  
    filter(df,
      !inadmissible.id &
      n == n.i & k == k.i & model.id == model.i &
      grepl(time.run.id, id)
    ) |>
    group_by(method, ncat, skew) |>
    summarize(mean_time = mean(time, na.rm = TRUE)) |>
    mutate(ncat = as.factor(ncat)) |>
    ggplot(aes(
      x = ncat,
      y = mean_time,
      colour = method,
      fill = method
    )) +
    geom_col(alpha = 0.2, position = dodge) +
    facet_grid(
      rows = vars(skew),
      scales = "fixed"
    ) +
    # ggtitle(sprintf("n = %i, model = %i", n.i, model.i)) +
    ylab("Mean Computation Time (seconds)") +
    xlab("Categories") +
    theme_bw()

  # ----------------------------------------------------------------------------
  # Save
  # ----------------------------------------------------------------------------
 
  plots_time[[i]] <- timeplot
  # Some parameters only exist in one of the models (e.g., `Yw~Xw:Zw` and `rsd.s`)
  has_par <- \(param) any(df$par %in% param & df$model.id == model.i)
  if_par  <- \(param, plot) if (has_par(param)) plot(param) else NULL

  plots_bias_l1_l2[[i]] <- plot_bias(c("Yw=~y1", "Yw=~y2", "Yb=~y1.l2", "Yb=~y2.l2"))
  plots_bias_b1[[i]] <- plot_bias("Yw~Xw")
  plots_bias_b2[[i]] <- plot_bias("Yw~Zw")
  plots_bias_b1_b2[[i]] <- plot_bias(c("Yw~Xw", "Yw~Zw"))
  plots_bias_b3[[i]] <- if_par("Yw~Xw:Zw", plot_bias)
  plots_bias_between[[i]] <- plot_bias(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"))
  plots_bias_rslope[[i]] <- if_par(c("s~Zb.l2", "rsd.s"), plot_bias)
  plots_se_sd_ratio_b1[[i]] <- plot_se_sd_ratio("Yw~Xw")
  plots_se_sd_ratio_b1_b2[[i]] <- plot_se_sd_ratio(c("Yw~Xw", "Yw~Zw"))
  plots_se_sd_ratio_b2[[i]] <- plot_se_sd_ratio("Yw~Zw")
  plots_se_sd_ratio_b3[[i]] <- if_par("Yw~Xw:Zw", plot_se_sd_ratio)
  plots_se_sd_ratio_between[[i]] <- plot_se_sd_ratio(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"))
  plots_se_sd_ratio_rslope[[i]] <- if_par(c("s~Zb.l2", "rsd.s"), plot_se_sd_ratio)
  plots_se_sd_b1[[i]] <- plot_se_sd("Yw~Xw")
  plots_se_sd_b2[[i]] <- plot_se_sd("Yw~Zw")
  plots_se_sd_b3[[i]] <- if_par("Yw~Xw:Zw", plot_se_sd)
  plots_inadmissible[[i]] <- pinadmissible
})

dodge <- 0.25
# A plot with computation time accross all conditions and methods
plot_time_all <- print(
  df |> mutate(n = as.factor(n), ncat = factor(ncat)) |> # ncat = Inf (continuous)
  group_by(method, model.id, ncat, n) |>
  summarize(mean = mean(time), sd = sd(time), lower = mean - sd, upper = mean + sd) |>
  ggplot(aes(x = ncat, y = mean, colour = method, linetype = n, shape = n,
             group = interaction(method, n))) +
  geom_line(position = position_dodge(width = dodge)) +
  geom_point(position = position_dodge(width = dodge)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), position = position_dodge(width = dodge)) +
  scale_y_log10() +
  facet_wrap(~model.id) +
  theme_bw() +
  ylab("Mean Computation Time (seconds)") +
  xlab("Categories")
)

target.n <- 20
target.k <- 30
target.id <- 1 # 1 = within_xz, 2 = random_slope
target.drop <- TRUE # drop inadmissible solutions?
idx <- which(simsplit$n == target.n & simsplit$k == target.k & simsplit$model.id == target.id &
             simsplit$drop.inadmissible == target.drop)

if (FALSE) {
  print(plots_inadmissible[[idx]])
  print(plots_time[[idx]])
  print(plots_bias_l1_l2[[idx]])
  print(plots_bias_b1[[idx]])
  print(plots_bias_b2[[idx]])
  print(plots_bias_b3[[idx]])
  print(plots_bias_between[[idx]])
  print(plots_bias_rslope[[idx]])
  print(plots_se_sd_ratio_b1[[idx]])
  print(plots_se_sd_ratio_b2[[idx]])
  print(plots_se_sd_ratio_b3[[idx]])
  print(plots_se_sd_ratio_between[[idx]])
  print(plots_se_sd_ratio_rslope[[idx]])
  print(plots_se_sd_b1[[idx]])
  print(plots_se_sd_b2[[idx]])
  print(plots_se_sd_b3[[idx]])
}


# ──────────────────────────────────────────────────────────────────────────────
# Plots for the manuscript
# ──────────────────────────────────────────────────────────────────────────────
# The plots above are split by n, k and model. For the manuscript we instead
# show all the n x k combinations in one figure (one row per combination), for
# a single model, with the data conditions (number of categories and threshold
# distribution) on the x-axis.

cond_levels <- c("Continuous", "2 (Sym.)", "2 (Mod.)", "5 (Sym.)", "5 (Mod.)")
model_labels <- c(`1` = "Model 1: Within-level interaction",
                  `2` = "Model 2: Random slope")

nk_levels <- unlist(lapply(sort(unique(df$n)), \(n) sprintf("n = %d, k = %d", n, sort(unique(df$k)))))

df_paper <- df |>
  ungroup() |>
  mutate(
    cond = factor(case_when(
      is.infinite(ncat) | ncat == "Inf" ~ "Continuous",
      skew == "Symmetric" ~ sprintf("%s (Sym.)", ncat),
      skew == "Moderate"  ~ sprintf("%s (Mod.)", ncat)
    ), levels = cond_levels),
    nk = factor(sprintf("n = %d, k = %d", n, k), levels = nk_levels)
  )

# Replications where at least one estimator yielded an inadmissible solution
inadmissible_ids_paper <- df_paper |>
  group_by(id) |>
  summarize(admissible = all(admissible)) |>
  filter(!admissible) |>
  pull(id)

summarize_paper <- function(param, model, drop.inadmissible = TRUE) {
  # Mean based bias when inadmissible solutions are dropped, median based
  # bias when they are kept (as in the main analysis above)
  E <- if (drop.inadmissible) mean else median

  df_paper |>
    filter(
      par %in% param, model.id == model,
      !(drop.inadmissible & id %in% inadmissible_ids_paper)
    ) |>
    group_by(method, cond, nk, par) |>
    summarize(
      bias  = E(bias, na.rm = TRUE),
      sd    = sd(est, na.rm = TRUE),
      se    = mean(se[admissible.se], na.rm = TRUE),
      ratio = se / sd,
      # coverage of the 95% confidence (MC-PLS) or credible (Mplus) intervals
      coverage = mean(ci.lower <= true & true <= ci.upper, na.rm = TRUE),
      .groups = "drop"
    ) |>
    mutate(par = factor(par, levels = param, labels = unlist(par2tex[param])))
}

paper_theme <- function() {
  theme_bw(base_size = 14) +
  theme(
    axis.text.x     = element_text(angle = 35, hjust = 1),
    legend.position = "bottom",
    legend.title    = element_blank()
  )
}

plot_bias_paper <- function(param, model, drop.inadmissible = TRUE) {
  dodge <- position_dodge(width = 0.9)

  summarize_paper(param, model, drop.inadmissible = drop.inadmissible) |>
    ggplot(aes(
      x = cond, y = bias, colour = method, fill = method,
      ymin = bias - sd, ymax = bias + sd
    )) +
    geom_hline(yintercept = 0, linewidth = 0.3) +
    geom_col(alpha = 0.2, position = dodge) +
    geom_errorbar(position = dodge, width = 0.25) +
    facet_grid(
      rows = vars(nk), cols = vars(par), scales = "free_y",
      labeller = labeller(par = label_parsed, nk = label_value)
    ) +
    ylab(if (drop.inadmissible) "Bias" else "Median Bias") +
    xlab("Categories (threshold distribution)") +
    paper_theme()
}

plot_se_sd_ratio_paper <- function(param, model) {
  summarize_paper(param, model, drop.inadmissible = TRUE) |>
    ggplot(aes(x = cond, y = ratio, colour = method, shape = method, group = method)) +
    annotate("rect",
      xmin = -Inf, xmax = Inf, ymin = 0.9, ymax = 1.1,
      fill = "grey", alpha = 0.4
    ) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 2) +
    facet_grid(
      rows = vars(nk), cols = vars(par),
      labeller = labeller(par = label_parsed, nk = label_value)
    ) +
    ylab("SE/SD") +
    xlab("Categories (threshold distribution)") +
    paper_theme()
}

plot_coverage_paper <- function(param, model) {
  # Monte Carlo error of the coverage of a 95% interval, with R = 200 replications
  mc.se <- sqrt(0.95 * 0.05 / 200)

  summarize_paper(param, model, drop.inadmissible = TRUE) |>
    ggplot(aes(x = cond, y = coverage, colour = method, shape = method, group = method)) +
    annotate("rect",
      xmin = -Inf, xmax = Inf, ymin = 0.95 - 2 * mc.se, ymax = 0.95 + 2 * mc.se,
      fill = "grey", alpha = 0.4
    ) +
    geom_hline(yintercept = 0.95, linewidth = 0.3) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 2) +
    facet_grid(
      rows = vars(nk), cols = vars(par),
      labeller = labeller(par = label_parsed, nk = label_value)
    ) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    ylab("Coverage (95% interval)") +
    xlab("Categories (threshold distribution)") +
    paper_theme()
}

# Model 1: within-level interaction model
plot_bias_within_m1       <- plot_bias_paper(c("Yw~Xw", "Yw~Zw", "Yw~Xw:Zw"), model = 1)
plot_bias_between_m1        <- plot_bias_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 1)
plot_bias_loadings_m1       <- plot_bias_paper(c("Yw=~y1", "Yw=~y2", "Yb=~y1.l2", "Yb=~y2.l2"), model = 1)
plot_se_sd_ratio_within_m1  <- plot_se_sd_ratio_paper(c("Yw~Xw", "Yw~Zw", "Yw~Xw:Zw"), model = 1)
plot_se_sd_ratio_between_m1 <- plot_se_sd_ratio_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 1)
plot_bias_within_m1_all     <- plot_bias_paper(c("Yw~Xw", "Yw~Zw", "Yw~Xw:Zw"), model = 1,
                                               drop.inadmissible = FALSE)

# Model 2: random slope (cross-level interaction) model
plot_bias_rslope_m2         <- plot_bias_paper(c("Yw~Xw", "s~Zb.l2", "rsd.s"), model = 2)
plot_bias_between_m2        <- plot_bias_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 2)
plot_bias_loadings_m2       <- plot_bias_paper(c("Yw=~y1", "Yw=~y2", "Yb=~y1.l2", "Yb=~y2.l2"), model = 2)
plot_se_sd_ratio_rslope_m2  <- plot_se_sd_ratio_paper(c("Yw~Xw", "s~Zb.l2", "rsd.s"), model = 2)
plot_bias_rslope_m2_all     <- plot_bias_paper(c("Yw~Xw", "s~Zb.l2", "rsd.s"), model = 2,
                                               drop.inadmissible = FALSE)
plot_bias_between_m2_all    <- plot_bias_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 2,
                                               drop.inadmissible = FALSE)
plot_se_sd_ratio_between_m2 <-plot_se_sd_ratio_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 2)

# Coverage of the 95% intervals
plot_coverage_within_m1  <- plot_coverage_paper(c("Yw~Xw", "Yw~Zw", "Yw~Xw:Zw"), model = 1)
plot_coverage_rslope_m2  <- plot_coverage_paper(c("Yw~Xw", "s~Zb.l2", "rsd.s"), model = 2)
plot_coverage_between_m1 <- plot_coverage_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 1)
plot_coverage_between_m2 <- plot_coverage_paper(c("Yb~Xb.l2", "Yb~Zb.l2", "Xb~~Zb.l2"), model = 2)

# Intraclass correlations (MC-PLS only), averaged over the indicators of each
# latent variable, and over the n x k combinations
tbl_icc_paper <- df_paper |>
  filter(method == "MC-PLS", startsWith(par, "icc."), !id %in% inadmissible_ids_paper) |>
  mutate(Indicators = ifelse(grepl("^icc\\.y", par), "$y_7, \\dots, y_9$", "$y_1, \\dots, y_6$")) |>
  group_by(model.id, Indicators, cond, par, nk) |>
  summarize(
    bias     = mean(bias, na.rm = TRUE),
    ratio    = mean(se[admissible.se], na.rm = TRUE) / sd(est, na.rm = TRUE),
    coverage = mean(ci.lower <= true & true <= ci.upper, na.rm = TRUE),
    .groups  = "drop"
  ) |>
  group_by(Model = model.id, Indicators, cond) |>
  summarize(Bias = mean(bias), `SE/SD` = mean(ratio), Coverage = mean(coverage), .groups = "drop") |>
  arrange(Model, Indicators, cond)

# Percentage of inadmissible solutions (Mplus only, as MC-PLS didn't yield any)
tbl_inadmissible_paper <- df_paper |>
  distinct(id, method, model.id, cond, n, k, admissible) |>
  group_by(method, model.id, cond, n, k) |>
  summarize(p = 100 * mean(!admissible), .groups = "drop")

n_inadmissible_mcpls <- sum(tbl_inadmissible_paper$p[tbl_inadmissible_paper$method == "MC-PLS"] > 0)

tbl_inadmissible_wide <- tbl_inadmissible_paper |>
  filter(method == "Mplus") |>
  select(Model = model.id, n, k, cond, p) |>
  pivot_wider(names_from = cond, values_from = p) |>
  arrange(Model, n, k)

# Computation time
plot_time_paper <- df_paper |>
  distinct(id, method, model.id, n, k, time) |>
  mutate(model = model_labels[as.character(model.id)], n = factor(n), k = factor(k)) |>
  group_by(method, model, n, k) |>
  summarize(mean = mean(time, na.rm = TRUE), .groups = "drop") |>
  ggplot(aes(x = k, y = mean, colour = method, shape = method,
             linetype = n, group = interaction(method, n))) +
  geom_line() +
  geom_point(size = 2) +
  scale_y_log10() +
  scale_linetype_discrete(name = "Cluster size (n)") +
  facet_wrap(~model) +
  ylab("Mean Computation Time (seconds)") +
  xlab("Number of clusters (k)") +
  theme_bw() +
  theme(legend.position = "bottom")

time_summary_paper <- df_paper |>
  distinct(id, method, model.id, n, k, time) |>
  group_by(method, model.id) |>
  summarize(mean = mean(time, na.rm = TRUE), min = min(time), max = max(time), .groups = "drop")

# Number of replications per cell (after removing inadmissible solutions)
reps_paper <- df_paper |>
  filter(!id %in% inadmissible_ids_paper) |>
  distinct(id, method, model.id, cond, n, k) |>
  count(method, model.id, cond, n, k, name = "reps")

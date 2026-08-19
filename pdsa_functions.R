### PDSA generalized functions ###
### Reusable building blocks extracted from PDSA.R's nested-loop workflow:
### outer loop = parameter x percentile scenario, inner loop = PSA draws per scenario.

### ---------------------------- Data loading ------------------------------ ###

#' Read and stack multiple PSA output CSVs
#' @param files character vector of file paths
#' @param row_range optional integer index to subset rows from each file before stacking
#'   (e.g. to drop a stray header/index row, as PDSA.R did with [2:504001,])
load_psa_files <- function(files, sep = ";", dec = ",", row_range = NULL) {
  dat_list <- lapply(files, function(f) {
    d <- read.csv2(f, header = TRUE, sep = sep, dec = dec)
    if (!is.null(row_range)) d <- d[row_range, ]
    d
  })
  do.call(rbind, dat_list)
}

#' Null out rows where a column exceeds (or falls below) a threshold
exclude_outliers <- function(df, col, threshold, direction = c("above", "below")) {
  direction <- match.arg(direction)
  idx <- if (direction == "above") which(df[[col]] > threshold) else which(df[[col]] < threshold)
  df[idx, ] <- NA
  df
}

### ------------------------- Scenario bookkeeping -------------------------- ###

#' Percentile grid for the outer sweep, e.g. 21 points at step 0.05: 0.025..0.475, 0.5, 0.525..0.975
#' Kept as a two-sided sequence (half-step around the median) to match how these grids are conventionally built.
percentile_grid <- function(step = 0.05, tail_prob = 0.025) {
  lower <- seq(tail_prob, 0.5 - step / 2, by = step)
  upper <- seq(0.5 + step / 2, 1 - tail_prob, by = step)
  c(lower, 0.5, upper)
}

#' Repeat a percentile grid across parameters, in row order (grid varies fastest)
percentile_grid_full <- function(grid, n_params) rep(grid, n_params)

#' Build the scenario id (parval) that identifies one (parameter, scenario) block
#' across n_params * n_scenarios blocks, each block repeated n_draws times, whole thing repeated n_files times
assign_scenario_id <- function(n_params, n_scenarios, n_draws, n_files = 1) {
  rep(rep(seq_len(n_params * n_scenarios), each = n_draws), n_files)
}

### ------------------------------ Aggregation ------------------------------ ###

#' Collapse inner-loop PSA draws to one mean (or other summary) row per scenario id
aggregate_by_scenario <- function(df, scenario_col, value_cols, fun = mean, ...) {
  aggregate(df[value_cols], by = list(scenario = df[[scenario_col]]), FUN = fun, ...)
}

### ------------------------------ Outcomes --------------------------------- ###

calc_icer <- function(IncrC, IncrQ) IncrC / IncrQ
calc_inmb <- function(IncrQ, IncrC, wtp) IncrQ * wtp - IncrC
calc_rel_outcome <- function(x, basecase) x - basecase

#' Center an outcome on each parameter's OWN base-case scenario (not the global base case).
#' Matches by parameter name rather than row position/order, unlike the original rep()-based centering.
center_by_parameter <- function(df, param_col, value_col, scenario_col, base_scenario) {
  is_base <- df[[scenario_col]] == base_scenario
  base_lookup <- setNames(df[[value_col]][is_base], as.character(df[[param_col]][is_base]))
  df[[value_col]] - base_lookup[as.character(df[[param_col]])]
}

### ------------------------------ Dominance -------------------------------- ###

#' Dominance label per scenario (kept separate from alpha weighting, unlike PDSA.R's within() block
#' which accidentally overwrote the label with a numeric alpha value)
flag_dominance <- function(IncrC, IncrQ) {
  out <- rep(NA_character_, length(IncrC))
  out[IncrC <= 0 & IncrQ > 0]  <- "Dominates"
  out[IncrC > 0  & IncrQ <= 0] <- "Dominated"
  out
}

#' Plot alpha/opacity weights by dominance status
flag_alpha <- function(IncrC, IncrQ, alpha_dominant = 0.45, alpha_dominated = 0.8, alpha_other = 0.5) {
  out <- rep(alpha_other, length(IncrC))
  out[IncrC <= 0 & IncrQ > 0] <- alpha_dominant
  out[IncrC > 0  & IncrQ <= 0] <- alpha_dominated
  out
}

### ------------------------------- Ordering -------------------------------- ###

#' Factor levels for a parameter column, ordered by absolute outcome range (for tornado plots)
order_params_by_range <- function(df, param_col, value_col) {
  ranges <- tapply(df[[value_col]], df[[param_col]], function(x) abs(diff(range(x, na.rm = TRUE))))
  factor(df[[param_col]], levels = names(sort(ranges)))
}

### -------------------------------- Plots ----------------------------------- ###

library(ggplot2)
library(forcats)

#' Generic tornado/DSA bar plot, parameterized by column names instead of copy-pasted per script
build_dsa_tornado <- function(df, param_col, value_col, fill_col, order_col,
                               y_label, breaks, limits, labels,
                               alpha_col = NULL, basecase_line = NULL) {
  aes_bar <- aes(x = fct_reorder(.data[[param_col]], .data[[order_col]], .desc = FALSE))
  if (!is.null(alpha_col)) aes_bar$alpha <- as.name(alpha_col)

  p <- ggplot(df, aes(x = .data[[param_col]], y = .data[[value_col]], fill = .data[[fill_col]])) +
    geom_bar(stat = "identity", position = "dodge", aes_bar) +
    scale_y_continuous(name = y_label, breaks = breaks, limits = limits, labels = labels) +
    scale_x_discrete(name = "Parameter") +
    theme(axis.ticks.y = element_blank(), panel.grid = element_blank(),
          panel.grid.major.x = element_line(colour = "grey80"),
          panel.grid.minor.x = element_line(colour = "grey80"),
          legend.title = element_blank(), legend.position = "bottom") +
    coord_flip()

  if (!is.null(alpha_col)) p <- p + scale_alpha(range = c(0.6, 1.0), guide = "none")
  if (!is.null(basecase_line)) p <- p + geom_hline(yintercept = basecase_line, color = "grey50")
  p + geom_hline(yintercept = 0, color = "grey50", linetype = "dashed")
}

#' Generic outcome-by-percentile line plot (one line per parameter across its scenario grid)
build_decile_lineplot <- function(df, x_col, y_col, group_col, y_label,
                                   breaks, limits, labels,
                                   x_breaks, x_labels, x_limits = c(0, 1)) {
  ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], group = .data[[group_col]])) +
    geom_line(aes(color = .data[[group_col]])) +
    geom_point(aes(color = .data[[group_col]])) +
    scale_y_continuous(name = y_label, breaks = breaks, limits = limits, labels = labels) +
    scale_x_continuous(name = "Percentile of parameter distribution",
                        breaks = x_breaks, labels = x_labels, limits = x_limits) +
    geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
    theme(legend.title = element_blank(), legend.position = "right")
}

### --------------------------- Distribution plots ---------------------------- ###

#' Classify a percentile-grid scenario as "lower" or "upper" half relative to
#' the median (0.5), for the red/teal split used by build_dsa_distribution_facets().
#' The exact mid-point scenario (percentile == mid) belongs to neither arm and
#' is returned as NA, matching how the tornado plots' "lower"/"upper" dodge
#' groups already exclude the base-case scenario.
dsa_side <- function(percentile, mid = 0.5) {
  ifelse(percentile < mid, "lower", ifelse(percentile > mid, "upper", NA_character_))
}

#' Vreman-manuscript-style distribution plot: one facet per parameter, PSA
#' draws colored by whether their scenario sits in the lower (red) or upper
#' (teal) half of that parameter's percentile grid, with a dashed reference
#' line at the base-case outcome value.
#'
#' Needs raw per-draw data, not the per-scenario mean the tornado plots use --
#' e.g. the original \code{dat} loaded by load_psa_files() before
#' aggregate_by_scenario() collapses it, or run_owsa_psa(..., keep_draws =
#' TRUE)'s \code{"draws"} attribute (compare_dsa.R).
#'
#' @param df long data.frame, one row per PSA draw.
#' @param param_col column identifying which parameter's facet a draw belongs to.
#' @param value_col numeric outcome column (e.g. relICER, relINMB).
#' @param side_col column with values "lower"/"upper" (see dsa_side()); rows
#'   with any other value (e.g. NA for the mid-point scenario) are dropped.
#' @param x_label x-axis label.
#' @param basecase_value reference value for the dashed vline, default 0
#'   (appropriate for outcomes already centered by center_by_parameter()).
#' @param type "histogram" (default) or "density".
#' @param bins histogram bin count; ignored when type = "density".
build_dsa_distribution_facets <- function(df, param_col, value_col, side_col,
                                           x_label, basecase_value = 0,
                                           type = c("histogram", "density"), bins = 30) {
  type <- match.arg(type)
  df <- df[!is.na(df[[side_col]]), ]

  p <- ggplot(df, aes(x = .data[[value_col]], fill = .data[[side_col]]))
  p <- p + if (type == "histogram") {
    geom_histogram(bins = bins, alpha = 0.7, position = "identity", colour = NA)
  } else {
    geom_density(alpha = 0.5, colour = NA)
  }
  p +
    facet_wrap(vars(.data[[param_col]])) +
    scale_fill_manual(values = c(lower = "#F8766D", upper = "#00BFC4"), guide = "none") +
    geom_vline(xintercept = basecase_value, linetype = "dashed", color = "grey40") +
    scale_x_continuous(name = x_label) +
    theme(panel.grid.minor = element_blank(),
          panel.background = element_rect(fill = "white", colour = "grey80"),
          strip.background = element_rect(fill = "grey95", colour = "grey80"))
}

#' Density-strip plot (Jackson 2008 style, as used for the posterior-distribution
#' figures in Jackson/Sharples/Thompson): one horizontal strip per row, shading
#' intensity proportional to that row's kernel density (each row normalized to
#' its own max, so every row's mode reads as fully black regardless of spread),
#' a long tick at the mean, and two short ticks at the 10%/90% quantiles.
#'
#' Needs raw draws per row, same as build_dsa_distribution_facets() -- one row
#' in \code{df} per PSA draw, not per-scenario summary stats.
#'
#' @param df long data.frame, one row per draw.
#' @param row_col column identifying which strip a draw belongs to (e.g.
#'   parameter name, or a scenario/model label).
#' @param value_col numeric outcome column.
#' @param x_label x-axis label.
#' @param row_order optional character vector giving row_col's levels top to
#'   bottom as plotted; default is order of first appearance in df.
#' @param basecase_value optional reference vline (e.g. 0).
#' @param n_grid number of x-axis points the density is evaluated at per strip,
#'   shared across all strips so they align on one x-axis.
#' @param strip_height strip thickness in row units (0-1).
build_density_strip <- function(df, row_col, value_col, x_label,
                                 row_order = NULL, basecase_value = NULL,
                                 n_grid = 512, strip_height = 0.6) {
  rows <- if (is.null(row_order)) unique(df[[row_col]]) else row_order
  row_y <- setNames(seq_along(rows), rows)  # first row plotted at bottom (y = 1)...
  xr <- range(df[[value_col]], na.rm = TRUE)
  bin_width <- diff(xr) / (n_grid - 1)

  strip_data <- do.call(rbind, lapply(rows, function(r) {
    x <- df[[value_col]][df[[row_col]] == r]
    d <- density(x, from = xr[1], to = xr[2], n = n_grid)
    data.frame(y = row_y[[r]], x = d$x, dens = d$y / max(d$y))
  }))

  tick_data <- do.call(rbind, lapply(rows, function(r) {
    x <- df[[value_col]][df[[row_col]] == r]
    q <- quantile(x, c(0.1, 0.9), na.rm = TRUE)
    data.frame(y = row_y[[r]], mean = mean(x, na.rm = TRUE), q10 = q[[1]], q90 = q[[2]])
  }))

  p <- ggplot() +
    geom_tile(data = strip_data, aes(x = x, y = y, alpha = dens),
              fill = "black", width = bin_width, height = strip_height) +
    scale_alpha_continuous(range = c(0, 1), guide = "none") +
    geom_segment(data = tick_data,
                 aes(x = mean, xend = mean, y = y - strip_height * 0.45, yend = y + strip_height * 0.45),
                 colour = "black", linewidth = 0.6) +
    geom_segment(data = tick_data,
                 aes(x = q10, xend = q10, y = y - strip_height * 0.3, yend = y + strip_height * 0.3),
                 colour = "black", linewidth = 0.4) +
    geom_segment(data = tick_data,
                 aes(x = q90, xend = q90, y = y - strip_height * 0.3, yend = y + strip_height * 0.3),
                 colour = "black", linewidth = 0.4) +
    scale_x_continuous(name = x_label) +
    scale_y_continuous(name = NULL, breaks = row_y, labels = names(row_y),
                        expand = expansion(add = 0.6)) +
    theme(panel.background = element_rect(fill = "white", colour = "black"),
          panel.grid.major.y = element_line(colour = "grey90"),
          panel.grid.minor = element_blank())

  if (!is.null(basecase_value)) {
    p <- p + geom_vline(xintercept = basecase_value, linetype = "dashed", colour = "grey50")
  }
  p
}

### -------------------------- End of pdsa_functions.R ----------------------- ###

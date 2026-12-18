# Synthetic Control: Excelsior Scholarship (NY) vs. neighboring states
#
# Based on the BEPP 280 Class 19 demo, which uses the MSCMT package:
# https://cran.r-project.org/web/packages/MSCMT/vignettes/WorkingWithMSCMT.html
#
# Usage: run this whole file (e.g. Source in RStudio). It defines run_synth(),
# then fits two samples at the bottom: the 4-state sample (NY vs. DE, MD, NJ,
# PA; 16 models) and the national sample (NY vs. states with complete data that
# the policy screen doesn't exclude, at most 5 donors per synthetic control;
# 3 models). It saves figures to figures/: for the 4-state sample, three facet
# grids (NY vs. synthetic NY, placebo gaps, post/pre RMSPE ratio ranking); for
# the national sample, one figure combining all three side by side. The data
# files are found relative to this script's folder, so R's working directory
# doesn't matter.
#
# Design choices:
#   * Treated unit is NY. Donor pool is every other state in the file except
#     DC; set exclude_dc = FALSE to include DC. States missing data they need
#     are dropped. max_donors caps how many donors get nonzero weight.
#   * Treatment year is 2017, when Excelsior started (first cohort: fall 2017).
#     Pre-period is 2010-2016; post years are 2017-2019.
#   * If NY is missing a pre-period year, the pre-period starts at the first
#     year after its last missing one.
#   * Count variables are indexed to their own 2016 value (= 100). NY is far
#     larger than any donor state, and a synthetic control is a weighted
#     average of donors (weights >= 0 that sum to 1), so it cannot match NY's
#     raw levels; indexing compares trends instead. Rates (names ending in
#     _rate or _pct, plus bls_lfpr and bls_epop) stay in their own units.
#     Set index_base = NULL to use raw levels for everything.
#   * agg = "id" matches each predictor in every pre-period year; agg = "mean"
#     matches pre-period averages. With agg = "id", the outcome's yearly values
#     usually take all the predictor weight, leaving covariates with none.
#   * Predictor weights (V) are chosen by MSCMT to minimize the outcome's
#     pre-period MSPE (the standard data-driven approach).
#   * Inference: per-year p-values from standardized gaps (each state's gap
#     divided by its own pre-period RMSPE, ranked across all states; Galiani &
#     Quistorff 2017), and the post/pre RMSPE ratio ranking across all states
#     (Abadie, Diamond & Hainmueller 2010). Neither drops any placebo; the
#     exclude_ratio cutoff only decides which placebo lines are drawn lighter.

library(MSCMT)
library(ggplot2)
library(patchwork)   # combines plots side by side (install.packages("patchwork"))

# Find the folder this script lives in (the repository's main folder), so the
# data path works no matter what R's working directory is.
script_dir <- tryCatch(dirname(sys.frame(1)$ofile),          # source("...")
                       error = function(e) NULL)
if (is.null(script_dir) && requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable()) {                              # RStudio editor
  script_dir <- dirname(rstudioapi::getSourceEditorContext()$path)
}
if (is.null(script_dir) || script_dir == "") script_dir <- getwd()  # fallback

run_synth <- function(outcome    = "ftfirst_full_time_total",  # full-time, first-time
                                                       # degree/certificate-seeking undergrads
                      match_vars = outcome,           # variables used to choose weights
                      data_path  = file.path(script_dir, "Cleaned Data - Howard Sample",
                                             "Analysis", "state_panel_with_psu.csv"),
                      treated    = "NY",
                      exclude_dc = TRUE,              # drop DC from the donor pool
                      exclude_states = NULL,          # other states to drop from it
                      treat_year = 2017,              # first treated year
                      pre_start  = 2010,              # first pre-treatment year
                      post_years = treat_year:2019,
                      index_base = treat_year - 1,    # 2016 = 100; NULL = raw levels
                      exclude_ratio = 5,              # placebos with pre-MSPE > 5x NY's are
                                                      # drawn lighter (display only)
                      agg = "id",                     # "id" = each year; "mean" = average
                      windows = NULL,                 # list of c(start, end) periods to
                                                      # average over; NULL = whole pre-period
                      alternative = "two.sided",      # or "greater" / "less"
                      max_donors = NULL,              # at most this many donors with
                                                      # nonzero weight; NULL = no limit
                      seed = 1) {

  vars     <- unique(c(outcome, match_vars))
  last_pre <- treat_year - 1                         # last pre-treatment year (2016)

  # ---- 1. Load and prepare the data ----------------------------------------
  if (!file.exists(data_path)) {
    stop("Data file not found: ", data_path,
         "\nSet the working directory to the repository's main folder, ",
         "or pass data_path = \"<full path to the csv>\".")
  }
  df <- read.csv(data_path)
  # Black and Hispanic FTFT as a percent of all undergraduates (like the
  # existing ftft_share_of_undergraduate_pct, which is FTFT / all undergrads)
  df$black_ftft_share_of_undergraduate_pct    <-
    100 * df$race_black_or_african_american_total / df$ug_grand_total
  df$hispanic_ftft_share_of_undergraduate_pct <-
    100 * df$race_hispanic_total / df$ug_grand_total
  df <- df[, c("stabbr", "year", vars)]

  # Optionally drop DC (a single institution, so a noisy donor) and any other
  # states listed in exclude_states (e.g. states with their own policy change)
  if (exclude_dc) df <- df[df$stabbr != "DC", ]
  if (length(exclude_states) > 0) df <- df[!df$stabbr %in% exclude_states, ]

  # Index count variables to 100 in the base year, separately for each state:
  # attach each state's base-year values as extra columns, then divide.
  is_rate    <- grepl("_rate$|_pct$", vars) | vars %in% c("bls_lfpr", "bls_epop")
  index_vars <- vars[!is_rate]
  if (!is.null(index_base) && length(index_vars) > 0) {
    base <- df[df$year == index_base, c("stabbr", index_vars)]
    df   <- merge(df, base, by = "stabbr", suffixes = c("", ".base"))
    for (v in index_vars) df[[v]] <- 100 * df[[v]] / df[[paste0(v, ".base")]]
  }
  df <- df[df$year >= pre_start & df$year <= max(post_years), c("stabbr", "year", vars)]

  # A row is usable if the outcome is present (every year) and, in pre-period
  # years, every matching variable is too. Matching variables are only used in
  # the pre-period, so a missing post-period value shouldn't drop a state.
  finite  <- is.finite(as.matrix(df[, vars, drop = FALSE]))  # FALSE if missing/Inf
  df$row_ok <- finite[, outcome] & (df$year > last_pre | rowSums(!finite) == 0)

  # NY must have the outcome in every post year
  if (any(!df$row_ok[df$stabbr == treated & df$year > last_pre]))
    stop(treated, " is missing ", outcome, " in a post-treatment year.")

  # Start the pre-period after the last pre-period year NY has missing data
  bad_years <- df$year[df$stabbr == treated & !df$row_ok]
  if (length(bad_years) > 0) {
    pre_start <- max(bad_years) + 1
    message(treated, " has missing data before ", pre_start,
            ", so the pre-period starts in ", pre_start, ".")
    if (pre_start >= last_pre) stop("Too few pre-treatment years for ", treated)
    df <- df[df$year >= pre_start, ]
  }
  pre_years <- pre_start:last_pre
  all_years <- pre_start:max(post_years)

  # Synthetic control needs a complete panel: drop any donor with a missing
  # (or, after indexing, infinite) value it needs.
  ok <- tapply(df$row_ok, df$stabbr, all)
  if (any(!ok)) message("Dropping donors with missing data: ",
                        paste(names(ok)[!ok], collapse = ", "))
  df <- df[df$stabbr %in% names(ok)[ok], c("stabbr", "year", vars)]

  # MSCMT wants a list of (year x state) matrices, one per variable
  df$unit_id <- as.integer(factor(df$stabbr))
  dat    <- listFromLong(df, unit.variable = "unit_id", time.variable = "year",
                         unit.names.variable = "stabbr")
  donors <- setdiff(colnames(dat[[1]]), treated)
  units  <- c(treated, donors)

  # ---- 2. Specify the model ------------------------------------------------
  # Outcome whose pre-period fit is optimized
  times.dep  <- cbind(c(pre_start, last_pre))
  colnames(times.dep) <- outcome
  # Matching (predictor) variables: each variable over each time window
  # (by default one window, the whole pre-period). agg = "id" matches every
  # year in a window separately; "mean" matches the window's average.
  if (is.null(windows)) windows <- list(c(pre_start, last_pre))
  windows    <- Filter(function(w) w[1] >= pre_start, windows)  # skip missing years
  times.pred <- do.call(cbind, lapply(windows, function(w)
                  sapply(match_vars, function(v) w)))
  colnames(times.pred) <- rep(match_vars, times = length(windows))

  # Drop averaged predictors that are identical for every state (e.g. the
  # 2016 average when counts are indexed to 2016 = 100). MSCMT divides each
  # predictor by its standard deviation across states, so a predictor with
  # zero variation makes its solver fail; it carries no information anyway.
  if (agg == "mean") {
    varies <- sapply(seq_len(ncol(times.pred)), function(j) {
      yrs <- as.character(times.pred[1, j]:times.pred[2, j])
      sd(colMeans(dat[[colnames(times.pred)[j]]][yrs, , drop = FALSE])) > 1e-8
    })
    if (any(!varies)) message("Dropping predictors identical across states: ",
      paste0(colnames(times.pred)[!varies], " ", times.pred[1, !varies], "-",
             times.pred[2, !varies], collapse = ", "))
    times.pred <- times.pred[, varies, drop = FALSE]
  }
  agg.fns <- rep(agg, ncol(times.pred))

  # ---- 3. Run the synthetic control and the placebo tests ------------------
  # The model is fit for NY *and* for each donor as if it were treated (the
  # placebos). NY is left out of the placebos' donor pools (MSCMT's default).
  if (is.null(max_donors)) {
    # placebo = TRUE does all of this in one call
    fits <- mscmt(dat, treated, donors, times.dep, times.pred, agg.fns,
                  seed = seed, placebo = TRUE, verbose = FALSE)
  } else {
    # Sparse version: fit each unit, then, if more than max_donors donors got
    # weight, refit using only its max_donors largest-weight donors. (A
    # heuristic: not guaranteed to be the best possible set of donors.)
    fit_unit <- function(u) {
      pool <- setdiff(units, c(u, treated))
      r <- mscmt(dat, u, pool, times.dep, times.pred, agg.fns,
                 seed = seed, verbose = FALSE)
      if (sum(r$w > 0) > max_donors) {
        top <- names(sort(r$w, decreasing = TRUE))[seq_len(max_donors)]
        r   <- mscmt(dat, u, top, times.dep, times.pred, agg.fns,
                     seed = seed, verbose = FALSE)
      }
      r
    }
    fits <- setNames(lapply(units, fit_unit), units)
  }
  res <- fits[[treated]]                             # the main (NY) result

  # Gaps (actual - synthetic) for every unit: one column per state, one row per year
  gaps <- sapply(units, function(u) as.numeric(fits[[u]]$combined[[outcome]][, "gaps"]))
  rownames(gaps) <- all_years
  pre_rows  <- as.character(pre_years)
  post_rows <- as.character(post_years)
  rmspe     <- function(rows) sqrt(colMeans(gaps[rows, , drop = FALSE]^2))

  # ---- 4. Report matching accuracy -----------------------------------------
  path <- data.frame(year    = all_years,
                     treated = as.numeric(res$combined[[outcome]][, "treated"]),
                     synth   = as.numeric(res$combined[[outcome]][, "synth"]),
                     gap     = gaps[, treated])
  pre  <- path[path$year %in% pre_years, ]
  post <- path[path$year %in% post_years, ]

  cat("\n==============================================================\n")
  cat("Synthetic control for", treated, "| outcome:", outcome, "\n")
  cat("Data:", basename(data_path), "\n")
  cat("Matching variables:", paste(match_vars, collapse = ", "),
      if (agg == "id") "(each pre-period year)" else
        paste0("(averages over ", paste(times.pred[1, !duplicated(times.pred[1, ])],
               times.pred[2, !duplicated(times.pred[1, ])], sep = "-", collapse = ", "), ")"),
      "\n")
  cat("Units:", if (is.null(index_base)) "raw levels" else
        paste0("counts indexed, ", index_base, " = 100; rates in own units"), "\n")
  if (!is.null(max_donors)) cat("At most", max_donors, "donors with nonzero weight\n")
  cat("==============================================================\n")

  cat("\nDonor weights (nonzero):\n")
  print(round(res$w[res$w > 0], 3))

  cat("\nPre-treatment fit (", pre_start, "-", last_pre, "):\n", sep = "")
  print(round(pre, 2), row.names = FALSE)
  cat("Pre-period RMSPE:", round(rmspe(pre_rows)[treated], 3), "\n")

  # For extra matching variables, show treated vs. synthetic values
  if (!identical(match_vars, outcome)) {
    cat("\nMatching variables, treated vs. synthetic:\n")
    print(round(res$predictor.table, 2))
  }

  # ---- 5. Report post-treatment results ------------------------------------
  # p-value for each post year from standardized gaps (Galiani & Quistorff
  # 2017): divide every state's gap by its own pre-period RMSPE, so a placebo
  # that never fit well counts for little, then take the share of states
  # (NY + placebos) whose standardized gap is at least as large as NY's (in
  # absolute value, for "two.sided"). No placebo is dropped, so no cutoff is
  # needed.
  std_gaps <- sweep(gaps, 2, pmax(rmspe(pre_rows), 1e-8), "/")  # guard against 0
  post$p_value <- sapply(post_rows, function(y) {
    g <- std_gaps[y, ]
    switch(alternative,
           two.sided = mean(abs(g) >= abs(g[treated])),
           greater   = mean(g >= g[treated]),
           less      = mean(g <= g[treated]))
  })

  cat("\nPost-treatment results (gap = treated - synthetic;",
      "p-values from standardized gaps):\n")
  print(round(post, 3), row.names = FALSE)
  cat("Average post-period gap:", round(mean(post$gap), 3), "\n")

  # Post/pre RMSPE ratio for every unit (same as MSCMT's ppratio()): a single
  # summary test across all post years. A large ratio for NY relative to the
  # placebos suggests a real effect; NY's rank / number of units is the p-value.
  ratios <- sort(rmspe(post_rows) / rmspe(pre_rows), decreasing = TRUE)
  rank   <- which(names(ratios) == treated)
  cat("\nPost/pre RMSPE ratios (all units, largest first):\n")
  print(round(ratios, 2))
  cat(treated, "ranks", rank, "of", length(ratios), "-> p =",
      round(rank / length(ratios), 3), "\n")
  cat("(With", length(units), "units, the smallest possible p-value is",
      round(1 / length(units), 3), ")\n")

  # ---- 6. Data for the facet-grid plots ------------------------------------
  # (a) NY vs. synthetic NY
  lines <- rbind(data.frame(year = all_years, value = path$treated, series = treated),
                 data.frame(year = all_years, value = path$synth,
                            series = paste("Synthetic", treated)))
  # (b) Placebo gaps for every state. good_fit marks the units whose pre-period
  # MSPE is within exclude_ratio x NY's (drawn darker in the figures).
  pre_mspe <- rmspe(pre_rows)^2
  keep     <- names(pre_mspe)[pre_mspe <= exclude_ratio * pre_mspe[treated]]
  placebo  <- data.frame(year     = all_years,
                         state    = rep(units, each = length(all_years)),
                         gap      = as.vector(gaps[, units]),
                         good_fit = rep(units %in% keep, each = length(all_years)))

  invisible(list(result = res, placebo = fits, weights = res$w,
                 post = post, rmspe_ratios = ratios,
                 lines = lines, placebo_gaps = placebo,
                 pre_rmspe_all = rmspe(pre_rows),   # pre-period fit of every state
                 placebo_kept = keep))              # units with a good pre-period fit
}


# ---- Run the analysis --------------------------------------------------------
# Two samples, each drawn as three facet grids (rows = outcomes, columns =
# specifications):
#   * 4-state sample (Howard): NY vs. DE, MD, NJ, PA. 16 models.
#   * National sample: NY vs. every state with complete data (states missing
#     an outcome in any year are dropped), excluding states the policy screen
#     flags as "exclude_initial" (a documented tuition-aid reform during the
#     study period). Outcomes are FTFT, Black FTFT and Hispanic FTFT as a
#     percent of all undergraduates (no indexing), each matched on its own
#     value in every pre-period year. Each synthetic control may use at most
#     5 donors: with many donors and only 7 pre-period years, an unrestricted
#     fit can match NY's pre-period path exactly, which makes the post/pre
#     RMSPE ratios and the placebo cutoff meaningless. 3 models.
#
# 4-state outcomes (facet rows): the count of full-time, first-time degree/
# certificate-seeking undergraduates (FTFT), indexed to 2016 = 100; and Black
# FTFT, Hispanic FTFT and all FTFT as a percent of all undergraduates (rates,
# so left in percent, not indexed). The race counts are FTFT counts, not total
# enrollment.
# 4-state specifications (facet columns, numbered (1)-(4) in the figures):
#   1. Outcome matched in each pre-period year (2010-2016).
#   2. The outcome, the unemployment rate, and the share of FTFT students with
#      a Pell grant, each matched in every pre-period year (3 x 7 = 21
#      predictors). The outcome years take all the predictor weight, so this
#      gives column 1's results exactly.
#   3. Outcome only, averaged over 2010-11, 2012-13, 2014-15 and 2016. For the
#      indexed count outcome, the 2016 window is dropped automatically (every
#      state is 100 that year).
#   4. Same as 1, but with Penn State (PSU) removed from PA's numbers, as a
#      robustness check.
outcomes <- c("Total FTFT"                          = "ftfirst_full_time_total",
              "Black FTFT share of\nundergrads (%)"    = "black_ftft_share_of_undergraduate_pct",
              "Hispanic FTFT share\nof undergrads (%)" = "hispanic_ftft_share_of_undergraduate_pct",
              "FTFT share of\nundergrads (%)"          = "ftft_share_of_undergraduate_pct")
covariates <- c("bls_unemployment_rate", "sfa_ftft_pell_grant_pct")
two_year   <- list(c(2010, 2011), c(2012, 2013), c(2014, 2015), c(2016, 2016))

howard_dir   <- file.path(script_dir, "Cleaned Data - Howard Sample", "Analysis")
national_dir <- file.path(script_dir, "Cleaned Data - National Sample - Refined", "Analysis")

specs_howard <- list(
  "(1) Outcome,\neach year" =
    list(extra = character(0), agg = "id",   windows = NULL,
         data = file.path(howard_dir, "state_panel_with_psu.csv")),
  "(2) Outcome, unemp.,\nPell, each year" =
    list(extra = covariates,   agg = "id",   windows = NULL,
         data = file.path(howard_dir, "state_panel_with_psu.csv")),
  "(3) Outcome, 2-year\naverages + 2016" =
    list(extra = character(0), agg = "mean", windows = two_year,
         data = file.path(howard_dir, "state_panel_with_psu.csv")),
  "(4) Outcome, each\nyear, excl. Penn State" =
    list(extra = character(0), agg = "id",   windows = NULL,
         data = file.path(howard_dir, "state_panel_without_psu.csv")))

outcomes_national <- c(
  "FTFT share of\nundergrads (%)"          = "ftft_share_of_undergraduate_pct",
  "Black FTFT share of\nundergrads (%)"    = "black_ftft_share_of_undergraduate_pct",
  "Hispanic FTFT share\nof undergrads (%)" = "hispanic_ftft_share_of_undergraduate_pct")
# Policy screen from the national refinement notebook: drop "exclude_initial" states
policy_screen <- read.csv(file.path(script_dir, "Cleaned Data - National Sample - Refined",
                                    "Diagnostics", "policy_screen.csv"))
screened_out  <- policy_screen$stabbr[policy_screen$initial_policy_status == "exclude_initial"]
specs_national <- list(
  "Outcome, each year" =
    list(extra = character(0), agg = "id", windows = NULL, exclude = screened_out,
         data = file.path(national_dir, "national_state_panel.csv")))

# Fit every outcome x specification and collect the data the figures need
fit_grid <- function(specs, outcomes, max_donors = NULL) {
  lines_all <- placebo_all <- weights_all <- fit_all <- ratio_all <- list()
  for (o in names(outcomes)) {
    for (m in names(specs)) {
      sp  <- specs[[m]]
      fit <- run_synth(outcome    = outcomes[[o]],
                       match_vars = c(outcomes[[o]], sp$extra),
                       agg        = sp$agg,
                       windows    = sp$windows,
                       data_path  = sp$data,
                       exclude_states = sp$exclude,
                       max_donors = max_donors)
      key <- paste(o, m)
      # Label each model's plot data so it lands in the right facet
      lines_all[[key]]   <- cbind(fit$lines,        outcome = o, matching = m)
      placebo_all[[key]] <- cbind(fit$placebo_gaps, outcome = o, matching = m)
      # Figure 1 label: NY's pre-period RMSPE (fit accuracy), then the donor
      # weights three per line, e.g. "Pre-RMSPE: 2.62\nPA 0.46, NJ 0.34, MD 0.11,\nDE 0.09"
      # (zero weights left out)
      w     <- sort(round(fit$weights, 2), decreasing = TRUE)
      w     <- w[w > 0]
      items <- paste(names(w), sprintf("%.2f", w))
      rows  <- split(items, ceiling(seq_along(items) / 3))
      # tau: NY's average gap (actual - synthetic) over the post years 2017-2019,
      # printed in the bottom-right corner of the NY vs. synthetic NY panels
      weights_all[[key]] <- data.frame(
        label = paste0("Pre-RMSPE: ", sprintf("%.2f", fit$pre_rmspe_all[["NY"]]), "\n",
                       paste(sapply(rows, paste, collapse = ", "), collapse = ",\n")),
        tau   = mean(fit$post$gap),
        tau_label = sprintf("\u03c4 = %.2f", mean(fit$post$gap)),
        outcome = o, matching = m)
      # Figure 2 label. Few states: every state's pre-period RMSPE, e.g.
      # "NY 0.90, DE 1.23, ...", over two lines, good fits in bold (plotmath,
      # so geom_label can mix bold and plain text). Many states: NY's RMSPE and
      # how many placebos have a good fit.
      r <- fit$pre_rmspe_all
      if (length(r) <= 6) {
        items <- paste0('"', names(r), " ", sprintf("%.2f", r), '"')
        items <- ifelse(names(r) %in% fit$placebo_kept, paste0("bold(", items, ")"), items)
        first <- seq_len(min(3, length(items)))
        line1 <- paste0(paste(items[first], collapse = '*", "*'),
                        if (length(items) > 3) '*","' else "")
        line2 <- if (length(items) > 3) paste(items[-first], collapse = '*", "*') else '""'
      } else {
        line1 <- sprintf('"Pre-RMSPE: NY %.2f"', r[["NY"]])
        line2 <- sprintf('"Good fit: %d of %d placebos"',
                         length(fit$placebo_kept) - 1, length(r) - 1)
      }
      fit_all[[key]] <- data.frame(line1 = line1, line2 = line2, outcome = o, matching = m)
      # Post/pre RMSPE ratio of every state, largest first (rank 1 = largest),
      # with a label giving NY's rank and the ranking p-value
      ny <- which(names(fit$rmspe_ratios) == "NY")
      n  <- length(fit$rmspe_ratios)
      ratio_all[[key]] <- data.frame(
        state = names(fit$rmspe_ratios), ratio = as.numeric(fit$rmspe_ratios),
        rank = seq_len(n), outcome = o, matching = m,
        label = paste0("NY: rank ", ny, "/", n, ", p = ", sprintf("%.2f", ny / n)))
    }
  }
  # Stack each piece and keep the facets in the order listed above
  lapply(list(lines = lines_all, placebo = placebo_all, weights = weights_all,
              fit = fit_all, ratio = ratio_all), function(x) {
    x <- do.call(rbind, x)
    x$outcome  <- factor(x$outcome,  levels = names(outcomes))
    x$matching <- factor(x$matching, levels = names(specs))
    x
  })
}

# ---- Figures ----------------------------------------------------------------
# Each facet grid is saved as its own 300-dpi PNG in figures/, for
# \includegraphics in LaTeX. Figures have no titles; titles and notes belong
# in the LaTeX caption. They are sized to sit in the main text: as wide as
# the text block and shorter than wide (6.5 x 5 in),
# so include them at width=\textwidth to keep the font sizes as designed.
#
# The plots use numeric years with plain ggplot. (MSCMT's own ggplot method
# converts years to calendar dates, which misplaces a vertical treatment line
# and pads the axis with years that have no data.)
fig_dir <- file.path(script_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)
# Saved with the ragg package's PNG device, which renders text the same way on
# every system (install.packages("ragg") if it's missing).
save_fig <- function(plot, file, width = 6.5, height = 5) {
  path <- file.path(fig_dir, file)
  unlink(path)                      # so a failed save can't leave an old figure
  ggsave(path, plot, width = width, height = height, units = "in", dpi = 300,
         device = ragg::agg_png)
  if (!file.exists(path)) stop("Could not save ", path)
  message("Saved ", file.path("figures", file))
}

# Shared style: black-and-white theme, no minor grid lines, plain facet strips,
# legend below the panels, and year ticks every three years.
theme_paper <- theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = "grey60"),
        strip.text       = element_text(size = 7.5),
        axis.text        = element_text(size = 7),
        legend.position  = "bottom",
        legend.title     = element_blank(),
        legend.key.width = unit(1.6, "lines"),
        legend.margin    = margin(0, 0, 0, 0),     # keep the legend compact
        legend.box.spacing = unit(2, "pt"),
        panel.spacing.x  = unit(0.9, "lines"))   # keep end-year labels apart
year_axis  <- scale_x_continuous(breaks = c(2010, 2013, 2016, 2019),
                                 minor_breaks = NULL)
# Corner labels: white background so grid and treatment lines don't run
# through the text; anchored at a fixed x (just inside 2010) so multi-line
# labels line up on the left.
corner_label <- function(data, label, vjust, parse = FALSE)
  geom_label(data = data, aes(x = 2009.7, y = Inf, label = .data[[label]]),
             inherit.aes = FALSE, parse = parse, hjust = 0, vjust = vjust,
             size = 2, lineheight = 0.85, fill = "white", border.colour = "white",
             label.padding = unit(0.1, "lines"))
# Bottom-right label (tau), same style as the corner labels
tau_label <- function(data)
  geom_label(data = data, aes(x = Inf, y = -Inf, label = tau_label),
             inherit.aes = FALSE, hjust = 1.05, vjust = -0.25,
             size = 2.2, fill = "white", border.colour = "white",
             label.padding = unit(0.1, "lines"))
treat_line <- geom_vline(xintercept = 2016.5, linetype = "dotted",  # treatment
                         colour = "grey30")                           # starts 2017

# Poorly fitting placebos are drawn lighter and must not stretch the y-axis.
# Each row's y-range comes from NY and the well-fitting placebos only. The
# light lines are redrawn at fine steps and blanked outside that range, so they
# run off the panel edge instead of widening it. p is fit_grid()'s placebo data.
clip_light <- function(p) {
  strong <- p[p$state == "NY" | p$good_fit, ]
  row_lo <- tapply(strong$gap, strong$outcome, min)
  row_hi <- tapply(strong$gap, strong$outcome, max)
  light  <- p[p$state != "NY" & !p$good_fit, ]
  if (nrow(light) == 0)
    return(data.frame(year = numeric(0), gap = numeric(0), state = character(0),
                      outcome = p$outcome[0], matching = p$matching[0]))
  do.call(rbind, lapply(
    split(light, list(light$outcome, light$matching, light$state), drop = TRUE),
    function(d) {
      fine <- approx(d$year, d$gap, n = 20 * (nrow(d) - 1) + 1)   # 20 steps per year
      out  <- data.frame(year = fine$x, gap = fine$y, state = d$state[1],
                         outcome = d$outcome[1], matching = d$matching[1])
      o <- as.character(d$outcome[1])
      out$gap[out$gap < row_lo[o] | out$gap > row_hi[o]] <- NA     # outside the row's range
      out
    }))
}

# Draw and save the three figures for one sample; file names end in suffix.
# ylab1 / ylab2 are the y-axis titles of figures 1 and 2.
draw_grid <- function(g, suffix = "",
                      ylab1 = "Top row: index (2016 = 100); other rows: percent",
                      ylab2 = "Actual minus synthetic (top row: index points; others: pct. points)",
                      width = 6.5, height = 5) {
  # Figure 1: NY vs. synthetic NY. NY is a solid black line, synthetic NY a
  # dashed grey line (readable in black and white). Each panel's top-left
  # corner gives NY's pre-period RMSPE (how closely synthetic NY tracks NY in
  # 2010-2016) and the donor weights; the bottom-right corner gives tau, NY's
  # average gap over 2017-2019.
  fig1 <- ggplot(g$lines, aes(year, value, linetype = series, colour = series)) +
    treat_line +
    geom_line(linewidth = 0.6) +
    corner_label(g$weights, "label", vjust = 1.15) +
    tau_label(g$weights) +
    scale_colour_manual(values = c("NY" = "black", "Synthetic NY" = "grey45"),
                        labels = c("New York", "Synthetic New York")) +
    scale_linetype_manual(values = c("NY" = "solid", "Synthetic NY" = "dashed"),
                          labels = c("New York", "Synthetic New York")) +
    scale_y_continuous(expand = expansion(mult = c(0.25, 0.75))) +  # room for labels
    year_axis +
    facet_grid(outcome ~ matching, scales = "free_y") +
    labs(x = NULL, y = ylab1) +
    theme_paper
  save_fig(fig1, paste0("synth_vs_ny", suffix, ".png"), width, height)

  p     <- g$placebo
  light <- clip_light(p)

  # Figure 2: placebo gaps. NY in black; placebo states in grey, lighter when
  # their pre-period fit is poor (pre-period MSPE > exclude_ratio x NY's). The
  # top-left corner gives the pre-period RMSPEs (see fit_grid()).
  good_label  <- "Placebo, good pre-period fit"
  poor_label  <- "Placebo, poor pre-period fit"
  light$group <- poor_label
  fig2 <- ggplot(p, aes(year, gap, group = state)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    treat_line +
    geom_line(data = light, aes(colour = group, linewidth = group), na.rm = TRUE) +
    geom_line(data = transform(p[p$state != "NY" & p$good_fit, ], group = good_label),
              aes(colour = group, linewidth = group)) +
    geom_line(data = transform(p[p$state == "NY", ], group = "New York"),
              aes(colour = group, linewidth = group)) +
    corner_label(g$fit, "line1", vjust = 1.15, parse = TRUE) +
    corner_label(g$fit, "line2", vjust = 2.25, parse = TRUE) +
    scale_colour_manual(values = setNames(c("black", "grey55", "grey82"),
                                          c("New York", good_label, poor_label)),
                        breaks = c("New York", good_label, poor_label)) +
    scale_linewidth_manual(values = setNames(c(0.7, 0.4, 0.4),
                                             c("New York", good_label, poor_label)),
                           breaks = c("New York", good_label, poor_label)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.6))) +   # room for labels
    year_axis +
    facet_grid(outcome ~ matching, scales = "free_y") +
    labs(x = NULL, y = ylab2) +
    theme_paper
  save_fig(fig2, paste0("placebo_gaps", suffix, ".png"), width, height)

  # Figure 3: post/pre RMSPE ratio ranking. For each model, every state's
  # ratio of post-period to pre-period RMSPE, sorted from largest (rank 1) to
  # smallest, with NY in black. NY's rank / number of states is the ranking
  # p-value. With many states only NY's bar is labelled.
  r    <- g$ratio
  few  <- max(r$rank) <= 6
  fig3 <- ggplot(r, aes(rank, ratio, fill = state == "NY")) +
    geom_col(width = if (few) 0.7 else 0.8) +
    geom_text(data = if (few) r else r[r$state == "NY", ],
              aes(label = state), vjust = -0.4, size = 2) +
    geom_text(data = r[r$state == "NY", ],
              aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1.05, vjust = 1.4, size = 2) +
    scale_fill_manual(values = c("TRUE" = "black", "FALSE" = "grey65"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.4))) +  # room for labels
    scale_x_continuous(breaks = if (few) 1:10 else waiver()) +
    facet_grid(outcome ~ matching, scales = "free_y") +
    labs(x = "Rank (1 = largest ratio)", y = "Post/pre-period RMSPE ratio") +
    theme_paper +
    theme(panel.grid.major.x = element_blank())
  save_fig(fig3, paste0("rmspe_ratio_rank", suffix, ".png"), width, height)
}

# Combined figure for a sample with one specification (the national sample):
# rows = outcomes; columns = (a) NY vs. synthetic NY, (b) placebo gaps, (c)
# post/pre RMSPE ratio ranking. The figure has one legend, drawn from panel
# (b), which carries an empty "Synthetic New York" layer so all four keys show.
draw_combined <- function(g, file, width = 6.5, height = 5) {
  keys <- c("New York", "Synthetic New York",
            "Placebo, good pre-period fit", "Placebo, poor pre-period fit")
  line_scales <- list(
    scale_colour_manual(values = setNames(c("black", "grey45", "grey55", "grey82"), keys),
                        limits = keys, name = NULL),
    scale_linetype_manual(values = setNames(c("solid", "dashed", "solid", "solid"), keys),
                          limits = keys, name = NULL),
    # the same guide for colour and line type, so they merge into one legend
    guides(colour   = guide_legend(override.aes = list(linewidth = c(0.7, 0.6, 0.4, 0.4))),
           linetype = guide_legend(override.aes = list(linewidth = c(0.7, 0.6, 0.4, 0.4)))))
  rows      <- facet_grid(outcome ~ ., scales = "free_y")
  no_strip  <- theme(strip.text.y = element_blank(), strip.background.y = element_blank())
  title_fmt <- theme(plot.title = element_text(size = 8, hjust = 0.5))

  # (a) NY vs. synthetic NY, with pre-period RMSPE, donor weights and tau
  lines <- g$lines
  lines$key <- ifelse(lines$series == "NY", keys[1], keys[2])
  pa <- ggplot(lines, aes(year, value, colour = key, linetype = key)) +
    treat_line +
    geom_line(linewidth = 0.6) +
    corner_label(g$weights, "label", vjust = 1.15) +
    tau_label(g$weights) +
    line_scales + guides(colour = "none", linetype = "none") +     # legend is in (b)
    scale_y_continuous(expand = expansion(mult = c(0.25, 0.75))) +  # room for labels
    year_axis + rows +
    labs(title = "(a) New York and synthetic New York", x = NULL,
         y = "Percent of all undergraduates") +
    theme_paper + no_strip + title_fmt

  # (b) Placebo gaps: NY, well-fitting placebos, and (lighter, clipped) poorly
  # fitting placebos, with pre-period RMSPE and the number of good fits
  p     <- g$placebo
  light <- clip_light(p)
  light$key <- rep(keys[4], nrow(light))
  good  <- p[p$state != "NY" & p$good_fit, ]
  good$key  <- rep(keys[3], nrow(good))
  ny    <- p[p$state == "NY", ]
  ny$key    <- keys[1]
  pb <- ggplot(mapping = aes(year, gap, group = state, colour = key, linetype = key)) +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    treat_line +
    geom_line(data = light, linewidth = 0.4, na.rm = TRUE) +
    geom_line(data = good,  linewidth = 0.4) +
    geom_line(data = ny,    linewidth = 0.7) +
    geom_line(data = data.frame(year = NA_real_, gap = NA_real_, state = "",
                                key = keys[2]),
              linewidth = 0.6, na.rm = TRUE) +   # empty: only adds the legend key
    corner_label(g$fit, "line1", vjust = 1.15, parse = TRUE) +
    corner_label(g$fit, "line2", vjust = 2.25, parse = TRUE) +
    line_scales +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.6))) +   # room for labels
    year_axis + rows +
    labs(title = "(b) Placebo gaps", x = NULL,
         y = "Actual minus synthetic (pct. points)") +
    theme_paper + no_strip + title_fmt

  # (c) Post/pre RMSPE ratio ranking, NY in black, with NY's rank and p-value
  r  <- g$ratio
  pc <- ggplot(r, aes(rank, ratio, fill = state == "NY")) +
    geom_col(width = 0.8) +
    geom_text(data = r[r$state == "NY", ], aes(label = state), vjust = -0.4, size = 2) +
    geom_text(data = r[r$state == "NY", ], aes(x = Inf, y = Inf, label = label),
              inherit.aes = FALSE, hjust = 1.05, vjust = 1.4, size = 2) +
    scale_fill_manual(values = c("TRUE" = "black", "FALSE" = "grey65"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.4))) +  # room for labels
    rows +
    labs(title = "(c) Post/pre RMSPE ratio", x = "Rank (1 = largest ratio)",
         y = "Post/pre-period RMSPE ratio") +
    theme_paper + title_fmt +
    theme(panel.grid.major.x = element_blank())

  fig <- (pa | pb | pc) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  save_fig(fig, file, width, height)
}

howard   <- fit_grid(specs_howard, outcomes)
draw_grid(howard)
national <- fit_grid(specs_national, outcomes_national, max_donors = 5)
draw_combined(national, "national_combined.png")

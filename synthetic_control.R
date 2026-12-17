# Synthetic Control: Excelsior Scholarship (NY) vs. neighboring states
#
# Based on the BEPP 280 Class 19 demo, which uses the MSCMT package:
# https://cran.r-project.org/web/packages/MSCMT/vignettes/WorkingWithMSCMT.html
#
# Usage: run this whole file (e.g. Source in RStudio). It defines run_synth(),
# runs six model specifications at the bottom, and draws them as two facet grids. The data file is found relative to this
# script's folder, so the working directory doesn't matter.
#
# Design choices:
#   * Treated unit is NY. Donor pool is every other state in the file
#     (DE, MD, NJ, PA, plus DC when exclude_dc = FALSE).
#   * Treatment year is 2017, when Excelsior started (first cohort: fall 2017).
#     Pre-period ends in 2016; post years are 2017-2019.
#   * The pre-period starts at pre_start (2010) or at the first year from which
#     NY has data for every variable in the model, whichever is later. For
#     FTFT enrollment that is 2012, since NY's 2010-2011 values are missing.
#   * Count variables are indexed to their own 2016 value (= 100). Rates
#     (names ending in _rate or _pct) are left in their own units.
#     NY is far larger than any donor state, and a synthetic control is a
#     weighted average of donors (weights >= 0 that sum to 1), so it cannot
#     match NY's raw levels. Indexing compares trends instead.
#     Set index_base = NULL to use raw levels.
#   * By default each matching variable is matched year by year over the
#     pre-period (agg = "id"). Set agg = "mean" to match pre-period averages
#     instead. Use "mean" when adding covariates: if the outcome is matched in
#     every pre-period year, it takes all the predictor weight and covariates
#     like unemployment get none.

library(MSCMT)
library(ggplot2)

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
                      treat_year = 2017,              # first treated year
                      pre_start  = 2010,              # first pre-treatment year
                      post_years = treat_year:2019,
                      index_base = treat_year - 1,    # 2016 = 100; NULL = raw levels
                      index_rates = character(0),     # rate variables to index anyway
                      exclude_ratio = 5,              # drop placebos with pre-MSPE > 5x NY's
                      agg = "id",                     # "id" = each year; "mean" = average
                      windows = NULL,                 # list of c(start, end) periods to
                                                      # average over; NULL = whole pre-period
                      alternative = "two.sided",      # or "greater" / "less"
                      seed = 1,
                      plots = TRUE) {

  vars     <- unique(c(outcome, match_vars))
  last_pre <- treat_year - 1                         # last pre-treatment year (2016)

  # ---- 1. Load and prepare the data ----------------------------------------
  if (!file.exists(data_path)) {
    stop("Data file not found: ", data_path,
         "\nSet the working directory to the repository's main folder, ",
         "or pass data_path = \"<full path to the csv>\".")
  }
  df <- read.csv(data_path)[, c("stabbr", "year", vars)]

  # Optionally drop DC (a single institution, so a noisy donor)
  if (exclude_dc) df <- df[df$stabbr != "DC", ]

  # Index count variables to 100 in the base year, separately for each state:
  # attach each state's base-year values as extra columns, then divide.
  # Rates (names ending in _rate or _pct) are left as they are, unless listed
  # in index_rates.
  index_vars <- vars[!grepl("_rate$|_pct$", vars) | vars %in% index_rates]
  if (!is.null(index_base) && length(index_vars) > 0) {
    base <- df[df$year == index_base, c("stabbr", index_vars)]
    df   <- merge(df, base, by = "stabbr", suffixes = c("", ".base"))
    for (v in index_vars) df[[v]] <- 100 * df[[v]] / df[[paste0(v, ".base")]]
  }
  df <- df[df$year >= pre_start & df$year <= max(post_years), c("stabbr", "year", vars)]
  df$row_ok <- rowSums(!is.finite(as.matrix(df[, vars]))) == 0  # FALSE if missing

  # Start the pre-period after the last year the treated unit has missing data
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
  # (or, after indexing, infinite) value in the years we use.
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
  # 2016 average when counts are indexed to 2016 = 100). They carry no
  # information and make MSCMT's solver fail.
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
  # placebo = TRUE fits the model for NY *and* for each donor as if it were
  # treated, so one call gives both the main result and the placebos.
  res_placebo <- mscmt(dat, treated, donors, times.dep, times.pred, agg.fns,
                       seed = seed, placebo = TRUE, verbose = FALSE)
  res <- res_placebo[[treated]]                      # the main (NY) result

  # Gaps (actual - synthetic) for every unit: one column per state, one row per year
  gaps <- sapply(units, function(u) as.numeric(res_placebo[[u]]$combined[[outcome]][, "gaps"]))
  rownames(gaps) <- all_years
  pre_rows  <- as.character(pre_years)
  post_rows <- as.character(post_years)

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
  cat("==============================================================\n")

  cat("\nDonor weights:\n")
  print(round(res$w, 3))

  cat("\nPre-treatment fit (", pre_start, "-", last_pre, "):\n", sep = "")
  print(round(pre, 2), row.names = FALSE)
  pre_rmspe <- sqrt(mean(pre$gap^2))
  cat("Pre-period RMSPE:", round(pre_rmspe, 3), "\n")

  # For extra matching variables, show treated vs. synthetic values
  if (!identical(match_vars, outcome)) {
    cat("\nMatching variables, treated vs. synthetic:\n")
    print(round(res$predictor.table, 2))
  }

  # ---- 5. Report post-treatment results ------------------------------------
  # p-value for each post year: the share of units (NY + placebos) whose gap
  # is at least as extreme as NY's. Placebos with poor pre-period fit
  # (MSPE more than exclude_ratio times NY's) are left out.
  pvals <- pvalue(res_placebo, exclude.ratio = exclude_ratio,
                  ratio.type = "mspe", alternative = alternative)
  post$p_value <- as.numeric(pvals)[match(post_years, time(pvals))]

  cat("\nPost-treatment results (gap = treated - synthetic):\n")
  print(round(post, 3), row.names = FALSE)
  cat("Average post-period gap:", round(mean(post$gap), 3), "\n")

  # Post/pre RMSPE ratio for every unit: a single summary test across all
  # post years. A large ratio for NY relative to the placebos suggests a real effect.
  rmspe  <- function(rows) sqrt(colMeans(gaps[rows, , drop = FALSE]^2))
  ratios <- sort(rmspe(post_rows) / rmspe(pre_rows), decreasing = TRUE)
  rank   <- which(names(ratios) == treated)
  cat("\nPost/pre RMSPE ratios (all units, largest first):\n")
  print(round(ratios, 2))
  cat(treated, "ranks", rank, "of", length(ratios), "-> p =",
      round(rank / length(ratios), 3), "\n")
  cat("(With", length(units), "units, the smallest possible p-value is",
      round(1 / length(units), 3), ")\n")

  # ---- 6. Plots ------------------------------------------------------------
  # Drawn with plain ggplot and numeric years. (MSCMT's own plot method
  # converts years to calendar dates, which misplaces a vertical treatment line
  # and pads the axis with years that have no data.)

  # Plot data (also returned, so several models can be combined in a facet grid)
  # (a) NY vs. synthetic NY
  lines <- rbind(data.frame(year = all_years, value = path$treated, series = treated),
                 data.frame(year = all_years, value = path$synth,
                            series = paste("Synthetic", treated)))
  # (b) Placebo gaps for every state. good_fit marks placebos whose pre-period
  # MSPE is within exclude_ratio x NY's; the rest are drawn lighter, not dropped.
  pre_mspe <- rmspe(pre_rows)^2
  keep     <- names(pre_mspe)[pre_mspe <= exclude_ratio * pre_mspe[treated]]
  placebo  <- data.frame(year     = all_years,
                         state    = rep(units, each = length(all_years)),
                         gap      = as.vector(gaps[, units]),
                         good_fit = rep(units %in% keep, each = length(all_years)))

  if (plots) {
    print(ggplot(lines, aes(year, value, colour = series)) +
            geom_line(linewidth = 1) +
            geom_vline(xintercept = treat_year - 0.5, linetype = "dashed") +
            scale_x_continuous(breaks = all_years) +
            labs(title = paste(treated, "vs. synthetic", treated),
                 x = "Year", y = outcome, colour = NULL))

    print(ggplot(placebo, aes(year, gap, group = state)) +
            geom_hline(yintercept = 0) +
            geom_line(data = placebo[placebo$state != treated & !placebo$good_fit, ],
                      colour = "grey85") +                     # poor pre-period fit
            geom_line(data = placebo[placebo$state != treated & placebo$good_fit, ],
                      colour = "grey55") +                     # good pre-period fit
            geom_line(data = placebo[placebo$state == treated, ], linewidth = 1.2) +
            geom_vline(xintercept = treat_year - 0.5, linetype = "dashed") +
            scale_x_continuous(breaks = all_years) +
            labs(title = paste0("Gaps: ", treated, " (black) vs. placebos (grey)"),
                 subtitle = paste0("Lighter lines: placebos with pre-period MSPE > ",
                                   exclude_ratio, "x ", treated, "'s"),
                 x = "Year", y = paste("Gap in", outcome)))
  }

  # Return everything so it can be explored further
  invisible(list(result = res, placebo = res_placebo, weights = res$w,
                 pre_fit = pre, pre_rmspe = pre_rmspe, post = post,
                 gaps = gaps, rmspe_ratios = ratios,
                 lines = lines, placebo_gaps = placebo,
                 pre_rmspe_all = rmspe(pre_rows),   # pre-period fit of every state
                 placebo_kept = keep))              # states shown in the placebo plot
}


# ---- Run the analysis: 4 outcomes x 4 specifications = 16 models -------------
# Outcomes (facet rows): counts of full-time, first-time degree/certificate-
# seeking undergraduates (FTFT) in total, Black and Hispanic (the race counts
# are FTFT counts, not total enrollment), indexed to 2016 = 100; and FTFT as a
# percent of all undergraduates (a rate, so left in percent, not indexed).
# The four specifications (facet columns):
#   1. Outcome matched in each pre-period year (2010-2016).
#   2. Pre-period averages of the outcome, the unemployment rate, and the share
#      of FTFT students with a Pell grant.
#   3. Outcome only, averaged over 2010-11, 2012-13, 2014-15 and 2016.
#   4. Same as 1, but using the state panel without Penn State (PSU), as a
#      robustness check. Only PA's numbers differ between the two files.
outcomes <- c("Total FTFT"    = "ftfirst_full_time_total",
              "Black FTFT"    = "race_black_or_african_american_total",
              "Hispanic FTFT" = "race_hispanic_total",
              "FTFT % of undergrads" = "ftft_share_of_undergraduate_pct")
covariates <- c("bls_unemployment_rate", "sfa_ftft_pell_grant_pct")
# Extra predictors tied to how Excelsior works, which NY can be matched on
# (its values lie within the donor states' range). Not used for now; add
# c(covariates, more_covariates) as a spec's extra to use them.
more_covariates <- c("ug_full_time_pct", "sfa_ftft_grant_pct", "sfa_ftft_student_loan_pct",
                     "race_black_or_african_american_pct", "race_hispanic_pct")
data_dir   <- file.path(script_dir, "Cleaned Data - Howard Sample", "Analysis")
with_psu    <- file.path(data_dir, "state_panel_with_psu.csv")
without_psu <- file.path(data_dir, "state_panel_without_psu.csv")

specs <- list(
  "Outcome, each year" =
    list(extra = character(0), agg = "id",   windows = NULL, data = with_psu),
  "Means: outcome +\nunemployment + Pell" =
    list(extra = covariates,   agg = "mean", windows = NULL, data = with_psu),
  "Outcome, 2-year averages\n+ 2016" =
    list(extra = character(0), agg = "mean",
         windows = list(c(2010, 2011), c(2012, 2013), c(2014, 2015), c(2016, 2016)),
         data = with_psu),
  "Outcome, each year,\nwithout PSU" =
    list(extra = character(0), agg = "id",   windows = NULL, data = without_psu))

lines_all   <- list()
placebo_all <- list()
weights_all <- list()
fit_all     <- list()
ratio_all   <- list()
for (o in names(outcomes)) {
  for (m in names(specs)) {
    sp  <- specs[[m]]
    fit <- run_synth(outcome    = outcomes[[o]],
                     match_vars = c(outcomes[[o]], sp$extra),
                     agg        = sp$agg,
                     windows    = sp$windows,
                     data_path  = sp$data,
                     plots      = FALSE)
    # Label each model's plot data so it lands in the right facet
    lines_all[[paste(o, m)]]   <- cbind(fit$lines,        outcome = o, matching = m)
    placebo_all[[paste(o, m)]] <- cbind(fit$placebo_gaps, outcome = o, matching = m)
    # Donor weights as a text label, e.g. "NJ 0.87, DE 0.13" (zero weights left out)
    w <- sort(round(fit$weights, 2), decreasing = TRUE)
    w <- w[w > 0]
    weights_all[[paste(o, m)]] <- data.frame(
      label = paste0("Weights: ", paste(names(w), sprintf("%.2f", w), collapse = ", ")),
      outcome = o, matching = m)
    # Pre-period fit (RMSPE) of NY and each placebo state, e.g. "NY 0.90, DE 1.23".
    # States kept in the placebo plot are bold. Written as a plotmath expression
    # (bold("...")) so geom_text can mix bold and plain text in one label.
    r     <- fit$pre_rmspe_all
    items <- paste0('"', names(r), " ", sprintf("%.2f", r), '"')
    items <- ifelse(names(r) %in% fit$placebo_kept, paste0("bold(", items, ")"), items)
    fit_all[[paste(o, m)]] <- data.frame(
      label = paste0('"Pre-fit: "*', paste(items, collapse = '*", "*')),
      outcome = o, matching = m)
    # Post/pre RMSPE ratio of every state, largest first (rank 1 = largest)
    ratio_all[[paste(o, m)]] <- data.frame(
      state = names(fit$rmspe_ratios), ratio = as.numeric(fit$rmspe_ratios),
      rank = seq_along(fit$rmspe_ratios), outcome = o, matching = m)
  }
}
lines_all   <- do.call(rbind, lines_all)
placebo_all <- do.call(rbind, placebo_all)
weights_all <- do.call(rbind, weights_all)
fit_all     <- do.call(rbind, fit_all)
ratio_all   <- do.call(rbind, ratio_all)

# Keep the facets in the order listed above
for (d in c("lines_all", "placebo_all", "weights_all", "fit_all", "ratio_all")) {
  x <- get(d)
  x$outcome  <- factor(x$outcome,  levels = names(outcomes))
  x$matching <- factor(x$matching, levels = names(specs))
  assign(d, x)
}

# Facet grid 1: NY vs. synthetic NY (rows = outcome, columns = matching set),
# with each model's donor weights printed in the top-left corner of its panel
print(ggplot(lines_all, aes(year, value, colour = series)) +
        geom_line(linewidth = 0.9) +
        geom_text(data = weights_all, aes(x = -Inf, y = Inf, label = label),
                  inherit.aes = FALSE, hjust = -0.03, vjust = 1.5, size = 3) +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +  # room for label
        geom_vline(xintercept = 2016.5, linetype = "dashed") +  # treatment starts 2017
        facet_grid(outcome ~ matching, scales = "free_y") +
        scale_x_continuous(breaks = 2010:2019) +
        labs(title = "NY vs. synthetic NY",
             x = "Year", y = "Index (2016 = 100); bottom row: percent", colour = NULL) +
        theme(legend.position = "bottom"))

# Poorly fitting placebos are drawn lighter and must not stretch the y-axis.
# Each row's y-range comes from NY and the well-fitting placebos only. The light
# lines are redrawn at fine steps and blanked outside that range, so they run
# off the panel edge instead of widening it.
strong <- placebo_all[placebo_all$state == "NY" | placebo_all$good_fit, ]
row_lo <- tapply(strong$gap, strong$outcome, min)
row_hi <- tapply(strong$gap, strong$outcome, max)
light  <- placebo_all[placebo_all$state != "NY" & !placebo_all$good_fit, ]
light  <- do.call(rbind, lapply(
  split(light, list(light$outcome, light$matching, light$state), drop = TRUE),
  function(d) {
    fine <- approx(d$year, d$gap, n = 20 * (nrow(d) - 1) + 1)   # 20 steps per year
    out  <- data.frame(year = fine$x, gap = fine$y, state = d$state[1],
                       outcome = d$outcome[1], matching = d$matching[1])
    o <- as.character(d$outcome[1])
    out$gap[out$gap < row_lo[o] | out$gap > row_hi[o]] <- NA     # outside the row's range
    out
  }))

# Facet grid 2: placebo gaps (NY in black, placebo states in grey; poorly
# fitting placebos lighter), with every state's pre-period fit printed in the
# top-left corner (bold = good pre-period fit)
print(ggplot(placebo_all, aes(year, gap, group = state)) +
        geom_hline(yintercept = 0) +
        geom_text(data = fit_all, aes(x = -Inf, y = Inf, label = label),
                  inherit.aes = FALSE, parse = TRUE,
                  hjust = -0.03, vjust = 1.5, size = 3) +
        scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +  # room for label
        geom_line(data = light, colour = "grey85", na.rm = TRUE) +  # poor pre-period fit
        geom_line(data = placebo_all[placebo_all$state != "NY" & placebo_all$good_fit, ],
                  colour = "grey55") +                         # good pre-period fit
        geom_line(data = placebo_all[placebo_all$state == "NY", ], linewidth = 1) +
        geom_vline(xintercept = 2016.5, linetype = "dashed") +  # treatment starts 2017
        facet_grid(outcome ~ matching, scales = "free_y") +
        scale_x_continuous(breaks = 2010:2019) +
        labs(title = "Placebo gaps: NY (black) vs. donor states (grey)",
             subtitle = paste("Pre-fit = pre-period RMSPE (2010-2016). Bold = good fit",
                              "(pre-period MSPE within",
                              formals(run_synth)$exclude_ratio,     # current default
                              "x NY's); lighter lines = poorer fit, cut off at the",
                              "y-range of the others."),
             x = "Year", y = "Gap: actual - synthetic (index points; bottom row: pct. points)"))

# Facet grid 3: post/pre RMSPE ratio ranking. For each model, every state's
# ratio of post-period to pre-period RMSPE, sorted from largest (rank 1) to
# smallest. NY in black. NY's rank / number of states is the ranking p-value.
ny_rank <- ratio_all[ratio_all$state == "NY", ]
ny_rank$label <- paste0("NY rank ", ny_rank$rank, " of ",
                        tapply(ratio_all$rank, paste(ratio_all$outcome, ratio_all$matching),
                               max)[paste(ny_rank$outcome, ny_rank$matching)],
                        ", p = ", round(ny_rank$rank /
                        tapply(ratio_all$rank, paste(ratio_all$outcome, ratio_all$matching),
                               max)[paste(ny_rank$outcome, ny_rank$matching)], 2))
print(ggplot(ratio_all, aes(rank, ratio, fill = state == "NY")) +
        geom_col(width = 0.7) +
        geom_text(aes(label = state), vjust = -0.4, size = 2.8) +
        geom_text(data = ny_rank, aes(x = Inf, y = Inf, label = label),
                  inherit.aes = FALSE, hjust = 1.05, vjust = 1.5, size = 3) +
        scale_fill_manual(values = c("TRUE" = "black", "FALSE" = "grey60"), guide = "none") +
        scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +  # room for labels
        scale_x_continuous(breaks = 1:10) +
        facet_grid(outcome ~ matching, scales = "free_y") +
        labs(title = "Post/pre RMSPE ratio ranking: NY (black) vs. placebo states (grey)",
             subtitle = paste("Ratio of post-period (2017-2019) to pre-period (2010-2016) RMSPE;",
                              "all states included, ranked largest first."),
             x = "Rank (1 = largest ratio)", y = "Post/pre RMSPE ratio"))

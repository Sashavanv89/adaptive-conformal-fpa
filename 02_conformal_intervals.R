# ==============================================================================
# 02_conformal_intervals.R
# Constructs strictly causal prediction intervals at 80% (alpha = 0.20) and
# 90% (alpha = 0.10) nominal coverage across horizons h = 1, 3, 6, 12:
#   1. Parametric_ETS    : Baseline log-damped ETS intervals from Script 1
#   2. Rolling_Conformal : Fixed-window (W = 24) relative residual quantile
#   3. ACI_g0.01         : Adaptive Conformal Inference (gamma = 0.01)
#   4. ACI_g0.05         : Adaptive Conformal Inference (gamma = 0.05)
#   5. ACI_g0.10         : Adaptive Conformal Inference (gamma = 0.10)
#
# Nonconformity Score (Strictly Distribution-Free, Scale-Free):
#   s_i = |actual_i - point_fc_i| / point_fc_i
#   -> avoids double-counting baseline ETS variance inflation during shocks.
#
# Strict Causal Multi-Horizon Rule:
#   At forecast origin t (predicting target t + h), ONLY past forecasts with
#   target_month <= t are observable for both the calibration residual window
#   and the online ACI miscoverage feedback update (err_j).
#
# Outputs:
#   - data/conformal_intervals.rds  (full panel with intervals, alpha_t, Winkler)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(tsibble)
  library(scales)
})

t0 <- Sys.time()

# 1. Load base causal forecasts from Script 1
base_fc_df <- readRDS("data/base_forecasts.rds") |>
  arrange(series, h, origin_month)

# Core hyperparameters
W_CAL         <- 24L    # Rolling calibration window (24 matured months = 2 seasonal cycles)
MIN_CAL       <- 6L     # Minimum matured residuals before switching off parametric cold-start
MAX_TAIL_BUMP <- 0.25   # Bounded linear expansion up to 1.25x max(scores) when alpha_t = 0
ALPHA_FLOOR   <- 0.00   # Anti-windup floor (prevents multi-horizon negative buildup)
GAMMA_GRID    <- c(0.01, 0.05, 0.10)

# Helper: map effective miscoverage level alpha_eff to finite conformal quantile q
conformal_quantile <- function(scores, alpha_eff, max_tail_bump = MAX_TAIL_BUMP) {
  n <- length(scores)
  if (alpha_eff >= 1) return(0)
  k <- ceiling((n + 1) * (1 - alpha_eff))
  if (k <= 0) return(0)
  sorted_scores <- sort(scores)
  if (k <= n) {
    return(sorted_scores[k])
  } else {
    # Bounded linear tail cap when ACI requests > 100% of trailing window
    frac <- max(0, min(1, 1 - alpha_eff * (n + 1)))
    return(sorted_scores[n] * (1 + max_tail_bump * frac))
  }
}

# Helper: run Rolling Conformal OR ACI sequentially for a single (series, h, level)
run_sequential_conformal <- function(df_grp, nominal_level, method_name,
                                     gamma = 0, adaptive = FALSE) {
  alpha_target <- 1 - (nominal_level / 100)
  m <- nrow(df_grp)
  
  param_lo_vec <- if (nominal_level == 80) df_grp$param_lo_80 else df_grp$param_lo_90
  param_hi_vec <- if (nominal_level == 80) df_grp$param_hi_80 else df_grp$param_hi_90
  param_hw_vec <- pmax((param_hi_vec - param_lo_vec) / 2, 1e-6)
  
  # Scale-free relative nonconformity score (avoids double-counting ETS variance inflation)
  rel_err_vec <- abs(df_grp$actual - df_grp$point_fc) / df_grp$point_fc
  
  lo_out       <- numeric(m)
  hi_out       <- numeric(m)
  alpha_t_out  <- numeric(m)
  q_mult_out   <- numeric(m)
  n_cal_out    <- integer(m)
  cold_start   <- logical(m)
  updated_flag <- logical(m)
  
  alpha_curr <- alpha_target
  
  for (k in seq_len(m)) {
    orig_k <- df_grp$origin_month[k]
    
    # Identify strictly causal matured forecasts (target_month <= origin_month[k])
    if (k > 1L) {
      matured_idx <- which(df_grp$target_month[1:(k - 1L)] <= orig_k)
    } else {
      matured_idx <- integer(0)
    }
    
    # Online ACI update using ONLY newly matured forecasts (zero look-ahead)
    if (adaptive && length(matured_idx) > 0L) {
      newly_matured <- matured_idx[!updated_flag[matured_idx]]
      for (j in newly_matured) {
        err_j <- as.numeric(df_grp$actual[j] < lo_out[j] || df_grp$actual[j] > hi_out[j])
        alpha_curr <- alpha_curr + gamma * (alpha_target - err_j)
        alpha_curr <- min(0.99, max(ALPHA_FLOOR, alpha_curr))
        updated_flag[j] <- TRUE
      }
    }
    
    # Trailing causal calibration window of matured relative scores
    cal_idx <- tail(matured_idx, W_CAL)
    n_cal   <- length(cal_idx)
    
    alpha_t_out[k] <- alpha_curr
    n_cal_out[k]   <- n_cal
    
    if (n_cal < MIN_CAL) {
      # Causal cold-start fallback (early 2018 burn-in for h = 6, 12)
      lo_out[k]     <- param_lo_vec[k]
      hi_out[k]     <- param_hi_vec[k]
      q_mult_out[k] <- 1.0
      cold_start[k] <- TRUE
    } else {
      scores <- rel_err_vec[cal_idx]
      q_val  <- conformal_quantile(scores, if (adaptive) alpha_curr else alpha_target)
      hw_k   <- q_val * df_grp$point_fc[k]
      lo_out[k]     <- max(0, df_grp$point_fc[k] - hw_k)
      hi_out[k]     <- df_grp$point_fc[k] + hw_k
      q_mult_out[k] <- hw_k / param_hw_vec[k]
      cold_start[k] <- FALSE
    }
  }
  
  df_grp |>
    transmute(
      series,
      origin_month,
      target_month,
      h,
      in_focal_panel,
      regime,
      actual,
      point_fc,
      nominal_level   = nominal_level,
      alpha_target    = alpha_target,
      method          = method_name,
      gamma           = if (adaptive) gamma else NA_real_,
      lo              = lo_out,
      hi              = hi_out,
      alpha_t         = alpha_t_out,
      q_mult          = q_mult_out,
      n_cal           = n_cal_out,
      used_cold_start = cold_start
    )
}

# 2. Build Parametric ETS rows in matching long schema
build_parametric <- function(df, nominal_level) {
  alpha_target <- 1 - (nominal_level / 100)
  lo_col <- if (nominal_level == 80) df$param_lo_80 else df$param_lo_90
  hi_col <- if (nominal_level == 80) df$param_hi_80 else df$param_hi_90
  
  df |>
    transmute(
      series,
      origin_month,
      target_month,
      h,
      in_focal_panel,
      regime,
      actual,
      point_fc,
      nominal_level   = nominal_level,
      alpha_target    = alpha_target,
      method          = "Parametric_ETS",
      gamma           = NA_real_,
      lo              = lo_col,
      hi              = hi_col,
      alpha_t         = alpha_target,
      q_mult          = 1.0,
      n_cal           = NA_integer_,
      used_cold_start = FALSE
    )
}

# 3. Execute across all (series, h) groups and nominal levels (80%, 90%)
cat("Computing Parametric, Rolling Conformal, and ACI (gamma = 0.01, 0.05, 0.10) intervals...\n")

groups_list <- base_fc_df |>
  group_split(series, h)

results_list <- list()
idx <- 1L

for (lvl in c(80, 90)) {
  results_list[[idx]] <- build_parametric(base_fc_df, lvl)
  idx <- idx + 1L
  
  results_list[[idx]] <- map_dfr(
    groups_list,
    \(x) run_sequential_conformal(
      x,
      nominal_level = lvl,
      method_name   = "Rolling_Conformal",
      gamma         = 0,
      adaptive      = FALSE
    )
  )
  idx <- idx + 1L
  
  for (g in GAMMA_GRID) {
    m_name <- sprintf("ACI_g%.2f", g)
    results_list[[idx]] <- map_dfr(
      groups_list,
      \(x) run_sequential_conformal(
        x,
        nominal_level = lvl,
        method_name   = m_name,
        gamma         = g,
        adaptive      = TRUE
      )
    )
    idx <- idx + 1L
  }
}

# 4. Combine and compute scoring metrics (Coverage, Width, Winkler Score)
intervals_df <- bind_rows(results_list) |>
  mutate(
    covered        = actual >= lo & actual <= hi,
    width_m        = hi - lo,                        # Full corridor width ($M)
    half_width_m   = (hi - lo) / 2,                  # +/- buffer around point forecast ($M)
    width_pct      = (hi - lo) / point_fc * 100,     # Full width as % of point forecast
    half_width_pct = half_width_m / point_fc * 100,  # +/- buffer as % of point forecast
    # Strictly proper Winkler Score ($M and % of actual)
    winkler_m      = width_m +
      (2 / alpha_target) * pmax(0, lo - actual) +
      (2 / alpha_target) * pmax(0, actual - hi),
    winkler_pct    = winkler_m / actual * 100
  )

# Integrity assertions
stopifnot(all(is.finite(intervals_df$lo) & is.finite(intervals_df$hi)))
stopifnot(all(intervals_df$hi >= intervals_df$lo))
stopifnot(all(is.finite(intervals_df$winkler_m)))

saveRDS(intervals_df, "data/conformal_intervals.rds")

# 5. Console audit summary
elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
cat(sprintf("\n=== Script 02 Complete in %.1f sec ===\n\n", elapsed))

cat("--- Focal Panel Summary: 90% Nominal Target (All Horizons Combined) ---\n")
intervals_df |>
  filter(in_focal_panel, nominal_level == 90) |>
  group_by(regime, method) |>
  summarise(
    cov_pct        = round(mean(covered) * 100, 1),
    mean_q_mult    = round(mean(q_mult), 2),
    mean_width_pct = round(mean(width_pct), 1),
    winkler_pct    = round(mean(winkler_pct), 2),
    .groups        = "drop"
  ) |>
  arrange(regime, winkler_pct) |>
  print(n = 20)

cat("\n--- Focal Panel Summary: 80% Nominal Target (All Horizons Combined) ---\n")
intervals_df |>
  filter(in_focal_panel, nominal_level == 80) |>
  group_by(regime, method) |>
  summarise(
    cov_pct        = round(mean(covered) * 100, 1),
    mean_q_mult    = round(mean(q_mult), 2),
    mean_width_pct = round(mean(width_pct), 1),
    winkler_pct    = round(mean(winkler_pct), 2),
    .groups        = "drop"
  ) |>
  arrange(regime, winkler_pct) |>
  print(n = 20)
# ==============================================================================
# 03_metrics_and_plots.R
# Evaluates Parametric ETS, Rolling Conformal, and Scale-Free ACI across the
# 106-month focal EITS panel (2018-01 to 2026-10).
#
# Exports to artifacts/:
#   - coverage_width_summary.csv  (by nominal level, horizon, method)
#   - shock_vs_calm_summary.csv   (pooled by nominal level, regime, method)
#   - gamma_sensitivity.csv       (Rolling vs ACI gamma grid: accuracy + stability)
#   - cash_corridor_sizing.csv    (FP&A contingency buffer per $100M monthly rev)
#   - fig1_shock_fan_chart.png    (Retail SA h=3 90% fan chart: Parametric vs ACI)
#   - fig2_rolling_coverage.png   (12-month rolling coverage across horizons)
#   - fig3_coverage_vs_width.png  (Coverage vs width trade-off frontier)
#   - fig4_gamma_sensitivity.png  (Online alpha_t dynamics across gamma grid)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(tsibble)
  library(lubridate)
  library(scales)
})

t0 <- Sys.time()
dir.create("artifacts", showWarnings = FALSE, recursive = TRUE)

# 1. Load intervals from Script 2 and isolate focal evaluation panel
intervals_all <- readRDS("data/conformal_intervals.rds") |>
  mutate(
    target_date = as.Date(target_month),
    origin_date = as.Date(origin_month),
    method_label = recode(
      method,
      "Parametric_ETS"    = "Parametric ETS",
      "Rolling_Conformal" = "Rolling Conformal",
      "ACI_g0.01"         = "ACI (g = 0.01)",
      "ACI_g0.05"         = "ACI (g = 0.05)",
      "ACI_g0.10"         = "ACI (g = 0.10)"
    ),
    method_label = factor(
      method_label,
      levels = c(
        "Parametric ETS",
        "Rolling Conformal",
        "ACI (g = 0.01)",
        "ACI (g = 0.05)",
        "ACI (g = 0.10)"
      )
    )
  )

focal_df <- intervals_all |>
  filter(in_focal_panel)

# Shared theme & palette for 16:9 Beamer slides
pal_methods <- c(
  "Parametric ETS"    = "#B91C1C",  # Crimson (baseline)
  "Rolling Conformal" = "#475569",  # Slate
  "ACI (g = 0.01)"    = "#0F766E",  # Teal
  "ACI (g = 0.05)"    = "#1D4ED8",  # Cobalt (primary ACI)
  "ACI (g = 0.10)"    = "#D97706"   # Amber
)

theme_fpa <- function(base_size = 11) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", color = "#0F172A", size = base_size + 2),
      plot.subtitle    = element_text(color = "#475569", size = base_size - 0.5, margin = margin(b = 8)),
      plot.caption     = element_text(color = "#64748B", size = base_size - 2.5, hjust = 0),
      strip.text       = element_text(face = "bold", color = "#1E293B", size = base_size - 0.5),
      strip.background = element_rect(fill = "#F1F5F9", color = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#E2E8F0", linewidth = 0.35),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      plot.margin      = margin(10, 14, 10, 10)
    )
}

shock_start <- as.Date("2020-04-01")
shock_end   <- as.Date("2022-03-01")

# ==============================================================================
# 2. Export Summary Tables (CSVs)
# ==============================================================================

# Table 1: Coverage, Width, and Winkler Score by Nominal Level, Horizon, Method
coverage_width_summary <- focal_df |>
  group_by(nominal_level, h, method, method_label) |>
  summarise(
    n_obs             = n(),
    overall_cov_pct   = round(mean(covered) * 100, 1),
    shock_cov_pct     = round(mean(covered[regime == "Acute_Shock"]) * 100, 1),
    calm_cov_pct      = round(mean(covered[regime == "Calm"]) * 100, 1),
    mean_width_pct    = round(mean(width_pct), 1),
    shock_width_pct   = round(mean(width_pct[regime == "Acute_Shock"]), 1),
    calm_width_pct    = round(mean(width_pct[regime == "Calm"]), 1),
    mean_winkler_pct  = round(mean(winkler_pct), 2),
    shock_winkler_pct = round(mean(winkler_pct[regime == "Acute_Shock"]), 2),
    calm_winkler_pct  = round(mean(winkler_pct[regime == "Calm"]), 2),
    .groups           = "drop"
  ) |>
  arrange(nominal_level, h, method_label)

write_csv(coverage_width_summary, "artifacts/coverage_width_summary.csv")

# Table 2: Shock vs Calm Pooled Summary
shock_vs_calm_summary <- focal_df |>
  group_by(nominal_level, regime, method, method_label) |>
  summarise(
    n_obs            = n(),
    cov_pct          = round(mean(covered) * 100, 1),
    cov_gap_pp       = round(mean(covered) * 100 - first(nominal_level), 1),
    mean_q_mult      = round(mean(q_mult), 2),
    mean_width_pct   = round(mean(width_pct), 1),
    median_width_pct = round(median(width_pct), 1),
    winkler_pct      = round(mean(winkler_pct), 2),
    .groups          = "drop"
  ) |>
  arrange(nominal_level, regime, method_label)

write_csv(shock_vs_calm_summary, "artifacts/shock_vs_calm_summary.csv")

# Table 3: ACI Gamma Sensitivity (Responsiveness vs Band Stability)
gamma_sensitivity <- focal_df |>
  filter(method != "Parametric_ETS") |>
  group_by(nominal_level, method, method_label) |>
  summarise(
    gamma_val        = ifelse(is.na(first(gamma)), 0, first(gamma)),
    overall_cov_pct  = round(mean(covered) * 100, 1),
    shock_cov_pct    = round(mean(covered[regime == "Acute_Shock"]) * 100, 1),
    calm_cov_pct     = round(mean(covered[regime == "Calm"]) * 100, 1),
    mean_width_pct   = round(mean(width_pct), 1),
    sd_width_pct     = round(sd(width_pct), 1),
    sd_alpha_t       = round(sd(alpha_t), 3),
    mean_winkler_pct = round(mean(winkler_pct), 2),
    .groups          = "drop"
  ) |>
  arrange(nominal_level, gamma_val)

write_csv(gamma_sensitivity, "artifacts/gamma_sensitivity.csv")

# Table 4: FP&A Cash Buffer / Contingency Corridor Sizing (Operational h = 1 & h = 3)
# Translates +/- half-width % into monthly reserve ($M) per $100M monthly revenue run-rate
cash_corridor_sizing <- focal_df |>
  filter(h %in% c(1, 3), nominal_level == 90) |>
  group_by(h, regime, method, method_label) |>
  summarise(
    cov_pct               = round(mean(covered) * 100, 1),
    breach_rate_pct       = round((1 - mean(covered)) * 100, 1),
    mean_buffer_pct       = round(mean(half_width_pct), 2),
    median_buffer_pct     = round(median(half_width_pct), 2),
    buffer_per_100m_usd_m = round(mean(half_width_pct), 2), # $M reserve per $100M rev
    winkler_pct           = round(mean(winkler_pct), 2),
    .groups               = "drop"
  ) |>
  arrange(h, regime, method_label)

write_csv(cash_corridor_sizing, "artifacts/cash_corridor_sizing.csv")

# ==============================================================================
# 3. Generate ggplot2 Visuals
# ==============================================================================

# --- Figure 1: Retail SA (h = 3, 90% Target) Fan Chart: Parametric ETS vs ACI (g = 0.05) ---
fig1_df <- focal_df |>
  filter(
    series == "Retail_SA",
    h == 3,
    nominal_level == 90,
    method %in% c("Parametric_ETS", "ACI_g0.05")
  ) |>
  mutate(
    actual_b = actual / 1000,
    fc_b     = point_fc / 1000,
    lo_b     = lo / 1000,
    hi_b     = hi / 1000,
    breach   = !covered
  )

fig1_stats <- fig1_df |>
  filter(regime == "Acute_Shock") |>
  group_by(method_label) |>
  summarise(
    cov      = round(mean(covered) * 100, 1),
    breaches = sum(!covered),
    .groups  = "drop"
  )

sub_fig1 <- sprintf(
  "Acute Shock (2020-04 to 2022-03) 90%% Coverage: Parametric ETS = %.1f%% (%d breaches) vs. ACI (g=0.05) = %.1f%% (%d breaches)",
  fig1_stats$cov[fig1_stats$method_label == "Parametric ETS"],
  fig1_stats$breaches[fig1_stats$method_label == "Parametric ETS"],
  fig1_stats$cov[fig1_stats$method_label == "ACI (g = 0.05)"],
  fig1_stats$breaches[fig1_stats$method_label == "ACI (g = 0.05)"]
)

p1 <- ggplot(fig1_df, aes(x = target_date)) +
  annotate(
    "rect",
    xmin = shock_start, xmax = shock_end,
    ymin = -Inf, ymax = Inf,
    fill = "#FEE2E2", alpha = 0.45
  ) +
  geom_ribbon(aes(ymin = lo_b, ymax = hi_b, fill = method_label), alpha = 0.25) +
  geom_line(aes(y = fc_b), color = "#64748B", linetype = "dashed", linewidth = 0.55) +
  geom_line(aes(y = actual_b), color = "#0F172A", linewidth = 0.75) +
  geom_point(
    data = filter(fig1_df, breach),
    aes(y = actual_b),
    color = "#DC2626", size = 1.9, shape = 16
  ) +
  facet_wrap(~method_label, ncol = 1, scales = "fixed") +
  scale_fill_manual(values = pal_methods) +
  scale_y_continuous(labels = dollar_format(suffix = "B", accuracy = 1)) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(
    title    = "Retail Sales (SA, h = 3): Parametric Corridor Breakdown vs. Adaptive Conformal Expansion",
    subtitle = sub_fig1,
    x        = NULL,
    y        = "Monthly Sales ($ Billions)",
    caption  = "Shaded region = Acute Shock (2020-04 to 2022-03). Red dots = corridor breaches. Strictly causal expanding-window backtest."
  ) +
  theme_fpa(base_size = 10.5) +
  theme(legend.position = "none")

ggsave("artifacts/fig1_shock_fan_chart.png", p1, width = 10.5, height = 5.6, dpi = 300, bg = "white")

# --- Figure 2: Rolling 12-Month Empirical Coverage Tracker (90% Nominal Target) ---
# Compute trailing 12-month coverage rate pooled across all 3 series per horizon
fig2_df <- focal_df |>
  filter(
    nominal_level == 90,
    method %in% c("Parametric_ETS", "Rolling_Conformal", "ACI_g0.05")
  ) |>
  group_by(h, method_label, target_date) |>
  summarise(
    m_covered = sum(covered),
    m_total   = n(),
    .groups   = "drop"
  ) |>
  arrange(h, method_label, target_date) |>
  group_by(h, method_label) |>
  mutate(
    roll_cov_pct = map_dbl(seq_along(target_date), function(i) {
      idx <- max(1L, i - 11L):i
      sum(m_covered[idx]) / sum(m_total[idx]) * 100
    }),
    obs_idx = row_number()
  ) |>
  filter(obs_idx >= 12L) |>
  ungroup() |>
  mutate(h_label = paste0("Horizon h = ", h, " mo")) |>
  mutate(h_label = factor(h_label, levels = paste0("Horizon h = ", c(1, 3, 6, 12), " mo")))

p2 <- ggplot(fig2_df, aes(x = target_date, y = roll_cov_pct, color = method_label)) +
  annotate(
    "rect",
    xmin = shock_start, xmax = shock_end,
    ymin = -Inf, ymax = Inf,
    fill = "#FEE2E2", alpha = 0.45
  ) +
  geom_hline(yintercept = 90, linetype = "dashed", color = "#0F172A", linewidth = 0.55) +
  geom_line(linewidth = 0.85, alpha = 0.92) +
  facet_wrap(~h_label, ncol = 2) +
  scale_color_manual(values = pal_methods) +
  scale_y_continuous(breaks = seq(0, 100, 20), labels = \(x) paste0(x, "%")) +
  coord_cartesian(ylim = c(0, 102)) +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  labs(
    title    = "Rolling 12-Month Empirical Coverage vs. 90% Nominal Target",
    subtitle = "Pooled across Retail SA, Wholesale SA, and Retail NSA Control | Shaded = Acute Shock (2020-04 to 2022-03)",
    x        = NULL,
    y        = "Trailing 12-Month Coverage (%)",
    caption  = "Dashed line = 90% target. Longer horizons (h = 6, 12) experience causal maturity lag before feedback engages."
  ) +
  theme_fpa(base_size = 10.5)

ggsave("artifacts/fig2_rolling_coverage.png", p2, width = 10.5, height = 5.6, dpi = 300, bg = "white")

# --- Figure 3: Coverage vs. Corridor Width Trade-Off (Operational Horizons h = 1 & h = 3) ---
fig3_df <- focal_df |>
  filter(h %in% c(1, 3)) |>
  group_by(nominal_level, regime, method_label) |>
  summarise(
    cov_pct        = mean(covered) * 100,
    mean_width_pct = mean(width_pct),
    winkler_pct    = mean(winkler_pct),
    .groups        = "drop"
  ) |>
  mutate(
    level_label  = paste0(nominal_level, "% Nominal Target"),
    regime_label = recode(regime, "Acute_Shock" = "Acute Shock (2020-2022)", "Calm" = "Calm Regime")
  )

target_lines <- tibble(
  level_label = c("80% Nominal Target", "90% Nominal Target"),
  target_y    = c(80, 90)
)

p3 <- ggplot(fig3_df, aes(x = mean_width_pct, y = cov_pct, color = method_label, shape = regime_label)) +
  geom_hline(
    data = target_lines,
    aes(yintercept = target_y),
    linetype = "dashed", color = "#334155", linewidth = 0.5
  ) +
  geom_point(size = 3.8, alpha = 0.92) +
  facet_grid(level_label ~ regime_label, scales = "free_x") +
  scale_color_manual(values = pal_methods) +
  scale_shape_manual(values = c("Acute Shock (2020-2022)" = 17, "Calm Regime" = 16), guide = "none") +
  scale_y_continuous(limits = c(55, 100), labels = \(x) paste0(x, "%")) +
  scale_x_continuous(labels = \(x) paste0(round(x, 0), "%")) +
  labs(
    title    = "Coverage vs. Sharpness Frontier at Operational Cash Horizons (h = 1 & h = 3)",
    subtitle = "Ideal region = upper-left (meets nominal dashed target with minimal corridor width)",
    x        = "Mean Full Corridor Width (% of Point Forecast)",
    y        = "Empirical Coverage Rate (%)",
    caption  = "Operational horizons (h = 1, 3) pooled across all 3 EITS series. Parametric ETS sits far below target during Acute Shock."
  ) +
  theme_fpa(base_size = 10.5)

ggsave("artifacts/fig3_coverage_vs_width.png", p3, width = 10.5, height = 5.6, dpi = 300, bg = "white")

# --- Figure 4: ACI Gamma Sensitivity — Online alpha_t Trajectory (Retail SA, h = 3, 90% Target) ---
fig4_df <- focal_df |>
  filter(
    series == "Retail_SA",
    h == 3,
    nominal_level == 90,
    method %in% c("ACI_g0.01", "ACI_g0.05", "ACI_g0.10")
  )

p4 <- ggplot(fig4_df, aes(x = target_date, y = alpha_t, color = method_label)) +
  annotate(
    "rect",
    xmin = shock_start, xmax = shock_end,
    ymin = -Inf, ymax = Inf,
    fill = "#FEE2E2", alpha = 0.45
  ) +
  geom_hline(yintercept = 0.10, linetype = "dashed", color = "#0F172A", linewidth = 0.55) +
  geom_step(linewidth = 0.85, alpha = 0.92) +
  scale_color_manual(values = pal_methods) +
  scale_y_continuous(breaks = seq(0, 0.50, 0.10)) +
  coord_cartesian(ylim = c(0, NA)) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(
    title    = "Online ACI Feedback Dynamics: Effective Miscoverage Level (alpha_t) by Step Size",
    subtitle = "Retail SA (h = 3, nominal alpha = 0.10) | Lower alpha_t widens corridors; higher alpha_t tightens during calm",
    x        = NULL,
    y        = "Effective Miscoverage Parameter (alpha_t)",
    caption  = "gamma = 0.01 drifts slowly; gamma = 0.05 adapts cleanly; gamma = 0.10 overshoots and oscillates after shock onset."
  ) +
  theme_fpa(base_size = 10.5)

ggsave("artifacts/fig4_gamma_sensitivity.png", p4, width = 10.5, height = 5.2, dpi = 300, bg = "white")

# ==============================================================================
# 4. Console Audit Output
# ==============================================================================
elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
cat(sprintf("\n=== Script 03 Complete in %.1f sec ===\n\n", elapsed))

cat("--- Horizon Breakdown: 90% Nominal Target (Shock vs Calm Coverage & Winkler %) ---\n")
coverage_width_summary |>
  filter(nominal_level == 90) |>
  select(h, method_label, shock_cov_pct, calm_cov_pct, shock_width_pct, calm_width_pct, shock_winkler_pct, calm_winkler_pct) |>
  print(n = 25)

cat("\n--- FP&A Cash Corridor Sizing (90% Target, Operational h = 1 & h = 3, per $100M Monthly Rev) ---\n")
cash_corridor_sizing |>
  select(h, regime, method_label, cov_pct, breach_rate_pct, buffer_per_100m_usd_m, winkler_pct) |>
  print(n = 25)

cat("\n--- Gamma Sensitivity Summary (90% Target, All Horizons Pooled) ---\n")
gamma_sensitivity |>
  filter(nominal_level == 90) |>
  select(method_label, overall_cov_pct, shock_cov_pct, calm_cov_pct, mean_width_pct, sd_width_pct, mean_winkler_pct) |>
  print()

cat("\n--- Artifacts Verified ---\n")
print(list.files("artifacts"))
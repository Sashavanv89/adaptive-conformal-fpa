# ==============================================================================
# 01_load_forecasts.R
# Pulls (or loads cached) U.S. Census EITS monthly sales panel via FRED:
#   - Retail_SA    : RSAFS      (Advance Retail & Food Services, SA, $M)
#   - Wholesale_SA : WHLSLRSMSA (Merchant Wholesalers Sales, SA, $M)
#   - Retail_NSA   : RSAFSNA    (Advance Retail & Food Services, NSA Control, $M)
#
# Uses 2015-01..2017-12 strictly as causal ETS/conformal burn-in so all horizons
# (h = 1, 3, 6, 12) have matured out-of-sample residuals entering the focal
# 106-month EITS evaluation window (2018-01..2026-10).
#
# Outputs:
#   - data/eits_panel.csv      (tracked reproducible panel)
#   - data/base_forecasts.rds  (local cache of causal ETS point + 80%/90% bands)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(tsibble)
  library(fable)
  library(fabletools)
  library(lubridate)
  library(scales)
})

t0 <- Sys.time()
dir.create("data", showWarnings = FALSE, recursive = TRUE)

panel_csv <- "data/eits_panel.csv"

# 1. Load cached CSV or pull fresh public Census EITS series from FRED (no API key)
fetch_fred_csv <- function(series_id, series_label) {
  url <- paste0("https://fred.stlouisfed.org/graph/fredgraph.csv?id=", series_id)
  read_csv(
    url,
    col_names = c("date", "sales"),
    skip = 1,
    col_types = cols(date = col_date(), sales = col_double()),
    na = c("", "NA", ".")
  ) %>%
    mutate(series = series_label, fred_id = series_id)
}

if (file.exists(panel_csv)) {
  cat("Loading cached EITS panel from data/eits_panel.csv...\n")
  panel_df <- read_csv(
    panel_csv,
    col_types = cols(
      date    = col_date(),
      sales   = col_double(),
      series  = col_character(),
      fred_id = col_character()
    )
  )
} else {
  cat("Downloading U.S. Census EITS series from FRED...\n")
  raw_panel <- bind_rows(
    fetch_fred_csv("RSAFS",      "Retail_SA"),
    fetch_fred_csv("WHLSLRSMSA", "Wholesale_SA"),
    fetch_fred_csv("RSAFSNA",    "Retail_NSA")
  ) %>%
    filter(!is.na(sales))
  
  # Align all 3 series to a common end date (capped at 2026-10-01)
  common_end <- raw_panel |>
    group_by(series) |>
    summarise(max_dt = max(date), .groups = "drop") |>
    summarise(end_dt = min(min(max_dt), as.Date("2026-10-01"))) |>
    pull(end_dt)
  
  panel_df <- raw_panel |>
    filter(date >= as.Date("2015-01-01"), date <= common_end) |>
    arrange(series, date)
  
  write_csv(panel_df, panel_csv)
  cat(sprintf("Saved panel to %s (through %s)\n", panel_csv, as.character(common_end)))
}

# Verify completeness and zero missing values
stopifnot(all(!is.na(panel_df$sales)))

panel_ts <- panel_df |>
  mutate(month = yearmonth(date)) |>
  select(month, series, sales) |>
  as_tsibble(key = series, index = month)

all_months <- sort(unique(panel_ts$month))
# First 24 months (2015 Jan - 2016 Dec) = initial ETS training window (2 full seasonal cycles)
# Walk-forward origins: index 24 (2016 Dec) through index (N - 1)
origin_months <- all_months[24:(length(all_months) - 1)]

actuals_tbl <- panel_ts |>
  as_tibble() |>
  select(series, target_month = month, actual = sales)

# 2. Strictly causal expanding-window ETS walk-forward backtest
cat(sprintf("Running causal ETS walk-forward across %d origins (3 series, h = 1, 3, 6, 12)...\n",
            length(origin_months)))

fc_list <- vector("list", length(origin_months))

for (i in seq_along(origin_months)) {
  orig <- origin_months[i]
  train_ts <- panel_ts |> filter(month <= orig)
  
  fit <- train_ts |>
    model(ets = ETS(log(sales) ~ error("A") + trend(c("N", "Ad")) + season(c("N", "A"))))
  
  fc_raw <- fit |>
    forecast(h = 12) |>
    hilo(level = c(80, 90)) |>
    unpack_hilo(c(`80%`, `90%`)) |>
    as_tibble() |>
    transmute(
      series       = series,
      origin_month = orig,
      target_month = month,
      h            = as.integer(month - orig),
      point_fc     = .mean,
      param_lo_80  = `80%_lower`,
      param_hi_80  = `80%_upper`,
      param_lo_90  = `90%_lower`,
      param_hi_90  = `90%_upper`
    ) |>
    filter(h %in% c(1, 3, 6, 12))
  
  fc_list[[i]] <- fc_raw
  
  if (i %% 24 == 0 || i == length(origin_months)) {
    cat(sprintf("  Completed %d / %d origins (last origin: %s)\n",
                i, length(origin_months), as.character(orig)))
  }
}

# 3. Join realized actuals, enforce causal alignment, and tag regimes
base_fc_df <- bind_rows(fc_list) |>
  inner_join(actuals_tbl, by = c("series", "target_month")) |>
  mutate(
    residual = actual - point_fc,
    abs_err  = abs(residual),
    in_focal_panel = target_month >= yearmonth("2018 Jan") & target_month <= yearmonth("2026 Oct"),
    regime = case_when(
      !in_focal_panel ~ "Burn_In",
      target_month >= yearmonth("2020 Apr") & target_month <= yearmonth("2022 Mar") ~ "Acute_Shock",
      TRUE ~ "Calm"
    )
  ) |>
  arrange(series, h, target_month)

# Hard integrity assertions
stopifnot(all(as.integer(base_fc_df$target_month - base_fc_df$origin_month) == base_fc_df$h))
stopifnot(all(!is.na(base_fc_df$param_lo_90) & !is.na(base_fc_df$param_hi_90)))
stopifnot(all(base_fc_df$param_lo_90 <= base_fc_df$param_lo_80 &
                base_fc_df$param_lo_80 <= base_fc_df$point_fc &
                base_fc_df$point_fc    <= base_fc_df$param_hi_80 &
                base_fc_df$param_hi_80 <= base_fc_df$param_hi_90))
stopifnot(all(base_fc_df$point_fc > 0))

saveRDS(base_fc_df, "data/base_forecasts.rds")

# 4. Console audit summary
elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
cat(sprintf("\n=== Script 01 Complete in %.1f sec ===\n\n", elapsed))

cat("--- Series Span Check ---\n")
panel_df |>
  group_by(series, fred_id) |>
  summarise(
    start_date   = min(date),
    end_date     = max(date),
    total_months = n(),
    focal_months = sum(date >= as.Date("2018-01-01") & date <= as.Date("2026-10-01")),
    .groups      = "drop"
  ) |>
  print()

cat("\n--- Parametric ETS Baseline Coverage Preview (Focal Panel: 2018-01 to 2026-10) ---\n")
base_fc_df |>
  filter(in_focal_panel) |>
  mutate(
    cov_80 = actual >= param_lo_80 & actual <= param_hi_80,
    cov_90 = actual >= param_lo_90 & actual <= param_hi_90
  ) |>
  group_by(regime, h) |>
  summarise(
    n_obs        = n(),
    cov_80_pct   = round(mean(cov_80) * 100, 1),
    cov_90_pct   = round(mean(cov_90) * 100, 1),
    .groups      = "drop"
  ) |>
  print(n = 20)
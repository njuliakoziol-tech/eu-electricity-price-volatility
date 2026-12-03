rm(list=ls())
library(eurostat)
library(tidyr)
library(ggplot2)
library(tseries)
library(zoo)
library(knitr)
library(moments)
library(kableExtra)
library(rugarch)
library(FinTS)
library(sandwich)   
library(lmtest)     
library(vars)
library(lubridate)
library(magrittr)
library(dplyr)
source("https://bigblue.depaul.edu/jlee141/econdata/R/func_tslib.R")

select  <- dplyr::select
filter  <- dplyr::filter
rename  <- dplyr::rename
mutate  <- dplyr::mutate
arrange <- dplyr::arrange
group_by   <- dplyr::group_by
summarise  <- dplyr::summarise
ungroup    <- dplyr::ungroup
left_join  <- dplyr::left_join
pull       <- dplyr::pull
lag        <- dplyr::lag
lead       <- dplyr::lead

#Section I: Data and Confirming Stationarity
raw <- get_eurostat("nrg_pc_204", time_format = "raw", cache = FALSE)

#EU27 aggregate
eu_countries <- c(
  "EU27_2020",
  "DE", "FR", "IT", "ES", "PL",
  "AT", "BE", "BG", "CY", "CZ",
  "DK", "EE", "EL", "FI", "HR",
  "HU", "IE", "LT", "LU", "LV",
  "MT", "NL", "PT", "RO", "SE", "SI", "SK"
)

elec <- raw %>%
  filter(
    geo      %in% eu_countries,
    nrg_cons == "KWH2500-4999",   
    tax      == "I_TAX",           
    currency == "EUR",
    unit     == "KWH"
  ) %>%
  select(geo, TIME_PERIOD, values) %>%        
  rename(price = values, time = TIME_PERIOD)  

elec <- elec %>%
  mutate(
    year     = as.integer(substr(time, 1, 4)),
    semester = substr(time, 6, 7),               
    date     = as.Date(ifelse(
      semester == "S1",
      paste0(year, "-01-01"),
      paste0(year, "-07-01")))
  ) %>%
  arrange(geo, date) %>%
  filter(!is.na(price))

cat("\nDate range:", as.character(min(elec$date)), "to", as.character(max(elec$date)), "\n")

#Time Series Objects and Plots
eu27 <- elec %>%
  filter(geo == "EU27_2020") %>%
  arrange(date)

eu27_ts <- ts(eu27$price,
              start     = c(2008, 1),
              frequency = 2)

#TS Plot
plot(eu27_ts,
     main = "EU27 Household Electricity Prices (2008–2025)",
     ylab = "€ per kWh",
     xlab = "Year",
     col  = "steelblue",
     lwd  = 2,
     ylim = c(min(eu27_ts, na.rm = TRUE) * 0.9,
              max(eu27_ts, na.rm = TRUE) * 1.15))

grid(col = "lightgrey", lty = "dotted")

#Relevant Historical Episodes
#Financial Crisis
abline(v = 2008.5, col = "red", lty = 2, lwd = 1.5)
text(2008.5,
     max(eu27_ts, na.rm = TRUE) * 1.10,
     "GFC\n2008", pos = 4, col = "red", cex = 0.75)

#European Sovereign Debt Crisis
abline(v = 2011.5, col = "darkorange", lty = 2, lwd = 1.5)
text(2011.5,
     max(eu27_ts, na.rm = TRUE) * 1.05,
     "Sovereign\nDebt Crisis", pos = 4, col = "darkorange", cex = 0.75)

#COVID-19 shock
abline(v = 2020.0, col = "darkgreen", lty = 2, lwd = 1.5)
text(2020.0,
     min(eu27_ts, na.rm = TRUE) * 1.10,
     "COVID-19", pos = 4, col = "darkgreen", cex = 0.75)

#Energy crisis
abline(v = 2021.5, col = "purple", lty = 2, lwd = 1.5)
text(2021.5,
     max(eu27_ts, na.rm = TRUE) * 0.95,
     "Energy\nCrisis", pos = 4, col = "purple", cex = 0.75)

#Russia-Ukraine war
abline(v = 2022.0, col = "darkred", lty = 2, lwd = 1.5)
text(2022.0,
     max(eu27_ts, na.rm = TRUE) * 1.02,
     "Russia-\nUkraine", pos = 2, col = "darkred", cex = 0.75)

#Iran War
abline(v = 2026.0, col = "brown", lty = 2, lwd = 1.5)
text(2026.0,
     max(eu27_ts, na.rm = TRUE) * 0.90,
     "Iran\nWar", pos = 2, col = "brown", cex = 0.75)

legend("topleft",
       legend = c("EU27 Price", "Relevant Historical Episodes"),
       col    = c("steelblue", "red"),
       lty    = c(1, 2), lwd = c(2, 1.5),
       cex    = 0.8, bty = "n")

#Confirming Stationarity
unitroot_tests(eu27_ts)

#First Differencing
eu27_diff <- diff(eu27_ts)
unitroot_tests(eu27_diff)

adf.test(eu27_diff, k = 1)

#ADF with forced lag = 0 (small sample size)
adf.test(eu27_diff, k = 0)

#Manually Created Table
stationarity_table <- data.frame(
  Series = c(
    "EU27 Price (Level)", "EU27 Price (Level)", "EU27 Price (Level)",
    "EU27 Price (\u0394)", "EU27 Price (\u0394)", "EU27 Price (\u0394)",
    "EU27 Price (\u0394)", "EU27 Price (\u0394)"
  ),
  Test = c(
    "ADF (k=3)", "PP (k=3)", "KPSS",
    "ADF (k=3)", "ADF (k=1)", "ADF (k=0)",
    "PP (k=3)",  "KPSS"
  ),
  Statistic = c(
    -2.6722,   #ADF level
    -9.8036,   #PP level
    0.9079,   #KPSS level
    -2.6771,   #ADF diff k=3
    -3.2660,   #ADF diff k=1
    -6.4574,   #ADF diff k=0
    -36.2104,   #PP diff
    0.2039    #KPSS diff
  ),
  P_Value = c(
    "0.311", "0.508", "0.010",
    "0.309", "0.092", "0.010",
    "0.010", "0.100"
  ),
  H0 = c(
    "Unit Root", "Unit Root", "Stationary",
    "Unit Root", "Unit Root", "Unit Root",
    "Unit Root", "Stationary"
  ),
  Decision = c(
    "Non-Stationary", "Non-Stationary", "Non-Stationary",
    "Non-Stationary", "Stationary*",   "Stationary",
    "Stationary",     "Stationary"
  ),
  stringsAsFactors = FALSE
)

stationarity_out <- kable(stationarity_table,
                          caption   = "Stationarity Tests: EU27 Household Electricity Prices",
                          digits    = 4,
                          align     = c("l", "l", "r", "r", "l", "l"),
                          col.names = c("Series", "Test", "Statistic",
                                        "p-value", "H\u2080", "Decision"),
                          format    = "html") %>%
  
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered"),
    full_width        = FALSE,
    font_size         = 13) %>%
  
  pack_rows("Price Level", 1, 3,
            label_row_css = "background-color: #2c3e50; color: white;") %>%
  pack_rows("First Difference (\u0394)", 4, 8,
            label_row_css = "background-color: #2c3e50; color: white;") 

print(stationarity_out)


eu27_ret <- diff(log(eu27_ts))

#Summary Statistics Table
r_level <- as.numeric(na.omit(eu27_ts))
r_ret   <- as.numeric(na.omit(eu27_ret))
r_pre   <- as.numeric(na.omit(window(eu27_ret, end   = c(2020, 2))))
r_post  <- as.numeric(na.omit(window(eu27_ret, start = c(2021, 1))))

compute_stats <- function(r) {
  round(c(
    mean(r),
    sd(r),
    min(r),
    max(r),
    skewness(r),
    kurtosis(r) - 3
  ), 6)
}

stats_table <- data.frame(
  Statistic   = c("Mean", "Standard Deviation", "Minimum",
                  "Maximum", "Skewness", "Excess Kurtosis"),
  Level       = compute_stats(r_level),
  Returns     = compute_stats(r_ret),
  Pre_Crisis  = compute_stats(r_pre),
  Post_Crisis = compute_stats(r_post)
)

print(stats_table, row.names = FALSE)

summary_out <- kable(stats_table,
                     caption   = "Summary Statistics: EU27 Household Electricity Prices",
                     digits    = 6,
                     align     = c("l", "r", "r", "r", "r"),
                     col.names = c("Statistic",
                                   "Price Level",
                                   "Full Sample Returns",
                                   "Pre-Crisis (2008–2020)",
                                   "Post-Crisis (2021–2025)"),
                     format    = "html") %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered"),
    full_width        = FALSE,
    font_size         = 13)

print(summary_out)

#Country-Level Panel Data
panel <- elec %>%
  filter(geo != "EU27_2020") %>%   
  arrange(geo, date) %>%
  group_by(geo) %>%
  mutate(
    log_price  = log(price),
    log_return = log_price - lag(log_price),   
    semester   = semester,
    year       = year
  ) %>%
  ungroup()

cat("\nPanel dimensions:", nrow(panel), "rows |",
    length(unique(panel$geo)), "countries\n")

saveRDS(panel, "eu_electricity_panel.rds")
saveRDS(eu27,  "eu27_aggregate.rds")

cat("\nData saved: eu_electricity_panel.rds and eu27_aggregate.rds\n")


#Section II: Volatility Modeling
library(rugarch)
library(FinTS)
library(knitr)
library(kableExtra)
panel <- readRDS("eu_electricity_panel.rds")

#ARCH Test (EU AGGREGATE)
r_agg <- as.numeric(na.omit(eu27_ret))

lb_rt     <- Box.test(r_agg,   lag = 10, type = "Ljung-Box")
lb_rt2    <- Box.test(r_agg^2, lag = 10, type = "Ljung-Box")
arch_test <- ArchTest(r_agg, lags = 5)

cat("H0: No ARCH effects in EU27 log-returns\n")
cat(sprintf("LM Stat = %.4f,  p-value = %.4f  -> %s\n",
            arch_test$statistic, arch_test$p.value,
            ifelse(arch_test$p.value < 0.05,
                   "Reject H0 - ARCH effects present, GARCH model needed",
                   "Fail to Reject H0 - No ARCH effects detected")))

# Pre-estimation diagnostics table
pvals <- c(lb_rt$p.value, lb_rt2$p.value, arch_test$p.value)
diag_table <- data.frame(
  Test      = c("Ljung-Box on Returns", "Ljung-Box on Squared Returns",
                "Engle LM Test (ARCH)"),
  Lags      = c(10, 10, 5),
  Statistic = round(c(lb_rt$statistic, lb_rt2$statistic, arch_test$statistic), 4),
  p.value   = round(pvals, 4),
  Decision  = ifelse(pvals < 0.05, "Reject H0", "Fail to Reject H0")
)
print(diag_table, row.names = FALSE)

cat("\n--- COUNTRY-LEVEL ARCH TESTS ---\n")

countries      <- sort(unique(panel$geo))
arch_test_list <- list()

for (ctry in countries) {
  
  r_ctry <- panel %>%
    filter(geo == ctry) %>%
    arrange(date) %>%
    pull(log_return) %>%
    na.omit() %>%
    as.numeric()
  
  if (length(r_ctry) < 15) next
  
  at <- tryCatch(
    ArchTest(r_ctry, lags = 5),
    error = function(e) NULL
  )
  
  if (!is.null(at)) {
    arch_test_list[[ctry]] <- data.frame(
      Country = ctry,
      LM_Stat = round(as.numeric(at$statistic), 4),
      p_value = round(at$p.value, 4),
      stringsAsFactors = FALSE
    )
  }
}   # <-- this closing brace was missing

arch_country_df <- do.call(rbind, arch_test_list)
rownames(arch_country_df) <- NULL

arch_country_df$ARCH_Effects <- ifelse(arch_country_df$p_value < 0.05, "Yes (5%)",
                                       ifelse(arch_country_df$p_value < 0.10, "Yes (10%)", "No"))

arch_out <- kable(arch_country_df,
                  caption   = "Engle's LM ARCH Test: Country-Level Log Returns",
                  digits    = 4,
                  align     = c("l", "r", "r", "c"),
                  col.names = c("Country", "LM Statistic", "p-value", "ARCH Effects"),
                  format    = "html") %>%
  kable_styling(bootstrap_options = c("striped", "hover", "bordered", "condensed"),
                full_width = FALSE, font_size = 12) %>%
  row_spec(which(arch_country_df$ARCH_Effects == "Yes (5%)"),
           bold = TRUE, background = "#fff3cd") %>%
  row_spec(which(arch_country_df$ARCH_Effects == "Yes (10%)"),
           bold = FALSE, background = "#f3fff3")

print(arch_out)

#GARCH(1,1) and EGARCH(1,1) Specifications
garch_spec <- ugarchspec(
  variance.model     = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model         = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "std")

egarch_spec <- ugarchspec(
  variance.model     = list(model = "eGARCH", garchOrder = c(1, 1)),
  mean.model         = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = "std")

#Country-by-country estimation loop
garch_results  <- list()
egarch_results <- list()
  
  for (ctry in countries) {
  
  cat(sprintf("\n===== %s =====\n", ctry))
  
  r_ctry <- panel %>%
    filter(geo == ctry) %>%
    arrange(date) %>%
    pull(log_return) %>%
    na.omit() %>%
    as.numeric()
  
  if (length(r_ctry) < 20) {
    cat(sprintf("  Skipping %s — insufficient observations (%d)\n",
                ctry, length(r_ctry)))
    next
  }
  
  #GARCH(1,1)
  garch_fit <- tryCatch(
    ugarchfit(spec = garch_spec, data = r_ctry,
              solver = "hybrid"),
    error = function(e) {
      cat(sprintf("  GARCH failed for %s: %s\n", ctry, e$message))
      NULL
    }
  )
  
  #EGARCH(1,1)
  egarch_fit <- tryCatch(
    ugarchfit(spec = egarch_spec, data = r_ctry,
              solver = "hybrid"),
    error = function(e) {
      cat(sprintf("  EGARCH failed for %s: %s\n", ctry, e$message))
      NULL
    }
  )
  
  if (!is.null(garch_fit)) {
    gc  <- coef(garch_fit)
    gic <- infocriteria(garch_fit)
    per <- gc["alpha1"] + gc["beta1"]
    
    garch_results[[ctry]] <- data.frame(
      Country     = ctry,
      omega       = round(gc["omega"],  6),
      alpha1      = round(gc["alpha1"], 6),
      beta1       = round(gc["beta1"],  6),
      shape       = round(gc["shape"],  4),
      Persistence = round(per, 6),
      LR_Vol      = round(sqrt(gc["omega"] / (1 - per)), 6),
      AIC         = round(gic[1], 4),
      BIC         = round(gic[2], 4),
      stringsAsFactors = FALSE
    )
    
    cat(sprintf("  GARCH  | alpha1+beta1 = %.4f | AIC = %.4f\n",
                per, gic[1]))
  }
  
  if (!is.null(egarch_fit)) {
    ec  <- coef(egarch_fit)
    eic <- infocriteria(egarch_fit)
    
    #Leverage effect 
    gamma_val  <- ec["gamma1"]
    gamma_pval <- egarch_fit@fit$matcoef["gamma1", 4]
    leverage   <- ifelse(gamma_val < 0 & gamma_pval < 0.05,
                         "Yes (sig.)",
                         ifelse(gamma_val < 0 & gamma_pval >= 0.05,
                                "Yes (insig.)", "No"))
    
    egarch_results[[ctry]] <- data.frame(
      Country   = ctry,
      omega     = round(ec["omega"],  6),
      alpha1    = round(ec["alpha1"], 6),
      gamma1    = round(ec["gamma1"], 6),
      beta1     = round(ec["beta1"],  6),
      shape     = round(ec["shape"],  4),
      Leverage  = leverage,
      AIC       = round(eic[1], 4),
      BIC       = round(eic[2], 4),
      stringsAsFactors = FALSE
    )
    
    cat(sprintf("  EGARCH | gamma1 = %.4f (p=%.3f) | Leverage: %s\n",
                gamma_val, gamma_pval, leverage))
  }
}

garch_df  <- do.call(rbind, garch_results)
egarch_df <- do.call(rbind, egarch_results)

rownames(garch_df)  <- NULL
rownames(egarch_df) <- NULL

#GARCH and EGARCH Tables
#GARCH Table
garch_out <- kable(garch_df,
                   caption   = "GARCH(1,1) Estimates: EU27 Country-by-Country",
                   digits    = 6,
                   align     = c("l", rep("r", ncol(garch_df) - 1)),
                   col.names = c("Country", "\u03c9 (omega)", "\u03b1\u2081 (alpha)",
                                 "\u03b2\u2081 (beta)", "\u03bd (shape)",
                                 "\u03b1+\u03b2 (persist.)", "LR Volatility",
                                 "AIC", "BIC"),
                   format    = "html") %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered", "condensed"),
    full_width        = FALSE,
    font_size         = 12) %>%
  # Highlight high-persistence countries
  row_spec(which(garch_df$Persistence > 0.9),
           bold = TRUE, background = "#fff3cd") 


print(garch_out)


#EGARCH Table
egarch_out <- kable(egarch_df,
                    caption   = "EGARCH(1,1) Estimates: EU27 Country-by-Country",
                    digits    = 6,
                    align     = c("l", rep("r", ncol(egarch_df) - 2), "l"),
                    col.names = c("Country", "\u03c9 (omega)", "\u03b1\u2081 (alpha)",
                                  "\u03b3\u2081 (gamma)", "\u03b2\u2081 (beta)",
                                  "\u03bd (shape)", "Leverage Effect",
                                  "AIC", "BIC"),
                    format    = "html") %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered", "condensed"),
    full_width        = FALSE,
    font_size         = 12) %>%
  #Significant leverage effect
  row_spec(which(egarch_df$Leverage == "Yes (sig.)"),
           bold = TRUE, background = "#f3fff3") 


print(egarch_out)

#Conditional Volatility Plots
plot_countries <- c("IT", "EL", "NL", "PL")
colors         <- c("steelblue", "darkgreen", "firebrick", "darkorange")

par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))

for (i in seq_along(plot_countries)) {
  ctry <- plot_countries[i]
  
  r_ctry <- panel %>%
    filter(geo == ctry) %>%
    arrange(date) %>%
    pull(log_return) %>%
    na.omit() %>%
    as.numeric()
  
  gfit <- tryCatch(
    ugarchfit(spec = garch_spec, data = r_ctry, solver = "hybrid"),
    error = function(e) NULL
  )
  efit <- tryCatch(
    ugarchfit(spec = egarch_spec, data = r_ctry, solver = "hybrid"),
    error = function(e) NULL
  )
  
  if (is.null(gfit) | is.null(efit)) next
  
  g_vol <- sigma(gfit)
  e_vol <- sigma(efit)
  n_obs <- length(g_vol)
  
  dates_ctry <- panel %>%
    filter(geo == ctry) %>%
    arrange(date) %>%
    filter(!is.na(log_return)) %>%
    pull(date)
  
  ylim_range <- range(c(g_vol, e_vol), na.rm = TRUE)
  
  plot(dates_ctry, g_vol,
       type  = "l",
       col   = "steelblue",
       lwd   = 1.8,
       ylim  = ylim_range,
       main  = sprintf("Conditional Volatility — %s", ctry),
       ylab  = expression(sigma[t] ~ "(Conditional SD)"),
       xlab  = "")
  
  lines(dates_ctry, e_vol, col = "firebrick", lwd = 1.5, lty = 2)
  
  #Energy crisis 
  rect(as.Date("2021-07-01"), ylim_range[1],
       as.Date("2023-01-01"), ylim_range[2],
       col    = adjustcolor("purple", alpha.f = 0.08),
       border = NA)
  
  #Russia-Ukraine
  abline(v   = as.Date("2022-01-01"),
         col = "darkred", lty = 2, lwd = 1.2)
  text(as.Date("2022-01-01"),
       ylim_range[2] * 0.92,
       "RU", col = "darkred", cex = 0.65, pos = 4)
  
  legend("topleft",
         legend = c("GARCH(1,1)", "EGARCH(1,1)"),
         col    = c("steelblue", "firebrick"),
         lty    = c(1, 2), lwd = c(1.8, 1.5),
         bty    = "n", cex = 0.75)
}

par(mfrow = c(1, 1))


#Section III: LP (Assess causality using IRFs)
library(quantmod)
getSymbols("GEPUCURRENT", src = "FRED",
           from = "2007-01-01",
           to   = "2025-12-31")

epu_raw <- data.frame(
  date = index(GEPUCURRENT),
  epu  = as.numeric(GEPUCURRENT)
) %>%
  dplyr::filter(!is.na(epu))

cat("EPU rows:", nrow(epu_raw), "\n")
cat("Date range:", as.character(min(epu_raw$date)),
    "to", as.character(max(epu_raw$date)), "\n")
cat("EPU range: min =", round(min(epu_raw$epu), 2),
    "| max =", round(max(epu_raw$epu), 2), "\n")
print(head(epu_raw, 6))

#Aggregate to Semi-Annal
epu_semi <- epu_raw %>%
  dplyr::mutate(
    year     = as.integer(format(date, "%Y")),
    semester = ifelse(as.integer(format(date, "%m")) <= 6,
                      "S1", "S2")
  ) %>%
  dplyr::group_by(year, semester) %>%
  dplyr::summarise(
    epu = mean(epu, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    date = as.Date(ifelse(semester == "S1",
                          paste0(year, "-01-01"),
                          paste0(year, "-07-01")),
                   origin = "1970-01-01")
  ) %>%
  dplyr::arrange(date)

cat("\nSemi-annual EPU rows:", nrow(epu_semi), "\n")
cat("Date range:", as.character(min(epu_semi$date)),
    "to", as.character(max(epu_semi$date)), "\n")
print(head(epu_semi, 8))

#Merge
panel <- readRDS("eu_electricity_panel.rds")

panel_lp <- panel %>%
  dplyr::left_join(
    epu_semi %>% dplyr::select(date, epu),
    by = "date"
  ) %>%
  dplyr::arrange(geo, date) %>%
  dplyr::group_by(geo) %>%
  dplyr::mutate(
    log_epu   = log(epu),
    d_log_epu = log_epu - dplyr::lag(log_epu),
    l1_return = dplyr::lag(log_return, 1),
    l2_return = dplyr::lag(log_return, 2)
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(!is.na(log_return),
                !is.na(d_log_epu))

#LP Loop
H      <- 8    
NW_lag <- 2    

lp_irf   <- numeric(H + 1)
lp_se_nw <- numeric(H + 1)
lp_ci_lo <- numeric(H + 1)
lp_ci_hi <- numeric(H + 1)

cat("\n--- Running Panel LP at each horizon h ---\n")

for (h in 0:H) {
  
  lp_data <- panel_lp %>%
    dplyr::arrange(geo, date) %>%
    dplyr::group_by(geo) %>%
    dplyr::mutate(y_lead = dplyr::lead(log_return, h)) %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(y_lead),
                  !is.na(d_log_epu),
                  !is.na(l1_return),
                  !is.na(l2_return))
  
  cat(sprintf("h = %d | N = %d rows\n", h, nrow(lp_data)))
  
  if (nrow(lp_data) < 50) {
    cat(sprintf("  Skipping h = %d — insufficient observations\n", h))
    lp_irf[h+1] <- NA; lp_se_nw[h+1] <- NA
    lp_ci_lo[h+1] <- NA; lp_ci_hi[h+1] <- NA
    next
  }
  
  lp_fit <- lm(y_lead ~ d_log_epu + l1_return + l2_return +
                 factor(geo),
               data = lp_data)
  
  if (!"d_log_epu" %in% names(coef(lp_fit))) {
    cat(sprintf("  WARNING: d_log_epu dropped at h = %d\n", h))
    next
  }
  
  nw_se <- tryCatch(
    coeftest(lp_fit,
             vcov = NeweyWest(lp_fit,
                              lag      = NW_lag,
                              prewhite = FALSE,
                              adjust   = TRUE)),
    error = function(e) {
      cat(sprintf("  NW failed at h=%d, using OLS SE\n", h))
      coeftest(lp_fit)
    }
  )
  
  lp_irf[h+1]   <- nw_se["d_log_epu", "Estimate"]
  lp_se_nw[h+1] <- nw_se["d_log_epu", "Std. Error"]
  lp_ci_lo[h+1] <- lp_irf[h+1] - 1.96 * lp_se_nw[h+1]
  lp_ci_hi[h+1] <- lp_irf[h+1] + 1.96 * lp_se_nw[h+1]
  
  cat(sprintf("  beta = %.4f | SE(NW) = %.4f | 95%% CI [%.4f, %.4f]\n",
              lp_irf[h+1], lp_se_nw[h+1],
              lp_ci_lo[h+1], lp_ci_hi[h+1]))
}

#LP Results
lp_results <- data.frame(
  Horizon     = 0:H,
  Estimate    = round(lp_irf,   6),
  SE_NW       = round(lp_se_nw, 6),
  CI_Lower    = round(lp_ci_lo, 6),
  CI_Upper    = round(lp_ci_hi, 6),
  Significant = ifelse(lp_ci_lo > 0 | lp_ci_hi < 0,
                       "Yes *", "No")
)

print(lp_results, row.names = FALSE)

#LP IRF Plot
horizons <- 0:H
ylim_lp  <- range(c(lp_ci_lo, lp_ci_hi), na.rm = TRUE) * 1.2

par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))

plot(horizons, lp_irf,
     type  = "l",
     col   = "steelblue",
     lwd   = 2.5,
     ylim  = ylim_lp,
     xlab  = "Horizon",
     ylab  = "Response of Log Return",
     main  = "LP Impulse Response: EPU Shock: EU27 Electricity Price Returns\nNewey\u2013West 95% Confidence Bands",
     xaxt  = "n")

axis(1, at = 0:H, labels = paste0("h=", 0:H))
grid(col = "lightgrey", lty = "dotted")
abline(h = 0, col = "black", lty = 1, lwd = 1)

polygon(c(horizons, rev(horizons)),
        c(lp_ci_hi, rev(lp_ci_lo)),
        col    = adjustcolor("steelblue", alpha.f = 0.15),
        border = NA)

lines(horizons, lp_ci_hi,
      col = "steelblue", lty = 2, lwd = 1.2)
lines(horizons, lp_ci_lo,
      col = "steelblue", lty = 2, lwd = 1.2)
lines(horizons, lp_irf,
      col = "steelblue", lwd = 2.5)

#Mark significant horizons
sig_h <- which(lp_ci_lo > 0 | lp_ci_hi < 0) - 1
if (length(sig_h) > 0) {
  points(sig_h, lp_irf[sig_h + 1],
         pch = 19, col = "steelblue", cex = 1.3)
}

legend("topright",
       legend = c("LP-IRF",
                  "95% NW Band",
                  "Significant horizon"),
       col    = c("steelblue", "steelblue", "steelblue"),
       lty    = c(1, 2, NA),
       pch    = c(NA, NA, 19),
       lwd    = c(2.5, 1.2, NA),
       bty    = "n", cex = 0.85)

#LP Table
lp_out <- kable(lp_results,
                caption   = "LP Impulse Responses: EPU Shock to EU27 Electricity Price Log Returns",
                digits    = 6,
                align     = c("c", "r", "r", "r", "r", "c"),
                col.names = c("Horizon", "Estimate", "SE (NW)",
                              "95% CI Lower", "95% CI Upper",
                              "Significant"),
                format    = "html") %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered"),
    full_width        = FALSE,
    font_size         = 13) %>%
  row_spec(which(lp_results$Significant == "Yes *"),
           bold = TRUE, background = "#fff3cd")

print(lp_out)

#VAR+IRF Overlay
eu27_raw <- get_eurostat("nrg_pc_204", 
                         time_format = "raw", 
                         cache       = FALSE) %>%
  dplyr::filter(
    geo      == "EU27_2020",
    nrg_cons == "KWH2500-4999",
    tax      == "I_TAX",
    currency == "EUR",
    unit     == "KWH"
  ) %>%
  dplyr::select(geo, TIME_PERIOD, values) %>%
  dplyr::rename(price = values, time = TIME_PERIOD) %>%
  dplyr::mutate(
    year     = as.integer(substr(time, 1, 4)),
    semester = substr(time, 6, 7),
    date     = as.Date(ifelse(semester == "S1",
                              paste0(year, "-01-01"),
                              paste0(year, "-07-01")),
                       origin = "1970-01-01")
  ) %>%
  dplyr::arrange(date) %>%
  dplyr::filter(!is.na(price))

cat("EU27 raw rows:", nrow(eu27_raw), "\n")
print(head(eu27_raw %>% dplyr::select(date, price), 4))

#Log returns
eu27_panel <- eu27_raw %>%
  dplyr::mutate(
    log_price  = log(price),
    log_return = log_price - dplyr::lag(log_price)
  ) %>%
  dplyr::filter(!is.na(log_return))

cat("EU27 panel rows:", nrow(eu27_panel), "\n")
cat("Date range:", as.character(min(eu27_panel$date)), "to",
    as.character(max(eu27_panel$date)), "\n")
print(head(eu27_panel %>% 
             dplyr::select(date, price, log_return), 4))

#Merge Data
var_data_raw <- eu27_panel %>%
  dplyr::select(date, log_return) %>%
  dplyr::left_join(
    epu_semi %>% dplyr::select(date, epu),
    by = "date"
  ) %>%
  dplyr::mutate(
    log_epu   = log(epu),
    d_log_epu = log_epu - dplyr::lag(log_epu)
  ) %>%
  dplyr::filter(!is.na(log_return),
                !is.na(d_log_epu))

cat("Date range:", as.character(min(eu27_panel$date)), "to",
    as.character(max(eu27_panel$date)), "\n")

cat("Overlapping dates:", sum(eu27_panel$date %in% epu_semi$date), "\n")

var_data <- data.frame(
  log_return = as.numeric(var_data_raw$log_return),
  d_log_epu  = as.numeric(var_data_raw$d_log_epu)
)

cat("\nFinal var_data rows:", nrow(var_data), "\n")
cat("NA count:", sum(is.na(var_data)), "\n")

#VAR Estimation and IRf
if (nrow(var_data) >= 10) {
  
  var_model <- VAR(var_data, p = 1, type = "const")
  cat("VAR(1) estimated successfully\n")
  
  var_irf <- irf(var_model,
                 impulse  = "d_log_epu",
                 response = "log_return",
                 n.ahead  = H,
                 boot     = TRUE,
                 runs     = 500,
                 ci       = 0.95,
                 ortho    = TRUE)
  
  cat("VAR IRF computed successfully\n")
  
  
  var_irf_mean <- as.numeric(var_irf$irf$d_log_epu)[1:(H+1)]
  var_irf_lo   <- as.numeric(var_irf$Lower$d_log_epu)[1:(H+1)]
  var_irf_hi   <- as.numeric(var_irf$Upper$d_log_epu)[1:(H+1)]
  var_horizons <- 0:H
  
  print(round(data.frame(
    Horizon = var_horizons,
    Mean    = var_irf_mean,
    Lower   = var_irf_lo,
    Upper   = var_irf_hi), 4))
  
} else {
  cat("ERROR: Still too few rows —", 
      nrow(var_data), "rows\n")
  cat("Check date overlap:",
      sum(eu27_panel$date %in% epu_semi$date), "\n")
}

#VAR and IRF Overlay
horizons     <- 0:H
var_horizons <- 0:H

ylim_comp <- range(c(lp_ci_lo,  lp_ci_hi,
                     var_irf_lo, var_irf_hi),
                   na.rm = TRUE) * 1.2

par(mfrow = c(1, 1), mar = c(5, 5, 4, 2))

plot(horizons, lp_irf,
     type  = "l",
     col   = "steelblue",
     lwd   = 2.5,
     ylim  = ylim_comp,
     xlab  = "Horizon",
     ylab  = "Response of Log Return",
     main  = "LP vs VAR Impulse Response: EPU Shock \u2192 EU27 Electricity Price Returns",
     xaxt  = "n")

axis(1, at = 0:H, labels = paste0("h=", 0:H))
grid(col = "lightgrey", lty = "dotted")
abline(h = 0, col = "black", lty = 1, lwd = 1)
abline(v = 0, col = "grey60", lty = 3, lwd = 1)

polygon(c(horizons, rev(horizons)),
        c(lp_ci_hi, rev(lp_ci_lo)),
        col    = adjustcolor("steelblue", alpha.f = 0.12),
        border = NA)
lines(horizons, lp_ci_hi,
      col = "steelblue", lty = 2, lwd = 1.2)
lines(horizons, lp_ci_lo,
      col = "steelblue", lty = 2, lwd = 1.2)
lines(horizons, lp_irf,
      col = "steelblue", lwd = 2.5)

sig_h <- which(lp_ci_lo > 0 | lp_ci_hi < 0) - 1
if (length(sig_h) > 0) {
  points(sig_h, lp_irf[sig_h + 1],
         pch = 19, col = "steelblue", cex = 1.3)
}

polygon(c(var_horizons, rev(var_horizons)),
        c(var_irf_hi, rev(var_irf_lo)),
        col    = adjustcolor("firebrick", alpha.f = 0.10),
        border = NA)
lines(var_horizons, var_irf_hi,
      col = "firebrick", lty = 2, lwd = 1.2)
lines(var_horizons, var_irf_lo,
      col = "firebrick", lty = 2, lwd = 1.2)
lines(var_horizons, var_irf_mean,
      col = "firebrick", lwd = 2.5)

# VAR significant horizons
sig_var <- which(var_irf_lo > 0 | var_irf_hi < 0) - 1
if (length(sig_var) > 0) {
  points(sig_var, var_irf_mean[sig_var + 1],
         pch = 17, col = "firebrick", cex = 1.3)
}

legend("bottomright",
       legend = c("LP-IRF (NW bands)",
                  "VAR-IRF (bootstrap bands)",
                  "LP significant",
                  "VAR significant"),
       col    = c("steelblue", "firebrick",
                  "steelblue", "firebrick"),
       lty    = c(1, 1, NA, NA),
       pch    = c(NA, NA, 19, 17),
       lwd    = c(2.5, 2.5, NA, NA),
       bty    = "n", cex = 0.85)

#Section IV: Random Forest
library(randomForest)
library(quantmod)
library(ggplot2)
library(dplyr)
library(knitr)
library(kableExtra)
set.seed(1234)

#Loading Macro Controls
getSymbols(c(
  "PNGASEUUSDM",  
  "POILBREUSDM", 
  "CP0000EZ19M086NEST", 
  "DEUPROINDMISMEI"      
), src  = "FRED",
from = "2007-01-01",
to   = "2025-12-31")

to_semi <- function(xts_obj, name) {
  monthly <- to.monthly(xts_obj, OHLC = FALSE)
  
  df <- data.frame(date  = as.Date(index(monthly)),
                   value = as.numeric(monthly),
                   stringsAsFactors = FALSE)
  colnames(df)[2] <- name
  
  df$year     <- as.integer(format(df$date, "%Y"))
  df$month_n  <- as.integer(format(df$date, "%m"))
  df$semester <- ifelse(df$month_n <= 6, "S1", "S2")
  
  df_agg <- aggregate(df[[name]],
                      by  = list(year = df$year, semester = df$semester),
                      FUN = mean, na.rm = TRUE)
  colnames(df_agg) <- c("year", "semester", name)
  
  df_agg$date <- as.Date(paste0(df_agg$year, "-",
                                ifelse(df_agg$semester == "S1", "01", "07"), "-01"))
  
  result <- df_agg[, c("date", name)]
  result <- result[order(result$date), ]
  rownames(result) <- NULL
  
  cat(sprintf("%s: %d rows | %s to %s | NAs: %d\n",
              name, nrow(result),
              as.character(min(result$date)), as.character(max(result$date)),
              sum(is.na(result[[name]]))))
  return(result)
}

gas_semi    <- to_semi(PNGASEUUSDM,        "eu_gas")
brent_semi  <- to_semi(POILBREUSDM,        "brent")
cpi_semi    <- to_semi(CP0000EZ19M086NEST, "cpi")
indpro_semi <- to_semi(DEUPROINDMISMEI,    "indpro")

cat("\nEU gas sample:\n");   print(head(gas_semi,    4))
cat("\nBrent sample:\n");    print(head(brent_semi,  4))
cat("\nCPI sample:\n");      print(head(cpi_semi,    4))
cat("\nINDPRO sample:\n");   print(head(indpro_semi, 4))

cat("\npanel_lp date class:", class(panel_lp$date), "\n")
cat("panel_lp date sample:\n")
print(head(unique(panel_lp$date), 6))

#Overlap
cat("\nOverlap counts:\n")
cat("EU gas:", sum(gas_semi$date    %in% panel_lp$date), "\n")
cat("Brent:",  sum(brent_semi$date  %in% panel_lp$date), "\n")
cat("CPI:",    sum(cpi_semi$date    %in% panel_lp$date), "\n")
cat("INDPRO:", sum(indpro_semi$date %in% panel_lp$date), "\n")


#RF Panel Dataset
rf_panel <- panel_lp %>%
  dplyr::select(geo, date, log_return, epu,
                d_log_epu, l1_return, l2_return) %>%
  dplyr::left_join(gas_semi,    by = "date") %>%
  dplyr::left_join(brent_semi,  by = "date") %>%
  dplyr::left_join(cpi_semi,    by = "date") %>%
  dplyr::left_join(indpro_semi, by = "date") %>%
  dplyr::arrange(geo, date) %>%
  dplyr::group_by(geo) %>%
  dplyr::mutate(
    d_gas    = log(eu_gas) - dplyr::lag(log(eu_gas)),
    d_brent  = log(brent)  - dplyr::lag(log(brent)),
    d_cpi    = log(cpi)    - dplyr::lag(log(cpi)),
    d_indpro = log(indpro) - dplyr::lag(log(indpro)),
    abs_return = abs(log_return),
    vol_regime = ifelse(
      abs_return >= quantile(abs_return, 0.67, na.rm = TRUE),
      "High", "Low"
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::filter(!is.na(d_gas),
                !is.na(d_brent),
                !is.na(d_cpi),
                !is.na(d_indpro),
                !is.na(d_log_epu))

rf_panel$vol_regime <- as.factor(rf_panel$vol_regime)

#Train/test Split
# Pre-crisis = train, Post-2021 crisis = test
SPLIT_DATE <- as.Date("2021-01-01")

train_data <- rf_panel %>%
  dplyr::filter(date < SPLIT_DATE) %>%
  dplyr::select(vol_regime, d_log_epu, l1_return,
                l2_return, d_gas, d_brent,
                d_cpi, d_indpro) %>%
  na.omit()

test_data <- rf_panel %>%
  dplyr::filter(date >= SPLIT_DATE) %>%
  dplyr::select(vol_regime, d_log_epu, l1_return,
                l2_return, d_gas, d_brent,
                d_cpi, d_indpro) %>%
  na.omit()


#Baseline RF Model
set.seed(1234)
rf_baseline <- randomForest(
  vol_regime ~ .,
  data       = train_data,
  ntree      = 500,
  mtry       = 2,
  importance = TRUE
)

print(rf_baseline)

#Baseline accuracy
rf_pred_base <- predict(rf_baseline, newdata = test_data)
conf_base    <- table(Predicted = rf_pred_base,
                      Actual    = test_data$vol_regime)
acc_base     <- sum(diag(conf_base)) / sum(conf_base)

cat("\nBaseline Confusion Matrix:\n")
print(conf_base)
cat("Baseline Accuracy:", round(acc_base, 4), "\n")

#Tuning: OOB error over mtry
n_feat     <- ncol(train_data) - 1
oob.values <- vector(length = n_feat)

for (i in 1:n_feat) {
  temp.model   <- randomForest(
    vol_regime ~ .,
    data  = train_data,
    ntree = 500,
    mtry  = i
  )
  oob.values[i] <- temp.model$err.rate[500, "OOB"]
}

cat("\nOOB error by mtry:\n")
print(cbind(mtry = 1:n_feat,
            OOB_Error = round(oob.values, 4)))

plot(oob.values,
     col  = "red",
     type = "b",
     xlab = "mtry",
     ylab = "OOB Error Rate",
     main = "RF Tuning: OOB Error Rate by mtry\nEU27 Electricity Volatility Regime")
abline(v   = which.min(oob.values),
       col = "blue", lty = 2)

best_mtry <- which.min(oob.values)
cat("Best mtry by OOB:", best_mtry, "\n")

#Unweighted RF
set.seed(1234)
rf_final <- randomForest(
  vol_regime ~ .,
  data       = train_data,
  ntree      = 500,
  mtry       = best_mtry,
  importance = TRUE
)

print(rf_final)

rf_pred_final <- predict(rf_final, newdata = test_data)
conf_final    <- table(Predicted = rf_pred_final,
                       Actual    = test_data$vol_regime)
acc_final     <- sum(diag(conf_final)) / sum(conf_final)   

cat("\nFinal Unweighted Confusion Matrix:\n")
print(conf_final)
cat("Final Unweighted Accuracy:", round(acc_final, 4), "\n")

acc_unweighted  <- acc_final
conf_unweighted <- conf_final
pred_unweighted <- rf_pred_final

#Revised RF
set.seed(1234)

high_idx   <- which(train_data$vol_regime == "High")
low_idx    <- which(train_data$vol_regime == "Low")

cat("Original training set:\n")
cat("High:", length(high_idx), "\n")
cat("Low:",  length(low_idx),  "\n")

n_high     <- length(high_idx)
low_sample <- sample(low_idx, size = n_high, replace = FALSE)

train_balanced <- train_data[c(high_idx, low_sample), ]
train_balanced <- train_balanced[sample(nrow(train_balanced)), ]  

cat("\nBalanced training set:\n")
cat("High:", sum(train_balanced$vol_regime == "High"), "\n")
cat("Low:",  sum(train_balanced$vol_regime == "Low"),  "\n")

#Retuning mtry
n_feat         <- ncol(train_balanced) - 1
oob.values_bal <- vector(length = n_feat)

for (i in 1:n_feat) {
  temp.model        <- randomForest(
    vol_regime ~ .,
    data  = train_balanced,
    ntree = 500,
    mtry  = i
  )
  oob.values_bal[i] <- temp.model$err.rate[500, "OOB"]
}

cat("\nOOB error by mtry (balanced):\n")
print(cbind(mtry      = 1:n_feat,
            OOB_Error = round(oob.values_bal, 4)))

plot(oob.values_bal,
     col  = "red",
     type = "b",
     xlab = "mtry",
     ylab = "OOB Error Rate",
     main = "RF Tuning (Balanced): OOB Error Rate by mtry")
abline(v   = which.min(oob.values_bal),
       col = "blue", lty = 2)

best_mtry_bal <- which.min(oob.values_bal)
cat("Best mtry (balanced):", best_mtry_bal, "\n")

#Final Balanced RF Model
set.seed(1234)
rf_final_bal <- randomForest(
  vol_regime ~ .,
  data       = train_balanced,
  ntree      = 500,
  mtry       = best_mtry_bal,
  importance = TRUE
)

print(rf_final_bal)

#Evaluate on Test Set
rf_pred_bal  <- predict(rf_final_bal, newdata = test_data)
conf_bal     <- table(Predicted = rf_pred_bal,
                      Actual    = test_data$vol_regime)
acc_bal      <- sum(diag(conf_bal)) / sum(conf_bal)

#Balanced accuracy metrics
sens_bal <- conf_bal["High", "High"] /
  sum(conf_bal[, "High"])
spec_bal <- conf_bal["Low",  "Low"]  /
  sum(conf_bal[, "Low"])
bal_acc  <- (sens_bal + spec_bal) / 2

cat("\nFinal Confusion Matrix (Balanced RF):\n")
print(conf_bal)
cat("Overall Accuracy:  ", round(acc_bal,  4), "\n")
cat("Sensitivity (High):", round(sens_bal, 4), "\n")
cat("Specificity (Low): ", round(spec_bal, 4), "\n")
cat("Balanced Accuracy: ", round(bal_acc,  4), "\n")


#Variable Importance
imp_bal    <- importance(rf_final_bal)
imp_sorted <- imp_bal[order(imp_bal[, "MeanDecreaseAccuracy"],
                            decreasing = TRUE), ]

cat("\nVariable Importance (Balanced RF, sorted by MDA):\n")
print(round(imp_sorted, 4))

varImpPlot(rf_final_bal,
           main = "Variable Importance: EU27 Electricity Volatility Regime",
           col  = "steelblue",
           pch  = 19)

#Partial Dependence Plots
# Identify top 2 by MDA
top2 <- rownames(imp_sorted)[1:2]
cat("Top 2 predictors:", top2, "\n")

par(mfrow = c(1, 2), mar = c(5, 4, 4, 2))

partialPlot(rf_final_bal,
            pred.data   = as.data.frame(train_balanced),
            x.var       = top2[1],
            which.class = "High",
            main  = paste0("PDP: ", top2[1],
                           "\n\u2192 P(High Volatility)"),
            xlab  = top2[1],
            ylab  = "Log-Odds P(High Regime)",
            col   = "steelblue",
            lwd   = 2)
abline(h = 0, lty = 2, col = "grey50")
grid(col = "lightgrey", lty = "dotted")

partialPlot(rf_final_bal,
            pred.data   = as.data.frame(train_balanced),
            x.var       = top2[2],
            which.class = "High",
            main  = paste0("PDP: ", top2[2],
                           "\n\u2192 P(High Volatility)"),
            xlab  = top2[2],
            ylab  = "Log-Odds P(High Regime)",
            col   = "firebrick",
            lwd   = 2)
abline(h = 0, lty = 2, col = "grey50")
grid(col = "lightgrey", lty = "dotted")

par(mfrow = c(1, 1))

#Comparison Table
# Naive benchmark
naive_pred <- factor(
  ifelse(abs(test_data$l1_return) >= median(abs(train_data$l1_return)), "High", "Low"),
  levels = c("High", "Low"))
naive_conf <- table(naive_pred, test_data$vol_regime)
naive_acc  <- mean(naive_pred == test_data$vol_regime)
naive_sens <- naive_conf["High", "High"] / sum(naive_conf[, "High"])
naive_spec <- naive_conf["Low",  "Low"]  / sum(naive_conf[, "Low"])
naive_bal  <- (naive_sens + naive_spec) / 2

# Majority class benchmark
maj_acc <- sum(test_data$vol_regime == "Low") / nrow(test_data)

#Unweighted RF
unw_sens    <- 0       
unw_spec    <- 1
unw_bal     <- 0.5

comparison_table <- data.frame(
  Model = c(
    "RF: Downsampled Balanced",
    "RF: Unweighted (baseline)",
    "Naive",
    "Majority Class"
  ),
  N_Train = c(
    nrow(train_balanced),
    nrow(train_data),
    NA, NA
  ),
  Accuracy = round(c(
    acc_bal, acc_final, naive_acc, maj_acc), 4),
  Sensitivity = round(c(
    sens_bal, unw_sens, naive_sens, 0), 4),
  Specificity = round(c(
    spec_bal, unw_spec, naive_spec, 1), 4),
  Balanced_Acc = round(c(
    bal_acc, unw_bal, naive_bal, 0.5), 4),
  stringsAsFactors = FALSE
)

print(comparison_table, row.names = FALSE)

comp_out <- kable(comparison_table,
                  caption   = "RF Classification Performance: Post-2021 Test Set",
                  digits    = 4,
                  align     = c("l", "c", "r", "r", "r", "r"),
                  col.names = c("Model", "N Train", "Accuracy",
                                "Sensitivity", "Specificity",
                                "Balanced Accuracy"),
                  format    = "html") %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered"),
    full_width        = FALSE,
    font_size         = 13) %>%
  row_spec(1, bold = TRUE, background = "#fff3cd")

print(comp_out)

#Rolling Window Cross Validation Table
cat("\n--- Rolling Window Cross-Validation ---\n")

windows <- list(
  list(train_end = as.Date("2013-01-01"),
       test_end  = as.Date("2015-01-01"),
       label     = "2007–2012 / 2013–2014"),
  list(train_end = as.Date("2015-01-01"),
       test_end  = as.Date("2017-01-01"),
       label     = "2007–2014 / 2015–2016"),
  list(train_end = as.Date("2017-01-01"),
       test_end  = as.Date("2019-01-01"),
       label     = "2007–2016 / 2017–2018"),
  list(train_end = as.Date("2019-01-01"),
       test_end  = as.Date("2021-01-01"),
       label     = "2007–2018 / 2019–2020"),
  list(train_end = as.Date("2021-01-01"),
       test_end  = as.Date("2023-01-01"),
       label     = "2007–2020 / 2021–2022 (Crisis)")
)

cv_results <- list()

for (w in windows) {
  
  w_train_full <- rf_panel %>%
    dplyr::filter(date < w$train_end) %>%
    dplyr::select(vol_regime, d_log_epu, l1_return, l2_return,
                  d_gas, d_brent, d_cpi, d_indpro) %>%
    na.omit()
  
  w_test <- rf_panel %>%
    dplyr::filter(date >= w$train_end, date < w$test_end) %>%
    dplyr::select(vol_regime, d_log_epu, l1_return, l2_return,
                  d_gas, d_brent, d_cpi, d_indpro) %>%
    na.omit()

if (nrow(w_train_full) < 40 | nrow(w_test) < 5) {
  cat(sprintf("Skipping %s — insufficient data\n", w$label))
  next
}

w_high <- which(w_train_full$vol_regime == "High")
w_low  <- which(w_train_full$vol_regime == "Low")
w_n    <- min(length(w_high), length(w_low))

if (w_n < 10) {
  cat(sprintf("Skipping %s — too few High obs\n", w$label))
  next
}

set.seed(1234)
w_train <- w_train_full[c(
  sample(w_high, w_n),
  sample(w_low,  w_n)
), ]

set.seed(1234)
w_rf <- randomForest(
  vol_regime ~ .,
  data  = w_train,
  ntree = 500,
  mtry  = best_mtry_bal
)

w_pred   <- predict(w_rf, newdata = w_test)
w_actual <- w_test$vol_regime

w_conf   <- table(Predicted = w_pred, Actual = w_actual)
w_acc    <- sum(diag(w_conf)) / sum(w_conf)

w_sens <- tryCatch(
  w_conf["High", "High"] / sum(w_conf[, "High"]),
  error = function(e) NA)
w_spec <- tryCatch(
  w_conf["Low", "Low"] / sum(w_conf[, "Low"]),
  error = function(e) NA)
w_bal  <- mean(c(w_sens, w_spec), na.rm = TRUE)

w_pred_n   <- as.numeric(w_pred)   - 1
w_actual_n <- as.numeric(w_actual) - 1
w_rmse     <- sqrt(mean((w_pred_n - w_actual_n)^2))
w_mae      <- mean(abs(w_pred_n - w_actual_n))

cv_results[[w$label]] <- data.frame(
  Window = w$label,
                                 N_Train      = nrow(w_train),
                                 N_Test       = nrow(w_test),
                                 Accuracy     = round(w_acc,  4),
                                 Sensitivity  = round(w_sens, 4),
                                 Specificity  = round(w_spec, 4),
                                 Balanced_Acc = round(w_bal,  4),
                                 RMSE         = round(w_rmse, 4),
                                 MAE          = round(w_mae,  4),
                                 stringsAsFactors = FALSE
)

cat(sprintf("Window: %s | Bal.Acc = %.4f | RMSE = %.4f | MAE = %.4f\n",
            w$label, w_bal, w_rmse, w_mae))
}

cv_df <- do.call(rbind, cv_results)
rownames(cv_df) <- NULL

cat("\nRolling CV Results:\n")
print(cv_df, row.names = FALSE)

#Table
cv_out <- kable(cv_df,
                caption   = "Rolling Window CV: RF Volatility Regime Classification",
                digits    = 4,
                align     = c("l", "c", "c", "r", "r", "r", "r", "r", "r"),
                col.names = c("Training / Test Window", "N Train",
                              "N Test", "Accuracy", "Sensitivity",
                              "Specificity", "Balanced Acc",
                              "RMSE", "MAE"),
                format    = "html") %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "bordered",
                          "condensed"),
    full_width        = FALSE,
    font_size         = 12) %>%
  row_spec(which(grepl("Crisis", cv_df$Window)),
           bold = TRUE, background = "#fff3cd")

print(cv_out) 
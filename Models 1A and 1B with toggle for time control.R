#  Models 1A and 1B + sensitivity forest plot
#
#   Model 1A : coverage in the same survey
#   Model 1B : coverage 12 months earlier
#   1A and 1B are identical except for the lag. Time is controlled in ONE way for both,
#   set by TIME_ADJ below. The two time controls differ ONLY in whether year is linear
#   or categorical; both include Season and coverage x Season:
#     "linear"      : Total_Count ~ coverage_z * Season + Year_z +
#                     (1 + coverage_z | Zone) + (1 | Zone_Survey) + offset(log(Track_km))
#                     (year as a numeric, linear trend)
#     "categorical" : Total_Count ~ coverage_z * Season + Year_f +
#                     (1 + coverage_z | Zone) + (1 | Zone_Survey) + offset(log(Track_km))
#                     (calendar year as a factor: one fixed effect per year, no linearity assumed)
#     "none"        : Total_Count ~ coverage_z * Season +
#                     (1 + coverage_z | Zone) + (1 | Zone_Survey) + offset(log(Track_km))
#                     (no term for time; Season main effect only)
#
# Figure: (A) Model 1A fitted values, (B) Model 1B fitted values (posterior mean and
# 95% CrI by season), (C) forest plot of the % change in dogs/km per +10 percentage
# points for every sensitivity scenario:
#   1A : all 12 zones; central six zones
#   1B : all 12 / central six  x  no imputation / imputed pre-programme coverage of 0%, 5%, 10%
# Pre-programme imputation applies to 1B only (1A has no lag).
# Peripheral zones are never imputed. 
#


library(brms)
library(dplyr)
library(ggplot2)
if (!requireNamespace("patchwork", quietly = TRUE))
  stop("Please install.packages('patchwork') for the combined figure.")
library(patchwork)

raw_data <- Dehradun_data_final # make sure to use the tab with no averages
dir.create("fits", showWarnings = FALSE)

# ---- Settings ----
PROGRAMME_START <- as.Date("2016-11-01")
IMPUTE_VALUES <- c(zero = 0, five = 0.05, ten = 0.10)
ITER <- 8000; WARMUP <- 4000          
FAMILY <- poisson(link = "log")
RUN_IMPUTATION <- TRUE   # FALSE skips the 0/5/10% imputed scenarios
TIME_ADJ <- "linear"  # "linear" (numeric year), "categorical" (year as factor) or "none"
stopifnot(TIME_ADJ %in% c("linear", "categorical", "none"))
PANEL_B_IMPUTE <- "none"              # which 1B scenario is plotted in panel B
RAW_COUNT_COL <- "Total Count"
TRACK_KM_COL  <- "Surveyed Track Length"
DATE_COL      <- "Date"
KNOWN_COL     <- "Total Known"   # dogs of known sterilisation status (denominator of % Total Sterilized)

# ---- 1. Data ----
required <- c(RAW_COUNT_COL, TRACK_KM_COL, DATE_COL, KNOWN_COL, "% Total Sterilized", "Zone", "Season")
missing <- setdiff(required, names(raw_data))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

full_data <- raw_data %>%
  mutate(
    Total_Count = as.numeric(.data[[RAW_COUNT_COL]]),
    Track_km = as.numeric(.data[[TRACK_KM_COL]]),
    SurveyDate = as.Date(.data[[DATE_COL]]),
    Ster = as.numeric(`% Total Sterilized`),
    Known = as.numeric(.data[[KNOWN_COL]]),
    Zone = factor(Zone),
    Season = factor(Season, levels = c("May/June", "October"))
  ) %>%
  filter(complete.cases(Total_Count, Track_km, SurveyDate, Ster, Known, Zone, Season), Track_km > 0) %>%
  mutate(SurveyYear = as.integer(format(SurveyDate, "%Y")),
         SurveyPeriod = paste(Season, SurveyYear),
         Zone_Survey = paste(Zone, SurveyPeriod))

if (any(full_data$Total_Count < 0 | full_data$Total_Count != floor(full_data$Total_Count)))
  stop("Total_Count must be non-negative integers.")
if (any(full_data$Ster < 0 | full_data$Ster > 1)) stop("Ster must be a proportion (0-1).")

first_period <- full_data$SurveyPeriod[which.min(full_data$SurveyDate)]
central_zones <- unique(as.character(full_data$Zone[full_data$SurveyPeriod == first_period]))
message("Baseline round: ", first_period, " | central zones: ", paste(central_zones, collapse = ", "))

# 12-month lag (same zone, same season, previous year). Coverage is pooled over the
# rows of that zone-survey and weighted by dogs of KNOWN sterilisation status
# (sum of sterilised / sum of known), the same denominator as "% Total Sterilized".
lag_tab <- full_data %>%
  group_by(Zone, Season, SurveyYear) %>%
  summarise(Ster_prev = if (sum(Known) > 0) sum(Ster * Known) / sum(Known)
                        else NA_real_, .groups = "drop") %>%
  mutate(SurveyYear = SurveyYear + 1L)
data_lag <- full_data %>%
  left_join(lag_tab, by = c("Zone", "Season", "SurveyYear")) %>%
  rename(Ster_lag12 = Ster_prev)

eligible <- with(data_lag, is.na(Ster_lag12) & as.character(Zone) %in% central_zones &
                   (SurveyDate - 365) < PROGRAMME_START)
message(sum(eligible), " rows are eligible for pre-programme imputation (central zones only).")

add_year <- function(d) {
  d$Year_num <- as.numeric(d$SurveyDate) / 365.25
  d$Year_z <- (d$Year_num - mean(d$Year_num)) / sd(d$Year_num)   # standardised on rows used
  d$Year_f <- factor(format(d$SurveyDate, "%Y"))                 # calendar year as a factor
  d
}

make_1A_data <- function(central) {
  d <- full_data
  if (central) d <- d %>% filter(as.character(Zone) %in% central_zones)
  d <- d %>% mutate(SurveyPeriod = factor(SurveyPeriod), Zone_Survey = factor(Zone_Survey)) %>%
    droplevels()
  ctr <- mean(d$Ster); s <- sd(d$Ster)
  d$Ster_z <- (d$Ster - ctr) / s
  d <- add_year(d)
  list(data = d, center = ctr, sd = s)
}

make_1B_data <- function(central, impute_value = NA_real_) {
  d <- data_lag
  d$Imputed <- FALSE
  if (!is.na(impute_value)) {
    d$Ster_lag12[eligible] <- impute_value
    d$Imputed[eligible] <- TRUE
  }
  d <- d %>% filter(!is.na(Ster_lag12))
  if (central) d <- d %>% filter(as.character(Zone) %in% central_zones)
  d <- d %>% mutate(SurveyPeriod = factor(SurveyPeriod), Zone_Survey = factor(Zone_Survey)) %>%
    droplevels()
  ctr <- mean(d$Ster_lag12); s <- sd(d$Ster_lag12)
  d$Ster_lag12_z <- (d$Ster_lag12 - ctr) / s
  d <- add_year(d)
  list(data = d, center = ctr, sd = s)
}

# ---- 2. Fit functions (cached) ----
priors <- c(prior(normal(0, 2), class = Intercept), prior(normal(0, 1), class = b),
            prior(exponential(1), class = sd), prior(lkj(2), class = cor))

# One fitting function for both models; the exposure is the only difference between 1A and 1B
fit_model <- function(d, expo_z, name) {
  rhs <- switch(TIME_ADJ,
    linear      = paste0(expo_z, " * Season + Year_z"),
    categorical = paste0(expo_z, " * Season + Year_f"),
    none        = paste0(expo_z, " * Season"))
  f <- bf(as.formula(paste0("Total_Count ~ ", rhs, " + (1 + ", expo_z, " | Zone)",
                            " + (1 | Zone_Survey) + offset(log(Track_km))")))
  brm(f, data = d, family = FAMILY, prior = priors,
      chains = 4, cores = 4, iter = ITER, warmup = WARMUP,
      control = list(adapt_delta = 0.99, max_treedepth = 12),
      save_pars = save_pars(all = TRUE), seed = 123,
      file = file.path("fits", paste0(name, "_", TIME_ADJ)), file_refit = "on_change")
}
fit_1A <- function(d, name) fit_model(d, "Ster_z", name)
fit_1B <- function(d, name) fit_model(d, "Ster_lag12_z", name)

# ---- 3. Effect summaries (% change in dogs/km per +10 percentage points) ----
summarise_effect <- function(beta, season, step)
  { rr <- exp(beta * step); pct <- 100 * (rr - 1)
    data.frame(Season = season, RR_mean = mean(rr),
               RR_lower = unname(quantile(rr, 0.025)), RR_upper = unname(quantile(rr, 0.975)),
               Pct_mean = mean(pct), Pct_lower = unname(quantile(pct, 0.025)),
               Pct_upper = unname(quantile(pct, 0.975)), P_negative = mean(beta < 0)) }

effects_for <- function(model, expo_z, sd_expo, label, model_id, zones, impute) {
  d <- as_draws_df(model); step <- 0.10 / sd_expo
  mn <- paste0("b_", expo_z); it <- paste0("b_", expo_z, ":SeasonOctober")
  stopifnot(all(c(mn, it) %in% names(d)))
  bind_rows(summarise_effect(d[[mn]], "May/June", step),
            summarise_effect(d[[mn]] + d[[it]], "October", step)) %>%
    mutate(Scenario = label, Model = model_id, Zones = zones, Imputation = impute, .before = 1)
}


# ---- 4. Fit all scenarios ----
fits <- list(); effects <- list(); conv <- list()

for (central in c(FALSE, TRUE)) {
  zl <- ifelse(central, "Central six zones", "All 12 zones")
  zk <- ifelse(central, "central", "all")

  # Model 1A
  a <- make_1A_data(central)
  m <- fit_1A(a$data, paste0("m1A_", zk))
  fits[[paste0("1A_", zk)]] <- list(model = m, info = a)
  effects[[length(effects) + 1]] <-
    effects_for(m, "Ster_z", a$sd, paste("1A:", zl), "1A", zl, "n/a (no lag)")

  # Model 1B: no imputation + each imputed value
  scen <- c(list(none = NA_real_), if (RUN_IMPUTATION) as.list(IMPUTE_VALUES))
  for (nm in names(scen)) {
    b <- make_1B_data(central, scen[[nm]])
    m <- fit_1B(b$data, paste0("m1B_", zk, "_", nm))
    fits[[paste0("1B_", zk, "_", nm)]] <- list(model = m, info = b)
    imp_label <- ifelse(is.na(scen[[nm]]), "No imputation",
                        sprintf("Imputed %.0f%%", 100 * scen[[nm]]))
    effects[[length(effects) + 1]] <-
      effects_for(m, "Ster_lag12_z", b$sd, paste0("1B: ", zl, ", ", tolower(imp_label)),
                  "1B", zl, imp_label)
  }
}

effect_all <- bind_rows(effects)
print(effect_all %>% select(Scenario, Season, Pct_mean, Pct_lower, Pct_upper, P_negative))
write.csv(effect_all, "Primary_models_sensitivity_effects.csv", row.names = FALSE)

# Convergence summary for every fit (R-hat, effective sample size, divergences)
conv_tab <- bind_rows(lapply(names(fits), function(nm) {
  m <- fits[[nm]]$model; np <- nuts_params(m)
  data.frame(Fit = nm, N = nrow(m$data),
             max_Rhat = max(rhat(m), na.rm = TRUE),
             min_Neff_ratio = min(neff_ratio(m), na.rm = TRUE),
             divergences = sum(np$Value[np$Parameter == "divergent__"]))
}))
print(conv_tab)
write.csv(conv_tab, "Primary_models_convergence.csv", row.names = FALSE)
if (any(conv_tab$max_Rhat > 1.01 | conv_tab$divergences > 0))
  warning("Some fits have R-hat > 1.01 or divergences: inspect before using the figure. ",
          "If the NB shape is unbounded, set FAMILY <- poisson(link = 'log').")

# ---- 5. Fitted-value panels (posterior mean and 95% CrI, by season) ----
# Predictions are population-level (re_formula = NA); for 1A they are averaged over
# year effects within each season (categorical year); 1B is handled the same way.
ND <- 2000   # posterior draws used for predictions

# Population-level predictions (re_formula = NA).
#  TIME_ADJ = "linear" / "none": at the mean survey date (Year_z = 0), one line per season.
#  TIME_ADJ = "categorical"    : averaged (equal weight) over the year levels, one line per season.
pred_fit <- function(m, d, xvar, zvar, ctr, s) {
  xs <- seq(min(d[[xvar]]), max(d[[xvar]]), length.out = 100)
  zone1 <- factor(levels(d$Zone)[1], levels = levels(d$Zone))
  zs1 <- factor(levels(d$Zone_Survey)[1], levels = levels(d$Zone_Survey))
  if (TIME_ADJ %in% c("linear", "none")) {   # Year_z = 0 is ignored when the formula has no Year_z
    grid <- expand.grid(x = xs, Season = levels(d$Season)) %>%
      mutate(Season = factor(Season, levels = levels(d$Season)),
             Year_z = 0, Track_km = 1, Zone = zone1, Zone_Survey = zs1)
    grid[[zvar]] <- (grid$x - ctr) / s
    pr <- posterior_epred(m, newdata = grid, re_formula = NA, ndraws = ND)
    return(data.frame(x = grid$x, Season = grid$Season, mean = colMeans(pr),
                      lower = apply(pr, 2, quantile, 0.025),
                      upper = apply(pr, 2, quantile, 0.975)))
  }
  grid <- expand.grid(x = xs, Season = levels(d$Season), Year_f = levels(d$Year_f)) %>%
    mutate(Season = factor(Season, levels = levels(d$Season)),
           Year_f = factor(Year_f, levels = levels(d$Year_f)),
           Track_km = 1, Zone = zone1, Zone_Survey = zs1)
  grid[[zvar]] <- (grid$x - ctr) / s
  pr <- posterior_epred(m, newdata = grid, re_formula = NA, ndraws = ND)
  cell <- interaction(grid$x, grid$Season, drop = TRUE)
  cm <- sapply(levels(cell), function(l) rowMeans(pr[, cell == l, drop = FALSE]))
  info <- grid[match(levels(cell), as.character(cell)), c("x", "Season")]
  data.frame(x = info$x, Season = info$Season, mean = colMeans(cm),
             lower = apply(cm, 2, quantile, 0.025), upper = apply(cm, 2, quantile, 0.975))
}

fa <- fits[["1A_all"]]
fb <- fits[[paste0("1B_all_", PANEL_B_IMPUTE)]]
pa <- pred_fit(fa$model, fa$info$data, "Ster", "Ster_z", fa$info$center, fa$info$sd)
pb <- pred_fit(fb$model, fb$info$data, "Ster_lag12", "Ster_lag12_z", fb$info$center, fb$info$sd)

ymax <- max(c(fa$info$data$Total_Count / fa$info$data$Track_km,
              fb$info$data$Total_Count / fb$info$data$Track_km), na.rm = TRUE)
season_cols <- c("May/June" = "#D55E00", "October" = "#0072B2")

fit_panel <- function(obs, xvar, pred, xlab, title) {
  ggplot() +
    geom_point(data = obs, aes(x = .data[[xvar]], y = Total_Count / Track_km, colour = Season),
               alpha = 0.3, size = 1.4) +
    geom_ribbon(data = pred, aes(x = x, ymin = lower, ymax = upper, fill = Season), alpha = 0.2) +
    geom_line(data = pred, aes(x = x, y = mean, colour = Season), linewidth = 1) +
    scale_colour_manual(values = season_cols) + scale_fill_manual(values = season_cols) +
    coord_cartesian(ylim = c(0, ymax)) +
    labs(x = xlab, y = "Dogs per km", title = title) +
    theme_classic() + theme(legend.position = "bottom")
}

panel_A <- fit_panel(fa$info$data, "Ster", pa,
                     "Sterilisation proportion (same survey)", "Model 1A")
panel_B <- fit_panel(fb$info$data, "Ster_lag12", pb,
                     "Sterilisation proportion 12 months earlier", "Model 1B")

# ---- 6. Forest plot of all sensitivity scenarios ----
# Order follows the order in which scenarios were fitted (1A all, 1B all..., 1A central, ...)
scen_order <- effect_all %>% distinct(Scenario) %>% pull(Scenario)
scen_order <- c(scen_order[grepl("All 12", scen_order)], scen_order[grepl("Central", scen_order)])
scen_order <- c(scen_order[grepl("^1A", scen_order)], scen_order[grepl("^1B", scen_order)])
forest_df <- effect_all %>% mutate(Scenario = factor(Scenario, levels = rev(unique(scen_order))))

panel_C <- ggplot(forest_df, aes(x = Pct_mean, y = Scenario, colour = Season)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = Pct_lower, xmax = Pct_upper),
                  position = position_dodge(width = 0.6), size = 0.4) +
  scale_colour_manual(values = season_cols) +
  labs(x = "% change in dogs per km per +10 percentage points of sterilisation coverage (95% CrI)",
       y = NULL, title = "Sensitivity analyses") +
  theme_classic() + theme(legend.position = "bottom")

fig <- (panel_A | panel_B) / panel_C +
  plot_layout(heights = c(1, 1.1), guides = "collect") +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
print(fig)
ggsave("Fig_primary_models.pdf", fig, width = 11, height = 11)
ggsave("Fig_primary_models.png", fig, width = 11, height = 11, dpi = 300)




#------------ Table 1 export -------------------#
extract_table2 <- function(model, model_name, exposure, ster_sd,
                           n_periods = NULL, step_pp = 0.10) {
  d    <- as_draws_df(model)
  step <- step_pp / ster_sd                      # +10 pp on the z scale

  main  <- paste0("b_", exposure)                # May/June slope
  inter <- paste0("b_", exposure, ":SeasonOctober")
  zsd   <- paste0("sd_Zone__", exposure)         # between-zone SD of the slope
  stopifnot(all(c(main, inter, zsd) %in% names(d)))

  b_mj     <- d[[main]]
  b_oct    <- d[[main]] + d[[inter]]
  contrast <- d[[inter]] * step                  # log scale, Oct minus May/June
  zone_sd  <- d[[zsd]] * step                    # log scale, per 10 pp

  if (is.null(n_periods) && "Year_f" %in% names(model$data))
    n_periods <- n_distinct(model$data$Year_f)   # number of year levels

  fmt <- function(x, dig = 3)
    sprintf("%.*f (%.*f, %.*f)", dig, mean(x),
            dig, quantile(x, 0.025), dig, quantile(x, 0.975))

  data.frame(
    Model            = model_name,
    October_RR       = fmt(exp(b_oct * step)),
    MayJune_RR       = fmt(exp(b_mj  * step)),
    Season_contrast  = fmt(exp(contrast)),       # ratio of rate ratios
    P_decline_Oct    = round(mean(b_oct < 0), 2),
    P_decline_MayJune = round(mean(b_mj < 0), 2),
    P_contrast_pos   = round(mean(contrast > 0), 2),
    N                = sprintf("%d obs; %d zones; %s",
                               nrow(model$data),
                               n_distinct(model$data$Zone),
                               if (is.null(n_periods)) "NA year levels"
                               else if (is.numeric(n_periods)) paste(n_periods, "year levels")
                               else n_periods),
    Zone_SD_slope    = fmt(zone_sd),
    row.names = NULL
  )
}

# ---- Table 1 export: ALL specifications (10 rows: 2 for Model 1A, 8 for Model 1B) ----
# Percent change in dogs per km per +10 percentage points of coverage, 95% CrI;
# season contrast = October / May/June (ratio of rate ratios); P(decline) = posterior
# probability that the rate ratio is below 1; zone SD on the log scale per +10 pp.
f1 <- function(x) sub("-", "\u2212", sprintf("%+.1f", x))      # signed, with a proper minus
ci_pct <- function(x) sprintf("%s (%s, %s)", f1(mean(x)),
                              f1(unname(quantile(x, 0.025))), f1(unname(quantile(x, 0.975))))
ci_3 <- function(x) sprintf("%.3f (%.3f, %.3f)", mean(x),
                            unname(quantile(x, 0.025)), unname(quantile(x, 0.975)))

time_label <- function(m) switch(TIME_ADJ,
  linear      = "linear year",
  categorical = paste0("categorical year (", n_distinct(m$data$Year_f), " levels)"),
  none        = "no time control")

table1_row <- function(nm) {
  entry <- fits[[nm]]; m <- entry$model
  is_1A <- startsWith(nm, "1A")
  expo  <- if (is_1A) "Ster_z" else "Ster_lag12_z"
  d <- as_draws_df(m); step <- 0.10 / entry$info$sd
  main <- paste0("b_", expo); inter <- paste0("b_", expo, ":SeasonOctober")
  zsd  <- paste0("sd_Zone__", expo)
  stopifnot(all(c(main, inter, zsd) %in% names(d)))
  b_mj <- d[[main]]; b_oct <- d[[main]] + d[[inter]]
  contrast <- d[[inter]] * step
  pct <- function(b) 100 * (exp(b * step) - 1)

  imp_suffix <- sub("^1[AB]_(all|central)_?", "", nm)
  imp_label <- if (is_1A) "n/a (no lag)" else
    c(none = "No imputation", zero = "Imputed 0%", five = "Imputed 5%", ten = "Imputed 10%")[[imp_suffix]]
  n_imp <- if (!is.null(entry$info$data$Imputed)) sum(entry$info$data$Imputed) else 0

  data.frame(
    Model       = if (is_1A) "1A" else "1B",
    Zones       = if (grepl("central", nm)) "Central six zones" else "All 12 zones",
    Imputation  = imp_label,
    October_pct_change = ci_pct(pct(b_oct)),
    MayJune_pct_change = ci_pct(pct(b_mj)),
    Season_contrast    = ci_3(exp(contrast)),
    P_decline_October  = round(mean(b_oct < 0), 2),
    P_decline_MayJune  = round(mean(b_mj < 0), 2),
    N = sprintf("%d obs; %d zones; %s%s", nrow(m$data), n_distinct(m$data$Zone), time_label(m),
                if (n_imp > 0) sprintf("; %d imputed rows", n_imp) else ""),
    Zone_SD_of_coverage_slope = ci_3(d[[zsd]] * step),
    row.names = NULL)
}

imps <- c("none", if (RUN_IMPUTATION) c("zero", "five", "ten"))
row_order <- c("1A_all", "1A_central",
               paste0("1B_all_", imps), paste0("1B_central_", imps))
row_order <- row_order[row_order %in% names(fits)]

table1_all <- bind_rows(lapply(row_order, table1_row))
print(table1_all)
write.csv(table1_all, paste0("Table1_all_specifications_", TIME_ADJ, ".csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# ---- How much exposure variation identifies the coverage slope? (reviewer Major 1d) ----
expo_diag <- function(d, xvar) {
  out <- data.frame(SD_overall = sd(d[[xvar]]),
                    Cor_with_time = cor(d[[xvar]], as.numeric(d$SurveyDate)),
                    R2_on_time_and_season = summary(lm(reformulate(c("Year_num", "Season"), xvar),
                                                       data = d))$r.squared)
  if (TIME_ADJ == "categorical")
    out$SD_within_year <- sd(resid(lm(reformulate(c("Year_f", "Season"), xvar), data = d)))
  out
}
diag_tab <- bind_rows(
  cbind(Model = "1A (same survey)", expo_diag(fits[["1A_all"]]$info$data, "Ster")),
  cbind(Model = "1B (12-month lag)", expo_diag(fits[["1B_all_none"]]$info$data, "Ster_lag12")))
print(diag_tab)
write.csv(diag_tab, paste0("Exposure_diagnostics_", TIME_ADJ, ".csv"), row.names = FALSE)




m <- fits[["1A_all"]]$model
pp_check(m, type = "bars", ndraws = 200)              # observed vs predicted count distribution
pp_check(m, type = "stat", stat = "max", ndraws = 500) # can the model produce counts as extreme as the data?
pp_check(m, type = "stat", stat = "mean", ndraws = 500)


m_b <- fits[["1B_all_none"]]$model
pp_check(m_b, type = "bars", ndraws = 200)              # observed vs predicted count distribution
pp_check(m_b, type = "stat", stat = "max", ndraws = 500) # can the model produce counts as extreme as the data?
pp_check(m_b, type = "stat", stat = "mean", ndraws = 500)

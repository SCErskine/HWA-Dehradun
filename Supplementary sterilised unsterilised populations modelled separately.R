# SUPPLEMENTARY MODELS: sterilised and unsterilised dogs, linear-year control only
#
#   Sterilised_Count   ~ coverage_z * Season + Year_z +
#                        (1 + coverage_z | Zone) + (1 | Zone_Survey) + offset(log(Track_km))
#   Unsterilised_Count ~ same formula
#
# EXPOSURE <- "lag12": coverage 12 months earlier (the Model 1B structure; default)
# EXPOSURE <- "same" : coverage in the same survey (the Model 1A structure)
# Time is controlled with a linear year term (Year_z) and a Season main effect only.
#
# Figure: (A) sterilised dogs per km and (B) unsterilised dogs per km against coverage,
# with the posterior mean and 95% CrI by season (population level, mean survey date).
#
# Caution: coverage is sterilised / known dogs, and the outcomes are the two parts of that
# same population, so these models are partly arithmetic. They show WHERE any change in
# numbers is occurring, not independent evidence of an effect. Associations are not causal.

library(brms)
library(dplyr)
library(ggplot2)
if (!requireNamespace("patchwork", quietly = TRUE))
  stop("Please install.packages('patchwork') for the combined figure.")
library(patchwork)

raw_data <- Dehradun_data_final   # use the tab with no averages
dir.create("fits", showWarnings = FALSE)

# ---- Settings (confirm column names against names(raw_data)) ----
print(names(raw_data))
RAW_COUNT_COL <- "Total Count"            # all dogs counted
TRACK_KM_COL  <- "Surveyed Track Length"
DATE_COL      <- "Date"
KNOWN_COL     <- "Total Known"            # dogs of known sterilisation status
STER_COL      <- "% Total Sterilized"     # sterilised / known, as a proportion
STER_N_COL    <- "Total Sterilized"       # sterilised COUNT; NULL to rebuild as proportion x known
UNSTER_CHECK_COL <- NULL                  # optional: name of an existing unsterilised column, used only as a check
# Unsterilised dogs = total known - total sterilised (coverage is sterilised / known).
EXPOSURE      <- "lag12"                  # "lag12" (1B structure) or "same" (1A structure)
CENTRAL_ONLY  <- FALSE                    # TRUE = original six zones only
IMPUTE_VALUE  <- NA_real_                 # e.g. 0, 0.05 or 0.10 restores early central-zone rows (lag12 only)
PROGRAMME_START <- as.Date("2016-11-01")
ITER <- 8000; WARMUP <- 4000
FAMILY <- poisson(link = "log")           # observation-level random effect handles overdispersion
ND <- 2000                                # posterior draws used for predictions
stopifnot(EXPOSURE %in% c("lag12", "same"))

# ---- 1. Data ----
required <- c(RAW_COUNT_COL, TRACK_KM_COL, DATE_COL, KNOWN_COL, STER_COL, "Zone", "Season")
missing <- setdiff(required, names(raw_data))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
has_ster_n   <- !is.null(STER_N_COL)   && STER_N_COL   %in% names(raw_data)

full_data <- raw_data %>%
  mutate(
    Total_Count = as.numeric(.data[[RAW_COUNT_COL]]),
    Track_km = as.numeric(.data[[TRACK_KM_COL]]),
    SurveyDate = as.Date(.data[[DATE_COL]]),
    Known = as.numeric(.data[[KNOWN_COL]]),
    Ster = as.numeric(.data[[STER_COL]]),
    Zone = factor(Zone),
    Season = factor(Season, levels = c("May/June", "October")),
    Sterilised_Count = if (has_ster_n) as.numeric(.data[[STER_N_COL]]) else round(Ster * Known),
    Unsterilised_Count = Known - Sterilised_Count      # total known - total sterilised
  ) %>%
  filter(complete.cases(Total_Count, Track_km, SurveyDate, Known, Ster, Zone, Season,
                        Sterilised_Count, Unsterilised_Count), Track_km > 0) %>%
  mutate(SurveyYear = as.integer(format(SurveyDate, "%Y")),
         SurveyPeriod = paste(Season, SurveyYear),
         Zone_Survey = paste(Zone, SurveyPeriod))

for (v in c("Sterilised_Count", "Unsterilised_Count"))
  if (any(full_data[[v]] < 0 | full_data[[v]] != floor(full_data[[v]])))
    stop(v, " must be non-negative integers; check the column settings.")
if (any(full_data$Ster < 0 | full_data$Ster > 1)) stop("Ster must be a proportion (0-1).")
# Validity checks: sterilised cannot exceed known, and the proportion should match the counts
if (any(full_data$Unsterilised_Count < 0))
  stop(sum(full_data$Unsterilised_Count < 0), " rows have more sterilised than known dogs; ",
       "check the Total Known and Total Sterilized columns.")
cat("Rows where sterilised / known matches the coverage column (within 0.01): ",
    round(100 * mean(abs(full_data$Sterilised_Count / pmax(full_data$Known, 1) - full_data$Ster) < 0.01 |
                       full_data$Known == 0), 1), "%\n")
if (!is.null(UNSTER_CHECK_COL) && UNSTER_CHECK_COL %in% names(raw_data)) {
  chk <- as.numeric(raw_data[[UNSTER_CHECK_COL]])
  cat("Existing unsterilised column agrees with known - sterilised in ",
      round(100 * mean(chk == (as.numeric(raw_data[[KNOWN_COL]]) - as.numeric(raw_data[[STER_N_COL]])),
                       na.rm = TRUE), 1), "% of rows.\n")
}

first_period <- full_data$SurveyPeriod[which.min(full_data$SurveyDate)]
central_zones <- unique(as.character(full_data$Zone[full_data$SurveyPeriod == first_period]))
message("Baseline round: ", first_period, " | central zones: ", paste(central_zones, collapse = ", "))

# 12-month lag: coverage in the same zone and season one year earlier, pooled and count-weighted
# (same construction as Models 1A and 1B in the main analysis)
lag_tab <- full_data %>%
  group_by(Zone, Season, SurveyYear) %>%
  summarise(Ster_prev = if (sum(Total_Count) > 0) sum(Ster * Total_Count) / sum(Total_Count)
                        else mean(Ster), .groups = "drop") %>%
  mutate(SurveyYear = SurveyYear + 1L)
d <- full_data %>%
  left_join(lag_tab, by = c("Zone", "Season", "SurveyYear")) %>%
  rename(Ster_lag12 = Ster_prev)

if (EXPOSURE == "lag12") {
  expo_var <- "Ster_lag12"; expo_z <- "Ster_lag12_z"
  x_label <- "Sterilisation proportion 12 months earlier"
  d$Imputed <- FALSE
  if (!is.na(IMPUTE_VALUE)) {
    eligible <- is.na(d$Ster_lag12) & as.character(d$Zone) %in% central_zones &
      (d$SurveyDate - 365) < PROGRAMME_START
    d$Ster_lag12[eligible] <- IMPUTE_VALUE
    d$Imputed[eligible] <- TRUE
    message(sum(eligible), " central-zone rows imputed with pre-programme coverage of ", IMPUTE_VALUE)
  }
  n_before <- nrow(d)
  d <- d %>% filter(!is.na(Ster_lag12))
  message(nrow(d), " of ", n_before, " rows have a 12-month lag and are used.")
} else {
  expo_var <- "Ster"; expo_z <- "Ster_z"
  x_label <- "Sterilisation proportion (same survey)"
  d$Imputed <- FALSE
}
if (CENTRAL_ONLY) d <- d %>% filter(as.character(Zone) %in% central_zones)
d <- d %>% mutate(Zone_Survey = factor(Zone_Survey), SurveyPeriod = factor(SurveyPeriod)) %>% droplevels()

ctr <- mean(d[[expo_var]]); sdx <- sd(d[[expo_var]])
d[[expo_z]] <- (d[[expo_var]] - ctr) / sdx
d$Year_num <- as.numeric(d$SurveyDate) / 365.25
d$Year_z <- (d$Year_num - mean(d$Year_num)) / sd(d$Year_num)   # standardised on rows used

# ---- 2. Fit both outcomes ----
priors <- c(prior(normal(0, 2), class = Intercept), prior(normal(0, 1), class = b),
            prior(exponential(1), class = sd), prior(lkj(2), class = cor))

tag <- paste0(EXPOSURE, ifelse(CENTRAL_ONLY, "_central", "_all"),
              ifelse(is.na(IMPUTE_VALUE), "", paste0("_imp", IMPUTE_VALUE * 100)))

fit_outcome <- function(outcome) {
  f <- bf(as.formula(paste0(outcome, " ~ ", expo_z, " * Season + Year_z + (1 + ", expo_z,
                            " | Zone) + (1 | Zone_Survey) + offset(log(Track_km))")))
  brm(f, data = d, family = FAMILY, prior = priors,
      chains = 4, cores = 4, iter = ITER, warmup = WARMUP,
      control = list(adapt_delta = 0.99, max_treedepth = 12),
      save_pars = save_pars(all = TRUE), seed = 123,
      file = file.path("fits", paste0("m_", outcome, "_", tag, "_year")),
      file_refit = "on_change")
}
m_ster   <- fit_outcome("Sterilised_Count")
m_unster <- fit_outcome("Unsterilised_Count")

# Convergence
conv_tab <- bind_rows(lapply(list(Sterilised = m_ster, Unsterilised = m_unster), function(m) {
  np <- nuts_params(m)
  data.frame(N = nrow(m$data), max_Rhat = max(rhat(m), na.rm = TRUE),
             min_Neff_ratio = min(neff_ratio(m), na.rm = TRUE),
             divergences = sum(np$Value[np$Parameter == "divergent__"]))
}), .id = "Outcome")
print(conv_tab)
write.csv(conv_tab, paste0("SterUnster_convergence_", tag, ".csv"), row.names = FALSE)
if (any(conv_tab$max_Rhat > 1.01 | conv_tab$divergences > 0))
  warning("Some fits have R-hat > 1.01 or divergences: inspect before using the figure.")

# ---- 3. Effects: % change in dogs per km per +10 percentage points of coverage ----
f1 <- function(x) sub("-", "\u2212", sprintf("%+.1f", x))
ci_pct <- function(x) sprintf("%s (%s, %s)", f1(mean(x)),
                              f1(unname(quantile(x, 0.025))), f1(unname(quantile(x, 0.975))))
ci_3 <- function(x) sprintf("%.3f (%.3f, %.3f)", mean(x),
                            unname(quantile(x, 0.025)), unname(quantile(x, 0.975)))

table_row <- function(m, label) {
  dr <- as_draws_df(m); step <- 0.10 / sdx
  main <- paste0("b_", expo_z); inter <- paste0("b_", expo_z, ":SeasonOctober")
  zsd <- paste0("sd_Zone__", expo_z)
  stopifnot(all(c(main, inter, zsd) %in% names(dr)))
  b_mj <- dr[[main]]; b_oct <- dr[[main]] + dr[[inter]]
  contrast <- dr[[inter]] * step
  pct <- function(b) 100 * (exp(b * step) - 1)
  data.frame(
    Outcome = label,
    Exposure = ifelse(EXPOSURE == "lag12", "Coverage 12 months earlier", "Coverage, same survey"),
    October_pct_change = ci_pct(pct(b_oct)),
    MayJune_pct_change = ci_pct(pct(b_mj)),
    Season_contrast = ci_3(exp(contrast)),
    P_increase_October = round(mean(b_oct > 0), 2),
    P_increase_MayJune = round(mean(b_mj > 0), 2),
    N = sprintf("%d obs; %d zones; linear year (no period effects)%s", nrow(m$data),
                n_distinct(m$data$Zone),
                if (sum(d$Imputed) > 0) sprintf("; %d imputed rows", sum(d$Imputed)) else ""),
    Zone_SD_of_coverage_slope = ci_3(dr[[zsd]] * step),
    row.names = NULL)
}
table_out <- bind_rows(table_row(m_ster, "Sterilised dogs per km"),
                       table_row(m_unster, "Unsterilised dogs per km"))
print(table_out)
write.csv(table_out, paste0("Table_sterilised_unsterilised_", tag, "_year.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

# ---- 4. Fitted-value panels ----
# Population-level predictions (re_formula = NA) at the mean survey date (Year_z = 0).
pred_outcome <- function(m) {
  xs <- seq(min(d[[expo_var]]), max(d[[expo_var]]), length.out = 100)
  grid <- expand.grid(x = xs, Season = levels(d$Season)) %>%
    mutate(Season = factor(Season, levels = levels(d$Season)), Year_z = 0, Track_km = 1,
           Zone = factor(levels(d$Zone)[1], levels = levels(d$Zone)),
           Zone_Survey = factor(levels(d$Zone_Survey)[1], levels = levels(d$Zone_Survey)))
  grid[[expo_z]] <- (grid$x - ctr) / sdx
  pr <- posterior_epred(m, newdata = grid, re_formula = NA, ndraws = ND)
  data.frame(x = grid$x, Season = grid$Season, mean = colMeans(pr),
             lower = apply(pr, 2, quantile, 0.025), upper = apply(pr, 2, quantile, 0.975))
}

season_cols <- c("May/June" = "#D55E00", "October" = "#0072B2")
make_panel <- function(m, outcome, ylab, title) {
  pr <- pred_outcome(m)
  obs <- d %>% mutate(y = .data[[outcome]] / Track_km)
  ggplot() +
    geom_point(data = obs, aes(x = .data[[expo_var]], y = y, colour = Season),
               alpha = 0.3, size = 1.4) +
    geom_ribbon(data = pr, aes(x = x, ymin = lower, ymax = upper, fill = Season), alpha = 0.2) +
    geom_line(data = pr, aes(x = x, y = mean, colour = Season), linewidth = 1) +
    scale_colour_manual(values = season_cols) + scale_fill_manual(values = season_cols) +
    coord_cartesian(ylim = c(0, max(obs$y, na.rm = TRUE))) +
    labs(x = x_label, y = ylab, title = title) +
    theme_classic() + theme(legend.position = "bottom")
}

panel_A <- make_panel(m_ster,   "Sterilised_Count",   "Sterilised dogs per km",   "Sterilised dogs")
panel_B <- make_panel(m_unster, "Unsterilised_Count", "Unsterilised dogs per km", "Unsterilised dogs")

fig <- (panel_A | panel_B) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
print(fig)
ggsave(paste0("Fig_sterilised_unsterilised_", tag, "_year.pdf"), fig, width = 11, height = 5.5)
ggsave(paste0("Fig_sterilised_unsterilised_", tag, "_year.png"), fig, width = 11, height = 5.5, dpi = 300)

# Notes:
# - Fits are cached in ./fits and named by outcome, exposure, zone set and imputation.
# - Rerun with EXPOSURE <- "same", CENTRAL_ONLY <- TRUE or IMPUTE_VALUE <- 0 for variants.
# - Unsterilised dogs = total known - total sterilised (dogs of unknown status are excluded
#   from both outcomes).
# - Sterilised dogs persist for years, so lagged coverage and sterilised counts are
#   positively related almost by construction; read the unsterilised panel as the more
#   informative one for whether the decline comes from fewer unsterilised dogs.

# Model 1A (all 12 zones): sensitivity to dropping the earliest survey rounds
#
#   Base model                     : all survey rounds
#   Excluding the first survey     : drops the earliest survey round
#   Excluding the first two surveys: drops the two earliest rounds
#   Excluding the first three      : drops the three earliest rounds
#
# A "survey" is one survey round (all zones counted in the same May/June or October
# round, i.e. one Season x Year period). Rounds are ordered by their earliest date.
#
# Model (identical to Model 1A in the main script):
#   Total_Count ~ Ster_z * Season + <time control> +
#                 (1 + Ster_z | Zone) + (1 | Zone_Survey) + offset(log(Track_km))
#   <time control> = Year_z (TIME_ADJ = "linear"), Year_f ("categorical") or none ("none").
# Coverage and year are re-standardised on the rows used in each fit.
#
# Output: one forest plot (% change in dogs per km per +10 percentage points of
# coverage, 95% CrI, by season), saved as Fig_1A_drop_early_surveys.pdf / .png, and a
# table of the same numbers (Table_1A_drop_early_surveys.csv) in the Table 1 layout.

library(brms)
library(dplyr)
library(ggplot2)

raw_data <- Dehradun_data_final   # same data frame as in the main script (tab with no averages)
dir.create("fits", showWarnings = FALSE)

# ---- Settings (match the main script) ----
ITER <- 8000; WARMUP <- 4000
FAMILY <- poisson(link = "log")
TIME_ADJ <- "linear"        # "linear", "categorical" or "none"
stopifnot(TIME_ADJ %in% c("linear", "categorical", "none"))
N_DROP <- 0:3               # number of earliest survey rounds to exclude
RAW_COUNT_COL <- "Total Count"
TRACK_KM_COL  <- "Surveyed Track Length"
DATE_COL      <- "Date"

# ---- 1. Data (same preparation as the main script) ----
required <- c(RAW_COUNT_COL, TRACK_KM_COL, DATE_COL, "% Total Sterilized", "Zone", "Season")
missing <- setdiff(required, names(raw_data))
if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))

full_data <- raw_data %>%
  mutate(
    Total_Count = as.numeric(.data[[RAW_COUNT_COL]]),
    Track_km = as.numeric(.data[[TRACK_KM_COL]]),
    SurveyDate = as.Date(.data[[DATE_COL]]),
    Ster = as.numeric(`% Total Sterilized`),
    Zone = factor(Zone),
    Season = factor(Season, levels = c("May/June", "October"))
  ) %>%
  filter(complete.cases(Total_Count, Track_km, SurveyDate, Ster, Zone, Season), Track_km > 0) %>%
  mutate(SurveyYear = as.integer(format(SurveyDate, "%Y")),
         SurveyPeriod = paste(Season, SurveyYear),
         Zone_Survey = paste(Zone, SurveyPeriod))

if (any(full_data$Total_Count < 0 | full_data$Total_Count != floor(full_data$Total_Count)))
  stop("Total_Count must be non-negative integers.")
if (any(full_data$Ster < 0 | full_data$Ster > 1)) stop("Ster must be a proportion (0-1).")

# Survey rounds in chronological order (by earliest date in each round)
round_order <- full_data %>%
  group_by(SurveyPeriod) %>%
  summarise(first_date = min(SurveyDate), .groups = "drop") %>%
  arrange(first_date) %>%
  mutate(Round = row_number())
message("Survey rounds in order:\n",
        paste(sprintf("  %2d. %s (%s)", round_order$Round, round_order$SurveyPeriod,
                      format(round_order$first_date)), collapse = "\n"))
full_data <- full_data %>% left_join(round_order %>% select(SurveyPeriod, Round), by = "SurveyPeriod")

add_year <- function(d) {
  d$Year_num <- as.numeric(d$SurveyDate) / 365.25
  d$Year_z <- (d$Year_num - mean(d$Year_num)) / sd(d$Year_num)   # standardised on rows used
  d$Year_f <- factor(format(d$SurveyDate, "%Y"))                 # calendar year as a factor
  d
}

make_1A_data <- function(n_drop) {
  d <- full_data %>% filter(Round > n_drop) %>%
    mutate(Zone_Survey = factor(Zone_Survey)) %>% droplevels()
  ctr <- mean(d$Ster); s <- sd(d$Ster)
  d$Ster_z <- (d$Ster - ctr) / s
  d <- add_year(d) %>% droplevels()
  list(data = d, center = ctr, sd = s)
}

# ---- 2. Fit (cached; the base fit shares its cache file with the main script) ----
priors <- c(prior(normal(0, 2), class = Intercept), prior(normal(0, 1), class = b),
            prior(exponential(1), class = sd), prior(lkj(2), class = cor))

fit_1A <- function(d, name) {
  rhs <- switch(TIME_ADJ,
    linear      = "Ster_z * Season + Year_z",
    categorical = "Ster_z * Season + Year_f",
    none        = "Ster_z * Season")
  f <- bf(as.formula(paste0("Total_Count ~ ", rhs, " + (1 + Ster_z | Zone)",
                            " + (1 | Zone_Survey) + offset(log(Track_km))")))
  brm(f, data = d, family = FAMILY, prior = priors,
      chains = 4, cores = 4, iter = ITER, warmup = WARMUP,
      control = list(adapt_delta = 0.99, max_treedepth = 12),
      save_pars = save_pars(all = TRUE), seed = 123,
      file = file.path("fits", paste0(name, "_", TIME_ADJ)), file_refit = "on_change")
}

# ---- 3. Effect summary (% change in dogs/km per +10 percentage points) ----
summarise_effect <- function(beta, season, step) {
  pct <- 100 * (exp(beta * step) - 1)
  data.frame(Season = season, Pct_mean = mean(pct),
             Pct_lower = unname(quantile(pct, 0.025)),
             Pct_upper = unname(quantile(pct, 0.975)), P_negative = mean(beta < 0))
}

fmt1 <- function(x) sprintf("%.1f (%.1f, %.1f)", mean(x), unname(quantile(x, 0.025)),
                            unname(quantile(x, 0.975)))
fmt3 <- function(x) sprintf("%.3f (%.3f, %.3f)", mean(x), unname(quantile(x, 0.025)),
                            unname(quantile(x, 0.975)))
table_rows <- list()

res <- lapply(N_DROP, function(k) {
  a <- make_1A_data(k)
  nm <- if (k == 0) "m1A_all" else paste0("m1A_all_drop", k)
  m <- fit_1A(a$data, nm)
  dr <- as_draws_df(m); step <- 0.10 / a$sd
  np <- nuts_params(m)
  message(sprintf("drop %d: %d obs, %d rounds; max R-hat %.3f; divergences %d", k, nrow(a$data),
                  n_distinct(a$data$Round), max(rhat(m), na.rm = TRUE),
                  sum(np$Value[np$Parameter == "divergent__"])))
  dropped <- round_order$SurveyPeriod[round_order$Round <= k]
  b_mj <- dr[["b_Ster_z"]]; b_oct <- b_mj + dr[["b_Ster_z:SeasonOctober"]]
  pct <- function(b) 100 * (exp(b * step) - 1)
  table_rows[[length(table_rows) + 1]] <<- data.frame(
    Population_modelled = c("Base model (all surveys)", paste("Excluding first", k, "survey(s)"))[(k > 0) + 1],
    October_pct_change = fmt1(pct(b_oct)),
    MayJune_pct_change = fmt1(pct(b_mj)),
    P_decline_October = round(mean(b_oct < 0), 2),      # P(effect < 0)
    P_decline_MayJune = round(mean(b_mj < 0), 2),
    Season_contrast_ratio_of_rate_ratios = fmt3(exp(dr[["b_Ster_z:SeasonOctober"]] * step)),
    Zone_SD_of_coverage_slope = fmt3(dr[["sd_Zone__Ster_z"]] * step),
    N_obs = nrow(a$data), N_rounds = n_distinct(a$data$Round),
    Rounds_dropped = ifelse(k == 0, "none", paste(dropped, collapse = ", ")),
    row.names = NULL)
  bind_rows(
    summarise_effect(dr[["b_Ster_z"]], "May/June", step),
    summarise_effect(dr[["b_Ster_z"]] + dr[["b_Ster_z:SeasonOctober"]], "October", step)) %>%
    mutate(n_drop = k, N = nrow(a$data), dropped = paste(dropped, collapse = ", "))
})
effects <- bind_rows(res)
print(effects)

table_drop <- bind_rows(table_rows)
print(table_drop)
write.csv(table_drop, "Table_1A_drop_early_surveys.csv", row.names = FALSE, fileEncoding = "UTF-8")

# ---- 4. Forest plot ----
lab <- c("0" = "Base model (all surveys)",
         "1" = "Excluding first survey",
         "2" = "Excluding first two surveys",
         "3" = "Excluding first three surveys")
lab_levels <- unname(lab[as.character(N_DROP)])
forest_df <- effects %>%
  mutate(Scenario = factor(lab[as.character(n_drop)], levels = rev(lab_levels)),
         Season = factor(Season, levels = c("May/June", "October")))
season_cols <- c("May/June" = "#D55E00", "October" = "#0072B2")

forest <- ggplot(forest_df, aes(x = Pct_mean, y = Scenario, colour = Season)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_pointrange(aes(xmin = Pct_lower, xmax = Pct_upper),
                  position = position_dodge(width = 0.6), size = 0.4) +
  scale_colour_manual(values = season_cols) +
  labs(x = "% change in dogs per km per +10 percentage points of sterilisation coverage (95% CrI)",
       y = NULL, title = "Model 1A (all 12 zones): excluding the earliest surveys") +
  theme_classic() + theme(legend.position = "bottom")

print(forest)
ggsave("Fig_1A_drop_early_surveys.pdf", forest, width = 8, height = 4)
ggsave("Fig_1A_drop_early_surveys.png", forest, width = 8, height = 4, dpi = 300)

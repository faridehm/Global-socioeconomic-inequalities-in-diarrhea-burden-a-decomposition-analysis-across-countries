############################################################
# FINAL ANALYSIS SCRIPT
# Foodborne diarrheal mortality and incidence (2000–2021)
# Concentration Index (CI), Wagstaff Decomposition,
# Balanced/Unbalanced & Population-Weighted Sensitivity,
# Matching 33-Sheet Unweighted Workbook, and
# Log-GNI / Log-Outcome / GLM Sensitivity Analyses
############################################################

############################
# 0. PACKAGES
############################
required_packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "stringr",
  "ggplot2",
  "janitor",
  "purrr",
  "scales",
  "forcats",
  "lmtest",
  "sandwich",
  "car",
  "writexl",
  "zoo"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(janitor)
library(purrr)
library(scales)
library(forcats)
library(zoo)

############################################################
# 1. IMPORT DATA (FIXED NA PARSING)
############################################################

input_file <- "data.xlsx"
if (!file.exists(input_file)) {
  stop("Input file 'data.xlsx' was not found in the working directory.")
}

dat <- read_excel(
  input_file,
  na = c("", "NA", "N/A", "na", "n/a", "-", "–", "—", ".")
) %>%
  janitor::clean_names()

cat("Rows:", nrow(dat), "\n")
cat("Columns:", ncol(dat), "\n")

############################################################
# 2. CHECK REQUIRED VARIABLES
############################################################

required_variables <- c(
  "country_code",
  "country_name",
  "year",
  "gni_per_capita",
  "who_region",
  "population",
  "population_5_years"
)

missing_variables <- setdiff(required_variables, names(dat))

if (length(missing_variables) > 0) {
  stop(
    paste(
      "The following required variables are missing:",
      paste(missing_variables, collapse = ", ")
    )
  )
}

############################################################
# 3. REMOVE AGGREGATE WHO REGIONS
############################################################

aggregate_codes <- c(
  "GLOBAL", "AFR", "AMR", "EMR", "EUR", "SEAR", "WPR"
)

dat_country <- dat %>%
  filter(!country_code %in% aggregate_codes) %>%
  arrange(country_code, year)

cat("\nCountry-year observations:", nrow(dat_country), "\n")
cat("Countries:", n_distinct(dat_country$country_code), "\n")
cat("Years:", min(dat_country$year, na.rm = TRUE), "-", max(dat_country$year, na.rm = TRUE), "\n")

############################################################
# 4. IDENTIFY INCIDENCE OUTCOMES
############################################################

incidence_candidates <- names(dat_country)[
  str_detect(names(dat_country), regex("incidence|incid|incident", ignore_case = TRUE))
]

incidence_candidates <- incidence_candidates[
  !str_detect(incidence_candidates, regex("lower_ui|upper_ui|lower|upper", ignore_case = TRUE))
]

if (length(incidence_candidates) == 0) {
  stop("No incidence outcomes were detected.")
}

cat("\nNumber of incidence outcomes detected:", length(incidence_candidates), "\n\n")
print(incidence_candidates)
############################################################
# 5. CREATE LONG INCIDENCE DATA (FIXED COLUMN TYPES)
############################################################

incidence_long <- dat_country %>%
  select(
    country_code,
    country_name,
    who_region,
    year,
    gni = gni_per_capita,
    all_of(incidence_candidates)
  ) %>%
  mutate(
    gni = suppressWarnings(as.numeric(as.character(gni))),
    across(
      all_of(incidence_candidates),
      ~ suppressWarnings(as.numeric(as.character(.x)))
    )
  ) %>%
  pivot_longer(
    cols = all_of(incidence_candidates),
    names_to = "outcome",
    values_to = "incidence"
  ) %>%
  mutate(
    outcome_label = outcome %>%
      str_replace_all("_", " ") %>%
      str_replace_all(regex("incidence|incid|incident", ignore_case = TRUE), "Incidence") %>%
      str_squish(),
    age_group = case_when(
      str_detect(
        outcome_label,
        regex(
          "under.?5|under.?five|0.?4|0.?to.?4|children.?under.?5|child.?under.?5|<.?5|5 years$",
          ignore_case = TRUE
        )
      ) ~ "under5",
      TRUE ~ "all_age"
    )
  )

############################################################
# 6. IDENTIFY MORTALITY OUTCOMES
############################################################

mortality_candidates <- names(dat_country)[
  str_detect(
    names(dat_country),
    regex("mortality|mortalty|motality|mrotality|^mor\\.", ignore_case = TRUE)
  )
]

mortality_candidates <- mortality_candidates[
  !str_detect(mortality_candidates, regex("lower_ui|upper_ui|lower|upper", ignore_case = TRUE))
]

if (length(mortality_candidates) == 0) {
  stop("No mortality outcomes were detected.")
}

cat("\nNumber of mortality outcomes detected:", length(mortality_candidates), "\n\n")
print(mortality_candidates)

############################################################
# 7. CREATE LONG MORTALITY DATA
############################################################

mortality_long <- dat_country %>%
  select(
    country_code,
    country_name,
    who_region,
    year,
    gni = gni_per_capita,
    all_of(mortality_candidates)
  ) %>%
  pivot_longer(
    cols = all_of(mortality_candidates),
    names_to = "outcome",
    values_to = "mortality"
  ) %>%
  mutate(
    outcome_label = outcome %>%
      str_replace_all("_", " ") %>%
      str_replace_all(
        regex("mortalty|motality|mrotality|mortality|mor\\.", ignore_case = TRUE),
        "Mortality"
      ) %>%
      str_squish(),
    age_group = case_when(
      str_detect(
        outcome_label,
        regex(
          "under[ -]?5|under[ -]?five|0[ -]?4|0[ -]?to[ -]?4|0[–-]4|5 years$",
          ignore_case = TRUE
        )
      ) ~ "under5",
      TRUE ~ "all_age"
    )
  )

############################################################
# 8. OUTCOME CLASSIFICATION CHECK
############################################################

mortality_classification <- mortality_long %>%
  distinct(outcome, outcome_label, age_group) %>%
  arrange(age_group, outcome_label)

incidence_classification <- incidence_long %>%
  distinct(outcome, outcome_label, age_group) %>%
  arrange(age_group, outcome_label)

write.csv(mortality_classification, "mortality_outcome_classification_.csv", row.names = FALSE)
write.csv(incidence_classification, "incidence_outcome_classification_.csv", row.names = FALSE)

############################################################
# 9. CONCENTRATION INDEX
############################################################

concentration_index <- function(y, gni) {
  complete <- complete.cases(y, gni)
  y <- y[complete]
  gni <- gni[complete]

  if (length(y) < 3) return(NA_real_)
  if (any(!is.finite(y)) || any(!is.finite(gni))) return(NA_real_)

  mean_y <- mean(y)
  if (!is.finite(mean_y) || mean_y == 0) return(NA_real_)

  n <- length(y)
  rank_gni <- rank(gni, ties.method = "average")
  fractional_rank <- (rank_gni - 0.5) / n
  covariance_y_rank <- mean((y - mean_y) * (fractional_rank - mean(fractional_rank)))

  CI <- 2 * covariance_y_rank / mean_y
  as.numeric(CI)
}

boot_ci_index <- function(y, gni, B = 2000L, conf = 0.95) {
  ok <- is.finite(y) & is.finite(gni)
  y <- y[ok]
  gni <- gni[ok]
  n <- length(y)

  est <- concentration_index(y, gni)
  if (n < 3 || !is.finite(est)) {
    return(c(estimate = est, lower = NA_real_, upper = NA_real_, n = n))
  }

  vals <- replicate(B, {
    ii <- sample.int(n, n, replace = TRUE)
    concentration_index(y[ii], gni[ii])
  })

  vals <- vals[is.finite(vals)]
  if (length(vals) < max(100, 0.5 * B)) {
    return(c(estimate = est, lower = NA_real_, upper = NA_real_, n = n))
  }

  alpha <- (1 - conf) / 2
  q <- quantile(vals, c(alpha, 1 - alpha), na.rm = TRUE, names = FALSE, type = 7)
  c(estimate = est, lower = q[1], upper = q[2], n = n)
}

############################################################
# 10. UNBALANCED MORTALITY TRENDS
############################################################

mortality_trend <- mortality_long %>%
  group_by(outcome, outcome_label, age_group, year) %>%
  summarise(
    mean_mortality = if (all(!is.finite(mortality))) NA_real_ else mean(mortality[is.finite(mortality)]),
    n_countries = sum(is.finite(mortality)),
    .groups = "drop"
  ) %>%
  mutate(geography = "Global", sample = "Unbalanced")

mortality_trend_region <- mortality_long %>%
  group_by(who_region, outcome, outcome_label, age_group, year) %>%
  summarise(
    mean_mortality = if (all(!is.finite(mortality))) NA_real_ else mean(mortality[is.finite(mortality)]),
    n_countries = sum(is.finite(mortality)),
    .groups = "drop"
  ) %>%
  mutate(geography = "WHO region", sample = "Unbalanced")

############################################################
# 11. UNBALANCED MORTALITY CI TRENDS
############################################################

mortality_CI <- mortality_long %>%
  group_by(outcome, outcome_label, age_group, year) %>%
  summarise(
    CI = concentration_index(mortality, gni),
    mean_mortality = if (all(!is.finite(mortality))) NA_real_ else mean(mortality[is.finite(mortality)]),
    n_countries = sum(is.finite(mortality) & is.finite(gni)),
    .groups = "drop"
  ) %>%
  mutate(
    geography = "Global",
    sample = "Unbalanced",
    direction = case_when(
      is.na(CI) ~ NA_character_,
      CI < 0 ~ "Pro-poor",
      CI > 0 ~ "Pro-rich",
      TRUE ~ "No socioeconomic inequality"
    )
  )

mortality_CI_region <- mortality_long %>%
  group_by(who_region, outcome, outcome_label, age_group, year) %>%
  summarise(
    CI = concentration_index(mortality, gni),
    mean_mortality = if (all(!is.finite(mortality))) NA_real_ else mean(mortality[is.finite(mortality)]),
    n_countries = sum(is.finite(mortality) & is.finite(gni)),
    .groups = "drop"
  ) %>%
  mutate(
    geography = "WHO region",
    sample = "Unbalanced",
    direction = case_when(
      is.na(CI) ~ NA_character_,
      CI < 0 ~ "Pro-poor",
      CI > 0 ~ "Pro-rich",
      TRUE ~ "No socioeconomic inequality"
    )
  )

############################################################
# 12. UNBALANCED MORTALITY CI CHANGE
############################################################

calculate_CI_change <- function(CI_data) {
  group_vars <- intersect(
    c("who_region", "outcome", "outcome_label", "age_group"),
    names(CI_data)
  )

  CI_data %>%
    filter(as.character(year) %in% c("2000", "2021")) %>%
    mutate(year = factor(as.character(year), levels = c("2000", "2021"))) %>%
    select(all_of(group_vars), year, CI, direction, n_countries) %>%
    pivot_wider(
      names_from = year,
      values_from = c(CI, direction, n_countries),
      names_glue = "{.value}_{year}",
      names_expand = TRUE
    ) %>%
    mutate(
      absolute_CI_change = CI_2021 - CI_2000,
      relative_CI_change_percent = if_else(
        is.finite(CI_2000) & CI_2000 != 0,
        100 * (CI_2021 - CI_2000) / abs(CI_2000),
        NA_real_
      )
    )
}

mortality_CI_change <- calculate_CI_change(mortality_CI)
mortality_CI_change_region <- calculate_CI_change(mortality_CI_region)

############################################################
# 13. UNBALANCED INCIDENCE TRENDS
############################################################

incidence_trend <- incidence_long %>%
  group_by(outcome, outcome_label, age_group, year) %>%
  summarise(
    mean_incidence = if (all(!is.finite(incidence))) NA_real_ else mean(incidence[is.finite(incidence)]),
    n_countries = sum(is.finite(incidence)),
    .groups = "drop"
  ) %>%
  mutate(geography = "Global", sample = "Unbalanced")

incidence_trend_region <- incidence_long %>%
  group_by(who_region, outcome, outcome_label, age_group, year) %>%
  summarise(
    mean_incidence = if (all(!is.finite(incidence))) NA_real_ else mean(incidence[is.finite(incidence)]),
    n_countries = sum(is.finite(incidence)),
    .groups = "drop"
  ) %>%
  mutate(geography = "WHO region", sample = "Unbalanced")

############################################################
# 14. UNBALANCED INCIDENCE CI TRENDS
############################################################

incidence_CI <- incidence_long %>%
  group_by(outcome, outcome_label, age_group, year) %>%
  summarise(
    CI = concentration_index(incidence, gni),
    mean_incidence = if (all(!is.finite(incidence))) NA_real_ else mean(incidence[is.finite(incidence)]),
    n_countries = sum(is.finite(incidence) & is.finite(gni)),
    .groups = "drop"
  ) %>%
  mutate(
    geography = "Global",
    sample = "Unbalanced",
    direction = case_when(
      is.na(CI) ~ NA_character_,
      CI < 0 ~ "Pro-poor",
      CI > 0 ~ "Pro-rich",
      TRUE ~ "No socioeconomic inequality"
    )
  )

incidence_CI_region <- incidence_long %>%
  group_by(who_region, outcome, outcome_label, age_group, year) %>%
  summarise(
    CI = concentration_index(incidence, gni),
    mean_incidence = if (all(!is.finite(incidence))) NA_real_ else mean(incidence[is.finite(incidence)]),
    n_countries = sum(is.finite(incidence) & is.finite(gni)),
    .groups = "drop"
  ) %>%
  mutate(
    geography = "WHO region",
    sample = "Unbalanced",
    direction = case_when(
      is.na(CI) ~ NA_character_,
      CI < 0 ~ "Pro-poor",
      CI > 0 ~ "Pro-rich",
      TRUE ~ "No socioeconomic inequality"
    )
  )

############################################################
# 15. UNBALANCED INCIDENCE CI CHANGE
############################################################

incidence_CI_change <- calculate_CI_change(incidence_CI)
incidence_CI_change_region <- calculate_CI_change(incidence_CI_region)

############################################################
# 15A. BOOTSTRAP 95% CI FOR UNBALANCED RATE TRENDS
############################################################

BOOT_REPS_UNBALANCED <- 2000L
set.seed(20260926)

boot_mean_ci <- function(y, B = BOOT_REPS_UNBALANCED, conf = 0.95) {
  y <- y[is.finite(y)]
  n <- length(y)
  estimate <- if (n > 0) mean(y) else NA_real_

  if (n < 2 || !is.finite(estimate)) {
    return(c(estimate = estimate, lower = NA_real_, upper = NA_real_, n = n))
  }

  vals <- replicate(B, mean(sample(y, n, replace = TRUE)))
  alpha <- (1 - conf) / 2
  q <- quantile(vals, c(alpha, 1 - alpha), names = FALSE, na.rm = TRUE)

  c(estimate = estimate, lower = q[1], upper = q[2], n = n)
}

make_rate_uncertainty <- function(data, value_var, measure_label, by_region = FALSE, sample_label = "Unbalanced") {
  if (by_region) {
    out <- data %>%
      group_by(who_region, outcome, outcome_label, age_group, year) %>%
      group_modify(~ {
        z <- boot_mean_ci(.x[[value_var]])
        data.frame(
          mean_rate = unname(z["estimate"]),
          rate_lower95 = unname(z["lower"]),
          rate_upper95 = unname(z["upper"]),
          n_countries = unname(z["n"])
        )
      }) %>%
      ungroup()
  } else {
    out <- data %>%
      group_by(outcome, outcome_label, age_group, year) %>%
      group_modify(~ {
        z <- boot_mean_ci(.x[[value_var]])
        data.frame(
          mean_rate = unname(z["estimate"]),
          rate_lower95 = unname(z["lower"]),
          rate_upper95 = unname(z["upper"]),
          n_countries = unname(z["n"])
        )
      }) %>%
      ungroup()
  }

  out %>%
    mutate(
      measure = measure_label,
      sample = sample_label,
      geography = ifelse(by_region, "WHO region", "Global")
    )
}

mortality_rate_uncertainty_unbalanced_global <- make_rate_uncertainty(mortality_long, "mortality", "Mortality", FALSE, "Unbalanced")
mortality_rate_uncertainty_unbalanced_region <- make_rate_uncertainty(mortality_long, "mortality", "Mortality", TRUE, "Unbalanced")
incidence_rate_uncertainty_unbalanced_global <- make_rate_uncertainty(incidence_long, "incidence", "Incidence", FALSE, "Unbalanced")
incidence_rate_uncertainty_unbalanced_region <- make_rate_uncertainty(incidence_long, "incidence", "Incidence", TRUE, "Unbalanced")

############################################################
# 15B. BOOTSTRAP 95% CI FOR UNBALANCED CI TRENDS
############################################################

make_CI_uncertainty <- function(data, value_var, by_region = FALSE, sample_label = "Unbalanced") {
  if (by_region) {
    out <- data %>%
      group_by(who_region, outcome, outcome_label, age_group, year) %>%
      group_modify(~ {
        z <- boot_ci_index(.x[[value_var]], .x$gni)
        data.frame(
          CI = unname(z["estimate"]),
          CI_lower95 = unname(z["lower"]),
          CI_upper95 = unname(z["upper"]),
          n_countries = unname(z["n"])
        )
      }) %>%
      ungroup()
  } else {
    out <- data %>%
      group_by(outcome, outcome_label, age_group, year) %>%
      group_modify(~ {
        z <- boot_ci_index(.x[[value_var]], .x$gni)
        data.frame(
          CI = unname(z["estimate"]),
          CI_lower95 = unname(z["lower"]),
          CI_upper95 = unname(z["upper"]),
          n_countries = unname(z["n"])
        )
      }) %>%
      ungroup()
  }

  out %>%
    mutate(
      sample = sample_label,
      geography = ifelse(by_region, "WHO region", "Global")
    )
}

mortality_CI_uncertainty_unbalanced_global <- make_CI_uncertainty(mortality_long, "mortality", FALSE, "Unbalanced")
mortality_CI_uncertainty_unbalanced_region <- make_CI_uncertainty(mortality_long, "mortality", TRUE, "Unbalanced")
incidence_CI_uncertainty_unbalanced_global <- make_CI_uncertainty(incidence_long, "incidence", FALSE, "Unbalanced")
incidence_CI_uncertainty_unbalanced_region <- make_CI_uncertainty(incidence_long, "incidence", TRUE, "Unbalanced")

############################################################
# 16. 2021 DECOMPOSITION
############################################################

run_decomposition <- function(
    data,
    outcome_var,
    outcome_name,
    age_group,
    who_region = NULL,
    year_value = 2021
) {
  if (!outcome_var %in% names(data)) {
    stop(paste0("Outcome variable '", outcome_var, "' was not found."))
  }

  base_vars <- c(
    "country_code",
    "country_name",
    outcome_var,
    "gni_per_capita",
    "mean_years_of_schooling_years",
    "urban_pop",
    "uhc_service_coverage_index_sdg_3_8_1",
    "out_of_pocket_expenditure_as_che",
    "population_using_at_least_basic_drinking_water_services_percent"
  )

  if (age_group != "under5") {
    base_vars <- c(base_vars, "population_ages_65")
  }

  missing_vars <- setdiff(base_vars, names(data))
  if (length(missing_vars) > 0) {
    stop(paste0("Missing decomposition variables: ", paste(missing_vars, collapse = ", ")))
  }

  decomp <- data[data$year == year_value, c(base_vars, "who_region"), drop = FALSE]

  if (!is.null(who_region)) {
    decomp <- decomp[!is.na(decomp$who_region) & decomp$who_region == who_region, , drop = FALSE]
  }

  names(decomp)[names(decomp) == outcome_var] <- "outcome"
  names(decomp)[names(decomp) == "gni_per_capita"] <- "gni"
  names(decomp)[names(decomp) == "mean_years_of_schooling_years"] <- "education"
  names(decomp)[names(decomp) == "urban_pop"] <- "urban"
  names(decomp)[names(decomp) == "population_ages_65"] <- "age65"
  names(decomp)[names(decomp) == "uhc_service_coverage_index_sdg_3_8_1"] <- "uhc"
  names(decomp)[names(decomp) == "out_of_pocket_expenditure_as_che"] <- "oop"
  names(decomp)[names(decomp) == "population_using_at_least_basic_drinking_water_services_percent"] <- "water"

  variables <- if (age_group == "under5") {
    c("gni", "education", "urban", "uhc", "oop", "water")
  } else {
    c("gni", "education", "urban", "age65", "uhc", "oop", "water")
  }

  complete_variables <- c("outcome", variables)
  complete_matrix <- complete.cases(decomp[, complete_variables, drop = FALSE])
  decomp_complete <- decomp[complete_matrix, , drop = FALSE]

  finite_matrix <- sapply(decomp_complete[, complete_variables, drop = FALSE], is.finite)
  decomp_complete <- decomp_complete[apply(finite_matrix, 1, all), , drop = FALSE]

  n_obs <- nrow(decomp_complete)
  outcome_values <- decomp_complete$outcome

  outcome_mean <- if (n_obs > 0) mean(outcome_values) else NA_real_
  outcome_sd <- if (n_obs >= 2) sd(outcome_values) else NA_real_
  outcome_min <- if (n_obs > 0) min(outcome_values) else NA_real_
  outcome_max <- if (n_obs > 0) max(outcome_values) else NA_real_
  outcome_n_unique <- length(unique(outcome_values))

  outcome_has_variation <- n_obs >= 2 && is.finite(outcome_sd) && outcome_sd > 0 && outcome_n_unique > 1

  if (n_obs > 0) {
    decomp_complete <- decomp_complete[order(decomp_complete$gni, decomp_complete$country_code), , drop = FALSE]
    n_rank <- nrow(decomp_complete)
    decomp_complete$rank_gni <- (seq_len(n_rank) - 0.5) / n_rank
  } else {
    decomp_complete$rank_gni <- numeric(0)
  }

  regression_formula <- if (age_group == "under5") {
    outcome ~ gni + education + urban + uhc + oop + water
  } else {
    outcome ~ gni + education + urban + age65 + uhc + oop + water
  }

  model <- NULL
  if (outcome_has_variation && n_obs >= 10) {
    model <- tryCatch(lm(formula = regression_formula, data = decomp_complete), error = function(e) NULL)
  }

  outcome_CI <- tryCatch(
    concentration_index(y = decomp_complete$outcome, gni = decomp_complete$gni),
    error = function(e) NA_real_
  )

  decomposition_table <- data.frame()

  if (!is.null(model) && is.finite(outcome_CI)) {
    result_list <- list()

    for (v in variables) {
      beta <- tryCatch(coef(model)[v], error = function(e) NA_real_)
      mean_x <- mean(decomp_complete[[v]], na.rm = TRUE)
      CI_x <- tryCatch(
        concentration_index(y = decomp_complete[[v]], gni = decomp_complete$gni),
        error = function(e) NA_real_
      )

      elasticity <- if (is.finite(beta) && is.finite(mean_x) && is.finite(outcome_mean) && outcome_mean != 0) {
        beta * mean_x / outcome_mean
      } else {
        NA_real_
      }

      contribution <- if (is.finite(elasticity) && is.finite(CI_x)) elasticity * CI_x else NA_real_

      percentage_contribution <- if (is.finite(outcome_CI) && outcome_CI != 0 && is.finite(contribution)) {
        100 * contribution / outcome_CI
      } else {
        NA_real_
      }

      result_list[[v]] <- data.frame(
        Outcome = outcome_name,
        WHO_Region = if (is.null(who_region)) "Global" else who_region,
        Age_group = age_group,
        Year = year_value,
        Variable = v,
        Beta = beta,
        Mean = mean_x,
        CI = CI_x,
        Elasticity = elasticity,
        Contribution = contribution,
        Percentage_contribution = percentage_contribution,
        stringsAsFactors = FALSE
      )
    }

    decomposition_table <- bind_rows(result_list)

    residual_contribution <- outcome_CI - sum(decomposition_table$Contribution, na.rm = TRUE)
    residual_percentage <- if (outcome_CI != 0 && is.finite(residual_contribution)) {
      100 * residual_contribution / outcome_CI
    } else {
      NA_real_
    }

    residual_row <- data.frame(
      Outcome = outcome_name,
      WHO_Region = if (is.null(who_region)) "Global" else who_region,
      Age_group = age_group,
      Year = year_value,
      Variable = "Residual",
      Beta = NA_real_,
      Mean = NA_real_,
      CI = NA_real_,
      Elasticity = NA_real_,
      Contribution = residual_contribution,
      Percentage_contribution = residual_percentage,
      stringsAsFactors = FALSE
    )

    decomposition_table <- bind_rows(decomposition_table, residual_row)
  }

  decomposition_sum <- if (nrow(decomposition_table) > 0) sum(decomposition_table$Contribution, na.rm = TRUE) else NA_real_
  decomposition_gap <- if (is.finite(decomposition_sum) && is.finite(outcome_CI)) decomposition_sum - outcome_CI else NA_real_
  decomposition_check <- if (is.finite(decomposition_gap)) abs(decomposition_gap) < 1e-8 else FALSE

  HC3_table <- data.frame()
  if (!is.null(model)) {
    HC3_table <- tryCatch({
      z <- lmtest::coeftest(model, vcov. = sandwich::vcovHC(model, type = "HC3"))
      data.frame(
        Term = rownames(z),
        Estimate = as.numeric(z[, 1]),
        Std_Error_HC3 = as.numeric(z[, 2]),
        Statistic = as.numeric(z[, 3]),
        P_value = as.numeric(z[, 4]),
        row.names = NULL
      )
    }, error = function(e) data.frame())
  }

  shapiro_result <- NULL
  if (!is.null(model)) {
    residual_values <- residuals(model)
    if (length(residual_values) >= 3 && length(residual_values) <= 5000 && length(unique(residual_values)) >= 3) {
      shapiro_result <- tryCatch(shapiro.test(residual_values), error = function(e) NULL)
    }
  }

  bp_result <- NULL
  if (!is.null(model)) {
    bp_result <- tryCatch(lmtest::bptest(model), error = function(e) NULL)
  }

  VIF_table <- data.frame()
  if (!is.null(model)) {
    vif_results <- tryCatch(car::vif(model), error = function(e) NULL)
    if (!is.null(vif_results)) {
      if (is.matrix(vif_results)) {
        VIF_table <- as.data.frame(vif_results)
        VIF_table$Variable <- rownames(VIF_table)
        rownames(VIF_table) <- NULL
      } else {
        VIF_table <- data.frame(
          Variable = names(vif_results),
          VIF = as.numeric(vif_results),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  correlation_matrix <- tryCatch(
    cor(decomp_complete[, variables, drop = FALSE], use = "pairwise.complete.obs", method = "pearson"),
    error = function(e) NULL
  )

  Cook <- data.frame()
  influential_countries <- data.frame()

  if (!is.null(model)) {
    cook_values <- tryCatch(cooks.distance(model), error = function(e) rep(NA_real_, nrow(decomp_complete)))
    leverage_values <- tryCatch(hatvalues(model), error = function(e) rep(NA_real_, nrow(decomp_complete)))
    studentized_values <- tryCatch(rstudent(model), error = function(e) rep(NA_real_, nrow(decomp_complete)))

    n_model <- nrow(decomp_complete)
    p_model <- length(coef(model))

    cook_threshold <- if (n_model > 0) 4 / n_model else NA_real_
    leverage_threshold <- if (n_model > 0) 2 * p_model / n_model else NA_real_
    residual_threshold <- 2

    cook_flag <- is.finite(cook_values) & cook_values > cook_threshold
    leverage_flag <- is.finite(leverage_values) & leverage_values > leverage_threshold
    residual_flag <- is.finite(studentized_values) & abs(studentized_values) > residual_threshold

    criterion_count <- rowSums(cbind(cook_flag, leverage_flag, residual_flag))

    Cook <- data.frame(
      Outcome = outcome_name,
      WHO_Region = if (is.null(who_region)) "Global" else who_region,
      Age_group = age_group,
      Year = year_value,
      country = decomp_complete$country_name,
      country_code = decomp_complete$country_code,
      Cook_distance = as.numeric(cook_values),
      Cook_cutoff = cook_threshold,
      Cook_flag = cook_flag,
      Leverage = as.numeric(leverage_values),
      Leverage_cutoff = leverage_threshold,
      High_leverage = leverage_flag,
      Studentized_residual = as.numeric(studentized_values),
      Residual_cutoff = residual_threshold,
      Extreme_residual = residual_flag,
      Criteria_met = criterion_count,
      Potentially_influential = criterion_count >= 2,
      stringsAsFactors = FALSE
    )

    Cook <- Cook[order(-Cook$Cook_distance), , drop = FALSE]
    influential_countries <- Cook[Cook$Potentially_influential, , drop = FALSE]
  }

  concentration_curve <- data.frame()
  if (nrow(decomp_complete) > 0) {
    cc <- decomp_complete[order(decomp_complete$rank_gni), , drop = FALSE]
    n_cc <- nrow(cc)
    total_outcome <- sum(cc$outcome, na.rm = TRUE)
    cc$cumulative_country_fraction <- seq_len(n_cc) / n_cc
    cc$cumulative_outcome_fraction <- if (is.finite(total_outcome) && total_outcome != 0) {
      cumsum(cc$outcome) / total_outcome
    } else {
      NA_real_
    }
    concentration_curve <- cc[
      ,
      c("country_code", "country_name", "rank_gni", "cumulative_country_fraction", "cumulative_outcome_fraction"),
      drop = FALSE
    ]
  }

  analysis_status <- if (n_obs == 0) {
    "Not estimable: no complete cases"
  } else if (!outcome_has_variation) {
    "Not estimable: outcome has no variation"
  } else if (is.null(model)) {
    "Not estimable: OLS regression failed"
  } else if (!is.finite(outcome_CI)) {
    "Not estimable: CI unavailable"
  } else {
    "Completed"
  }

  diagnostics <- data.frame(
    Outcome = outcome_name,
    WHO_Region = if (is.null(who_region)) "Global" else who_region,
    Age_group = age_group,
    Year = year_value,
    N = n_obs,
    Outcome_Mean = outcome_mean,
    Outcome_SD = outcome_sd,
    Outcome_Min = outcome_min,
    Outcome_Max = outcome_max,
    N_unique_outcome = outcome_n_unique,
    Concentration_Index = outcome_CI,
    Decomposition_Sum = decomposition_sum,
    Decomposition_Gap = decomposition_gap,
    Decomposition_Check = decomposition_check,
    Analysis_status = analysis_status,
    stringsAsFactors = FALSE
  )

  list(
    data = decomp_complete,
    model = model,
    decomposition = decomposition_table,
    HC3 = HC3_table,
    diagnostics = diagnostics,
    VIF = VIF_table,
    correlation_matrix = correlation_matrix,
    Cook = Cook,
    influential_countries = influential_countries,
    concentration_curve = concentration_curve,
    Shapiro = shapiro_result,
    Breusch_Pagan = bp_result,
    analysis_status = analysis_status,
    outcome_var = outcome_var,
    outcome_name = outcome_name,
    who_region = if (is.null(who_region)) "Global" else who_region,
    age_group = age_group,
    year = year_value
  )
}

############################################################
# 17. GLOBAL ALL-CAUSE DECOMPOSITION OUTCOME LISTS
############################################################

mortality_allcause_outcomes <- c(
  "mortality_of_all_foodborne_etiologies_all_ages",
  "mortality_of_all_foodborne_etiologies_5_years"
)

incidence_allcause_outcomes <- c(
  "incidence_of_all_foodborne_etiologies_all_ages",
  "incidence_of_all_foodborne_etiologies_5_years"
)

required_decomp_outcomes <- c(mortality_allcause_outcomes, incidence_allcause_outcomes)
missing_decomp_outcomes <- setdiff(required_decomp_outcomes, names(dat_country))

if (length(missing_decomp_outcomes) > 0) {
  stop(
    "The following required decomposition outcomes are missing from dat_country: ",
    paste(missing_decomp_outcomes, collapse = ", ")
  )
}

mortality_decomposition_list <- mortality_long %>%
  filter(outcome %in% mortality_allcause_outcomes) %>%
  distinct(outcome, outcome_label, age_group) %>%
  arrange(outcome)

incidence_decomposition_list <- incidence_long %>%
  filter(outcome %in% incidence_allcause_outcomes) %>%
  distinct(outcome, outcome_label, age_group) %>%
  arrange(outcome)

if (nrow(mortality_decomposition_list) != 2) {
  stop("Mortality decomposition list does not contain exactly two all-cause outcomes.")
}

if (nrow(incidence_decomposition_list) != 2) {
  stop("Incidence decomposition list does not contain exactly two all-cause outcomes.")
}

############################################################
# 18. GLOBAL DECOMPOSITION ONLY
############################################################

who_regions <- dat_country %>%
  filter(!is.na(who_region), who_region != "") %>%
  distinct(who_region) %>%
  arrange(who_region) %>%
  pull(who_region)

mortality_results <- list()
for (i in seq_len(nrow(mortality_decomposition_list))) {
  current_outcome <- mortality_decomposition_list$outcome[i]
  current_label <- mortality_decomposition_list$outcome_label[i]
  current_age <- mortality_decomposition_list$age_group[i]
  result_name <- paste(current_outcome, current_age, "Global", sep = "_")

  mortality_results[[result_name]] <- tryCatch(
    run_decomposition(
      data = dat_country,
      outcome_var = current_outcome,
      outcome_name = current_label,
      age_group = current_age,
      who_region = NULL,
      year_value = 2021
    ),
    error = function(e) {
      cat("ERROR in ", result_name, ": ", conditionMessage(e), "\n", sep = "")
      NULL
    }
  )
}

incidence_results <- list()
for (i in seq_len(nrow(incidence_decomposition_list))) {
  current_outcome <- incidence_decomposition_list$outcome[i]
  current_label <- incidence_decomposition_list$outcome_label[i]
  current_age <- incidence_decomposition_list$age_group[i]
  result_name <- paste(current_outcome, current_age, "Global", sep = "_")

  incidence_results[[result_name]] <- tryCatch(
    run_decomposition(
      data = dat_country,
      outcome_var = current_outcome,
      outcome_name = current_label,
      age_group = current_age,
      who_region = NULL,
      year_value = 2021
    ),
    error = function(e) {
      cat("ERROR in ", result_name, ": ", conditionMessage(e), "\n", sep = "")
      NULL
    }
  )
}

############################################################
# 20. COMBINE RESULT TABLES
############################################################

combine_result_table <- function(result_list, element_name) {
  output <- list()
  if (length(result_list) == 0) return(data.frame())

  for (nm in names(result_list)) {
    obj <- result_list[[nm]]
    if (is.null(obj)) next
    element <- obj[[element_name]]
    if (is.null(element) || !is.data.frame(element) || nrow(element) == 0) next
    output[[nm]] <- element
  }

  if (length(output) == 0) return(data.frame())
  bind_rows(output)
}

mortality_decomposition <- combine_result_table(mortality_results, "decomposition")
mortality_HC3 <- combine_result_table(mortality_results, "HC3")
mortality_diagnostics <- combine_result_table(mortality_results, "diagnostics")
mortality_Cook <- combine_result_table(mortality_results, "Cook")
mortality_influential <- combine_result_table(mortality_results, "influential_countries")

incidence_decomposition <- combine_result_table(incidence_results, "decomposition")
incidence_HC3 <- combine_result_table(incidence_results, "HC3")
incidence_diagnostics <- combine_result_table(incidence_results, "diagnostics")
incidence_Cook <- combine_result_table(incidence_results, "Cook")
incidence_influential <- combine_result_table(incidence_results, "influential_countries")

############################################################
# 22. SAVE DECOMPOSITION TABLES
############################################################

write.csv(mortality_decomposition, "Table_Mortality_Decomposition_2021.csv", row.names = FALSE)
write.csv(mortality_HC3, "Table_Mortality_HC3_2021.csv", row.names = FALSE)
write.csv(mortality_diagnostics, "Table_Mortality_Diagnostics_2021.csv", row.names = FALSE)
write.csv(mortality_Cook, "Table_Mortality_Cook_2021.csv", row.names = FALSE)
write.csv(mortality_influential, "Table_Mortality_Influential_2021.csv", row.names = FALSE)

write.csv(incidence_decomposition, "Table_Incidence_Decomposition_2021.csv", row.names = FALSE)
write.csv(incidence_HC3, "Table_Incidence_HC3_2021.csv", row.names = FALSE)
write.csv(incidence_diagnostics, "Table_Incidence_Diagnostics_2021.csv", row.names = FALSE)
write.csv(incidence_Cook, "Table_Incidence_Cook_2021.csv", row.names = FALSE)
write.csv(incidence_influential, "Table_Incidence_Influential_2021.csv", row.names = FALSE)

############################################################
# 22A. INFLUENCE SENSITIVITY ANALYSIS FOR 2021 DECOMPOSITION
# (Individual & Joint exclusion for both all_age and under5)
############################################################

run_influence_sensitivity <- function(result_list, data, measure_name) {
  decomposition_rows <- list()
  comparison_rows <- list()
  hc3_rows <- list()
  diagnostic_rows <- list()
  row_id <- 1L
  
  if (length(result_list) == 0) {
    return(list(
      decomposition = data.frame(),
      comparison = data.frame(),
      HC3 = data.frame(),
      diagnostics = data.frame()
    ))
  }
  
  for (result_id in names(result_list)) {
    full_obj <- result_list[[result_id]]
    if (is.null(full_obj)) next
    
    influential <- full_obj$influential_countries
    if (is.null(influential) || !is.data.frame(influential) || nrow(influential) == 0) next
    
    influential <- influential[!is.na(influential$Potentially_influential) & influential$Potentially_influential, , drop = FALSE]
    if (nrow(influential) == 0) next
    
    full_decomp <- full_obj$decomposition
    full_diag <- full_obj$diagnostics
    
    make_comparison <- function(sens_obj, exclusion_type, excluded_country, excluded_country_code) {
      if (is.null(sens_obj) || is.null(sens_obj$decomposition) || !is.data.frame(sens_obj$decomposition) || nrow(sens_obj$decomposition) == 0) {
        return(data.frame())
      }
      
      full_rows <- full_decomp[full_decomp$Variable != "Residual", , drop = FALSE]
      sens_rows <- sens_obj$decomposition[sens_obj$decomposition$Variable != "Residual", , drop = FALSE]
      
      cmp <- merge(full_rows, sens_rows, by = c("Variable"), suffixes = c("_Full", "_Sensitivity"), all = TRUE, sort = FALSE)
      if (nrow(cmp) == 0) return(data.frame())
      
      full_n <- if (nrow(full_diag) > 0) full_diag$N[1] else NA_real_
      sens_n <- if (nrow(sens_obj$diagnostics) > 0) sens_obj$diagnostics$N[1] else NA_real_
      full_ci <- if (nrow(full_diag) > 0) full_diag$Concentration_Index[1] else NA_real_
      sens_ci <- if (nrow(sens_obj$diagnostics) > 0) sens_obj$diagnostics$Concentration_Index[1] else NA_real_
      
      full_rank_source <- full_rows %>%
        mutate(abs_pc = abs(Percentage_contribution)) %>%
        arrange(desc(abs_pc), Variable) %>%
        mutate(Contribution_rank_Full = row_number()) %>%
        select(Variable, Contribution_rank_Full)
      
      sens_rank_source <- sens_rows %>%
        mutate(abs_pc = abs(Percentage_contribution)) %>%
        arrange(desc(abs_pc), Variable) %>%
        mutate(Contribution_rank_Sensitivity = row_number()) %>%
        select(Variable, Contribution_rank_Sensitivity)
      
      cmp %>%
        left_join(full_rank_source, by = "Variable") %>%
        left_join(sens_rank_source, by = "Variable") %>%
        mutate(
          Measure = measure_name,
          Result_ID = result_id,
          Outcome = full_obj$outcome_name,
          Age_group = full_obj$age_group,
          Year = full_obj$year,
          Exclusion_type = exclusion_type,
          Excluded_country = excluded_country,
          Excluded_country_code = excluded_country_code,
          N_Full = full_n,
          N_Sensitivity = sens_n,
          N_Change = sens_n - full_n,
          Outcome_CI_Full = full_ci,
          Outcome_CI_Sensitivity = sens_ci,
          Outcome_CI_Change = sens_ci - full_ci,
          Outcome_CI_Absolute_Change = abs(sens_ci - full_ci),
          Beta_Change = Beta_Sensitivity - Beta_Full,
          Beta_Absolute_Change = abs(Beta_Sensitivity - Beta_Full),
          Beta_Sign_Full = case_when(is.na(Beta_Full) ~ NA_character_, Beta_Full > 0 ~ "Positive", Beta_Full < 0 ~ "Negative", TRUE ~ "Zero"),
          Beta_Sign_Sensitivity = case_when(is.na(Beta_Sensitivity) ~ NA_character_, Beta_Sensitivity > 0 ~ "Positive", Beta_Sensitivity < 0 ~ "Negative", TRUE ~ "Zero"),
          Beta_Sign_Changed = !is.na(Beta_Sign_Full) & !is.na(Beta_Sign_Sensitivity) & Beta_Sign_Full != Beta_Sign_Sensitivity,
          CI_Change = CI_Sensitivity - CI_Full,
          CI_Absolute_Change = abs(CI_Sensitivity - CI_Full),
          Elasticity_Change = Elasticity_Sensitivity - Elasticity_Full,
          Elasticity_Absolute_Change = abs(Elasticity_Sensitivity - Elasticity_Full),
          Contribution_Change = Contribution_Sensitivity - Contribution_Full,
          Contribution_Absolute_Change = abs(Contribution_Sensitivity - Contribution_Full),
          Percentage_contribution_Change = Percentage_contribution_Sensitivity - Percentage_contribution_Full,
          Percentage_contribution_Absolute_Change = abs(Percentage_contribution_Sensitivity - Percentage_contribution_Full),
          Contribution_rank_Changed = !is.na(Contribution_rank_Full) & !is.na(Contribution_rank_Sensitivity) & Contribution_rank_Full != Contribution_rank_Sensitivity
        ) %>%
        select(
          Measure, Result_ID, Outcome, Age_group, Year, Exclusion_type, Excluded_country, Excluded_country_code,
          Variable, N_Full, N_Sensitivity, N_Change, Outcome_CI_Full, Outcome_CI_Sensitivity, Outcome_CI_Change,
          Outcome_CI_Absolute_Change, Beta_Full, Beta_Sensitivity, Beta_Change, Beta_Absolute_Change, Beta_Sign_Full,
          Beta_Sign_Sensitivity, Beta_Sign_Changed, Mean_Full, Mean_Sensitivity, CI_Full, CI_Sensitivity, CI_Change,
          CI_Absolute_Change, Elasticity_Full, Elasticity_Sensitivity, Elasticity_Change, Elasticity_Absolute_Change,
          Contribution_Full, Contribution_Sensitivity, Contribution_Change, Contribution_Absolute_Change,
          Percentage_contribution_Full, Percentage_contribution_Sensitivity, Percentage_contribution_Change,
          Percentage_contribution_Absolute_Change, Contribution_rank_Full, Contribution_rank_Sensitivity, Contribution_rank_Changed
        )
    }
    
    append_sens_rows <- function(sens_obj, exclusion_type, excluded_country, excluded_country_code) {
      if (is.null(sens_obj)) return(invisible(NULL))
      
      if (is.data.frame(sens_obj$decomposition) && nrow(sens_obj$decomposition) > 0) {
        decomposition_rows[[row_id]] <<- sens_obj$decomposition %>%
          mutate(
            Measure = measure_name, Result_ID = result_id, Exclusion_type = exclusion_type,
            Excluded_country = excluded_country, Excluded_country_code = excluded_country_code,
            N_Sensitivity = if (nrow(sens_obj$diagnostics) > 0) sens_obj$diagnostics$N[1] else NA_real_,
            Outcome_CI_Sensitivity = if (nrow(sens_obj$diagnostics) > 0) sens_obj$diagnostics$Concentration_Index[1] else NA_real_
          ) %>%
          select(
            Measure, Result_ID, Outcome, WHO_Region, Age_group, Year, Exclusion_type, Excluded_country,
            Excluded_country_code, Variable, Beta, Mean, CI, Elasticity, Contribution, Percentage_contribution,
            N_Sensitivity, Outcome_CI_Sensitivity
          )
      }
      
      cmp <- make_comparison(sens_obj, exclusion_type, excluded_country, excluded_country_code)
      if (nrow(cmp) > 0) comparison_rows[[row_id]] <<- cmp
      
      if (is.data.frame(sens_obj$HC3) && nrow(sens_obj$HC3) > 0) {
        hc3_rows[[row_id]] <<- sens_obj$HC3 %>%
          mutate(
            Measure = measure_name, Result_ID = result_id, Outcome = full_obj$outcome_name,
            Age_group = full_obj$age_group, Year = full_obj$year, Exclusion_type = exclusion_type,
            Excluded_country = excluded_country, Excluded_country_code = excluded_country_code
          ) %>%
          select(Measure, Result_ID, Outcome, Age_group, Year, Exclusion_type, Excluded_country, Excluded_country_code, everything())
      }
      
      if (is.data.frame(sens_obj$diagnostics) && nrow(sens_obj$diagnostics) > 0) {
        diagnostic_rows[[row_id]] <<- sens_obj$diagnostics %>%
          mutate(
            Measure = measure_name, Result_ID = result_id, Exclusion_type = exclusion_type,
            Excluded_country = excluded_country, Excluded_country_code = excluded_country_code
          ) %>%
          select(Measure, Result_ID, Exclusion_type, Excluded_country, Excluded_country_code, everything())
      }
      
      row_id <<- row_id + 1L
    }
    
    # 1. Individual exclusions
    for (j in seq_len(nrow(influential))) {
      excluded_code <- as.character(influential$country_code[j])
      excluded_name <- as.character(influential$country[j])
      if (is.na(excluded_code) || excluded_code == "") next
      
      sensitivity_data <- data[is.na(data$country_code) | as.character(data$country_code) != excluded_code, , drop = FALSE]
      
      sens_obj <- tryCatch(
        run_decomposition(
          data = sensitivity_data,
          outcome_var = full_obj$outcome_var,
          outcome_name = full_obj$outcome_name,
          age_group = full_obj$age_group,
          who_region = NULL,
          year_value = full_obj$year
        ),
        error = function(e) NULL
      )
      
      append_sens_rows(sens_obj, "Individual", excluded_name, excluded_code)
    }
    
    # 2. Joint exclusion of all flagged countries (runs for both all_age and under5)
    joint_codes <- unique(as.character(influential$country_code[!is.na(influential$country_code)]))
    joint_codes <- joint_codes[joint_codes != ""]
    
    if (length(joint_codes) > 0) {
      joint_data <- data[is.na(data$country_code) | !as.character(data$country_code) %in% joint_codes, , drop = FALSE]
      
      joint_obj <- tryCatch(
        run_decomposition(
          data = joint_data,
          outcome_var = full_obj$outcome_var,
          outcome_name = full_obj$outcome_name,
          age_group = full_obj$age_group,
          who_region = NULL,
          year_value = full_obj$year
        ),
        error = function(e) NULL
      )
      
      excluded_names <- paste(unique(as.character(influential$country)), collapse = "; ")
      excluded_codes <- paste(joint_codes, collapse = "; ")
      append_sens_rows(joint_obj, "Joint_all_flagged", excluded_names, excluded_codes)
    }
  }
  
  bind_or_empty <- function(x) if (length(x) == 0) data.frame() else bind_rows(x)
  
  list(
    decomposition = bind_or_empty(decomposition_rows),
    comparison = bind_or_empty(comparison_rows),
    HC3 = bind_or_empty(hc3_rows),
    diagnostics = bind_or_empty(diagnostic_rows)
  )
}

mortality_influence_sensitivity <- run_influence_sensitivity(mortality_results, dat_country, "Mortality")
incidence_influence_sensitivity <- run_influence_sensitivity(incidence_results, dat_country, "Incidence")

key_sensitivity_variables <- c("gni", "uhc", "water")

mortality_influence_key_contributions <- mortality_influence_sensitivity$comparison %>%
  filter(Variable %in% key_sensitivity_variables)

incidence_influence_key_contributions <- incidence_influence_sensitivity$comparison %>%
  filter(Variable %in% key_sensitivity_variables)

mortality_influence_coefficient_sign <- mortality_influence_sensitivity$comparison %>%
  select(
    Measure, Result_ID, Outcome, Age_group, Year, Exclusion_type, Excluded_country, Excluded_country_code,
    Variable, N_Full, N_Sensitivity, Beta_Full, Beta_Sensitivity, Beta_Sign_Full, Beta_Sign_Sensitivity,
    Beta_Sign_Changed, Contribution_rank_Full, Contribution_rank_Sensitivity, Contribution_rank_Changed
  )

incidence_influence_coefficient_sign <- incidence_influence_sensitivity$comparison %>%
  select(
    Measure, Result_ID, Outcome, Age_group, Year, Exclusion_type, Excluded_country, Excluded_country_code,
    Variable, N_Full, N_Sensitivity, Beta_Full, Beta_Sensitivity, Beta_Sign_Full, Beta_Sign_Sensitivity,
    Beta_Sign_Changed, Contribution_rank_Full, Contribution_rank_Sensitivity, Contribution_rank_Changed
  )

write.csv(mortality_influence_sensitivity$decomposition, "Table_Mortality_Influence_Sensitivity_Decomposition_2021.csv", row.names = FALSE)
write.csv(mortality_influence_sensitivity$comparison, "Table_Mortality_Influence_Sensitivity_Comparison_2021.csv", row.names = FALSE)
write.csv(mortality_influence_key_contributions, "Table_Mortality_Key_Contribution_Influence_Sensitivity_2021.csv", row.names = FALSE)
write.csv(mortality_influence_coefficient_sign, "Table_Mortality_Coefficient_Sign_Influence_Sensitivity_2021.csv", row.names = FALSE)
write.csv(mortality_influence_sensitivity$HC3, "Table_Mortality_Influence_Sensitivity_HC3_2021.csv", row.names = FALSE)
write.csv(mortality_influence_sensitivity$diagnostics, "Table_Mortality_Influence_Sensitivity_Diagnostics_2021.csv", row.names = FALSE)

write.csv(incidence_influence_sensitivity$decomposition, "Table_Incidence_Influence_Sensitivity_Decomposition_2021.csv", row.names = FALSE)
write.csv(incidence_influence_sensitivity$comparison, "Table_Incidence_Influence_Sensitivity_Comparison_2021.csv", row.names = FALSE)
write.csv(incidence_influence_key_contributions, "Table_Incidence_Key_Contribution_Influence_Sensitivity_2021.csv", row.names = FALSE)
write.csv(incidence_influence_coefficient_sign, "Table_Incidence_Coefficient_Sign_Influence_Sensitivity_2021.csv", row.names = FALSE)
write.csv(incidence_influence_sensitivity$HC3, "Table_Incidence_Influence_Sensitivity_HC3_2021.csv", row.names = FALSE)
write.csv(incidence_influence_sensitivity$diagnostics, "Table_Incidence_Influence_Sensitivity_Diagnostics_2021.csv", row.names = FALSE)

############################################################
# 23. BALANCED-COUNTRY SENSITIVITY ANALYSIS FOR CI TRENDS
############################################################

BALANCED_YEARS <- 2000:2021
N_BALANCED_YEARS <- length(BALANCED_YEARS)
BOOT_REPS <- 2000L
set.seed(20260925)

prepare_balanced_source <- function(data, value_var) {
  required_vars <- c("country_code", "outcome", "outcome_label", "age_group", "year", "gni", value_var)
  missing_vars <- setdiff(required_vars, names(data))
  if (length(missing_vars) > 0) {
    stop("Missing required columns in balanced source: ", paste(missing_vars, collapse = ", "))
  }

  data %>%
    mutate(
      year = as.integer(as.character(year)),
      gni = suppressWarnings(as.numeric(gni)),
      value = suppressWarnings(as.numeric(.data[[value_var]]))
    ) %>%
    filter(year %in% BALANCED_YEARS)
}

get_balanced_countries <- function(data, by_region = FALSE) {
  group_keys <- c("country_code", "outcome", "outcome_label", "age_group")
  if (by_region) {
    group_keys <- c("who_region", group_keys)
    data <- data %>% filter(!is.na(who_region), who_region != "")
  }

  data <- data %>% filter(!is.na(country_code), country_code != "")
  duplicate_keys <- c(group_keys, "year")

  duplicated_records <- data %>%
    count(across(all_of(duplicate_keys)), name = "n_records") %>%
    filter(n_records > 1)

  if (nrow(duplicated_records) > 0) {
    stop("Duplicate country-year records detected in balanced analysis. Resolve duplicates before continuing.")
  }

  balanced_ids <- data %>%
    group_by(across(all_of(group_keys))) %>%
    summarise(
      n_years = n_distinct(year),
      n_complete_years = sum(is.finite(value) & is.finite(gni)),
      .groups = "drop"
    ) %>%
    filter(n_years == N_BALANCED_YEARS, n_complete_years == N_BALANCED_YEARS) %>%
    select(all_of(group_keys))

  data %>%
    semi_join(balanced_ids, by = group_keys) %>%
    arrange(across(all_of(group_keys)), year)
}

mortality_balanced_source <- prepare_balanced_source(mortality_long, "mortality")
incidence_balanced_source <- prepare_balanced_source(incidence_long, "incidence")

mortality_balanced_global <- get_balanced_countries(mortality_balanced_source, by_region = FALSE)
incidence_balanced_global <- get_balanced_countries(incidence_balanced_source, by_region = FALSE)
mortality_balanced_region <- get_balanced_countries(mortality_balanced_source, by_region = TRUE)
incidence_balanced_region <- get_balanced_countries(incidence_balanced_source, by_region = TRUE)

############################################################
# 24. BALANCED ANNUAL RATE TRENDS WITH 95% CI
############################################################

calculate_balanced_rate_trend <- function(data, value_label) {
  group_vars <- c("outcome", "outcome_label", "age_group", "year")
  if ("who_region" %in% names(data)) group_vars <- c("who_region", group_vars)

  data %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      mean_rate = if (all(!is.finite(value))) NA_real_ else mean(value[is.finite(value)]),
      n_countries = sum(is.finite(value) & is.finite(gni)),
      .groups = "drop"
    ) %>%
    mutate(
      measure = value_label,
      sample = "Balanced",
      geography = ifelse("who_region" %in% names(.), "WHO region", "Global")
    ) %>%
    arrange(across(all_of(group_vars)))
}

mortality_balanced_trend_global <- calculate_balanced_rate_trend(mortality_balanced_global, "Mortality")
incidence_balanced_trend_global <- calculate_balanced_rate_trend(incidence_balanced_global, "Incidence")
mortality_balanced_trend_region <- calculate_balanced_rate_trend(mortality_balanced_region, "Mortality")
incidence_balanced_trend_region <- calculate_balanced_rate_trend(incidence_balanced_region, "Incidence")

mortality_rate_uncertainty_balanced_global <- make_rate_uncertainty(mortality_balanced_global, "value", "Mortality", FALSE, "Balanced")
mortality_rate_uncertainty_balanced_region <- make_rate_uncertainty(mortality_balanced_region, "value", "Mortality", TRUE, "Balanced")
incidence_rate_uncertainty_balanced_global <- make_rate_uncertainty(incidence_balanced_global, "value", "Incidence", FALSE, "Balanced")
incidence_rate_uncertainty_balanced_region <- make_rate_uncertainty(incidence_balanced_region, "value", "Incidence", TRUE, "Balanced")

############################################################
# 25. BALANCED CONCENTRATION INDEX TRENDS
############################################################

calculate_balanced_CI <- function(data) {
  group_vars <- c("outcome", "outcome_label", "age_group", "year")
  if ("who_region" %in% names(data)) group_vars <- c("who_region", group_vars)

  data %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      CI = concentration_index(value, gni),
      mean_rate = if (all(!is.finite(value))) NA_real_ else mean(value[is.finite(value)]),
      n_countries = sum(is.finite(value) & is.finite(gni)),
      .groups = "drop"
    ) %>%
    mutate(
      sample = "Balanced",
      geography = ifelse("who_region" %in% names(.), "WHO region", "Global"),
      direction = case_when(
        is.na(CI) ~ NA_character_,
        CI < 0 ~ "Pro-poor",
        CI > 0 ~ "Pro-rich",
        TRUE ~ "No socioeconomic inequality"
      )
    ) %>%
    arrange(across(all_of(group_vars)))
}

mortality_CI_balanced_global <- calculate_balanced_CI(mortality_balanced_global)
incidence_CI_balanced_global <- calculate_balanced_CI(incidence_balanced_global)
mortality_CI_balanced_region <- calculate_balanced_CI(mortality_balanced_region)
incidence_CI_balanced_region <- calculate_balanced_CI(incidence_balanced_region)

############################################################
# 26. BOOTSTRAP 95% CI FOR BALANCED CONCENTRATION INDEX TRENDS
# (FIXED: explicit by_region flag so Global is NOT grouped by who_region)
############################################################

make_balanced_CI_uncertainty <- function(data, by_region = FALSE) {
  group_vars <- c("outcome", "outcome_label", "age_group", "year")
  
  if (by_region) {
    group_vars <- c("who_region", group_vars)
  }
  
  data %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      z <- boot_ci_index(.x$value, .x$gni)
      data.frame(
        CI = unname(z["estimate"]),
        CI_lower95 = unname(z["lower"]),
        CI_upper95 = unname(z["upper"]),
        n_countries = unname(z["n"])
      )
    }) %>%
    ungroup() %>%
    mutate(
      sample = "Balanced",
      geography = ifelse(by_region, "WHO region", "Global")
    )
}

mortality_CI_uncertainty_balanced_global <- make_balanced_CI_uncertainty(mortality_balanced_global, by_region = FALSE)
incidence_CI_uncertainty_balanced_global <- make_balanced_CI_uncertainty(incidence_balanced_global, by_region = FALSE)
mortality_CI_uncertainty_balanced_region <- make_balanced_CI_uncertainty(mortality_balanced_region, by_region = TRUE)
incidence_CI_uncertainty_balanced_region <- make_balanced_CI_uncertainty(incidence_balanced_region, by_region = TRUE)
############################################################
# 27. ABSOLUTE CI CHANGE 2000 TO 2021 WITH 95% CI
############################################################

boot_CI_change <- function(data, value_var, gni_var = "gni", B = 2000L, conf = 0.95) {
  d2000 <- data %>% filter(year == 2000)
  d2021 <- data %>% filter(year == 2021)

  calc_ci_boot <- function(d) {
    y <- suppressWarnings(as.numeric(d[[value_var]]))
    g <- suppressWarnings(as.numeric(d[[gni_var]]))
    ok <- is.finite(y) & is.finite(g)
    y <- y[ok]
    g <- g[ok]
    n <- length(y)
    est <- concentration_index(y, g)

    if (n < 3 || !is.finite(est)) {
      return(list(est = est, vals = numeric(0), n = n))
    }

    vals <- replicate(B, {
      ii <- sample.int(n, n, replace = TRUE)
      concentration_index(y[ii], g[ii])
    })

    list(est = est, vals = vals[is.finite(vals)], n = n)
  }

  a <- calc_ci_boot(d2000)
  b <- calc_ci_boot(d2021)
  point <- b$est - a$est

  if (length(a$vals) < max(100, 0.5 * B) || length(b$vals) < max(100, 0.5 * B)) {
    return(c(
      CI_2000 = a$est, CI_2021 = b$est, absolute_CI_change = point,
      change_lower95 = NA_real_, change_upper95 = NA_real_,
      n_2000 = a$n, n_2021 = b$n
    ))
  }

  m <- min(length(a$vals), length(b$vals))
  diff_vals <- b$vals[seq_len(m)] - a$vals[seq_len(m)]
  alpha <- (1 - conf) / 2
  q <- quantile(diff_vals, c(alpha, 1 - alpha), names = FALSE, na.rm = TRUE)

  c(
    CI_2000 = a$est, CI_2021 = b$est, absolute_CI_change = point,
    change_lower95 = q[1], change_upper95 = q[2],
    n_2000 = a$n, n_2021 = b$n
  )
}

make_CI_change_uncertainty <- function(data, value_var, by_region = FALSE, sample_label = "Balanced") {
  if (by_region) {
    out <- data %>%
      group_by(who_region, outcome, outcome_label, age_group) %>%
      group_modify(~ {
        z <- boot_CI_change(.x, value_var)
        as.data.frame(as.list(z), check.names = FALSE)
      }) %>%
      ungroup()
  } else {
    out <- data %>%
      group_by(outcome, outcome_label, age_group) %>%
      group_modify(~ {
        z <- boot_CI_change(.x, value_var)
        as.data.frame(as.list(z), check.names = FALSE)
      }) %>%
      ungroup()
  }

  out %>%
    mutate(
      sample = sample_label,
      geography = ifelse(by_region, "WHO region", "Global"),
      relative_CI_change_percent = if_else(
        is.finite(CI_2000) & CI_2000 != 0,
        100 * absolute_CI_change / abs(CI_2000),
        NA_real_
      )
    )
}

# Unbalanced
mortality_CI_change_uncertainty_global <- make_CI_change_uncertainty(mortality_long, "mortality", FALSE, "Unbalanced")
mortality_CI_change_uncertainty_region <- make_CI_change_uncertainty(mortality_long, "mortality", TRUE, "Unbalanced")
incidence_CI_change_uncertainty_global <- make_CI_change_uncertainty(incidence_long, "incidence", FALSE, "Unbalanced")
incidence_CI_change_uncertainty_region <- make_CI_change_uncertainty(incidence_long, "incidence", TRUE, "Unbalanced")

# Balanced
mortality_CI_change_uncertainty_balanced_global <- make_CI_change_uncertainty(mortality_balanced_global, "value", FALSE, "Balanced")
mortality_CI_change_uncertainty_balanced_region <- make_CI_change_uncertainty(mortality_balanced_region, "value", TRUE, "Balanced")
incidence_CI_change_uncertainty_balanced_global <- make_CI_change_uncertainty(incidence_balanced_global, "value", FALSE, "Balanced")
incidence_CI_change_uncertainty_balanced_region <- make_CI_change_uncertainty(incidence_balanced_region, "value", TRUE, "Balanced")

# Attach CIs to point-estimate tables
mortality_CI_change_unbalanced_global_CI <- mortality_CI_change %>%
  left_join(
    mortality_CI_change_uncertainty_global %>%
      select(outcome, outcome_label, age_group, change_lower95, change_upper95, n_2000, n_2021),
    by = c("outcome", "outcome_label", "age_group")
  )

mortality_CI_change_unbalanced_region_CI <- mortality_CI_change_region %>%
  left_join(
    mortality_CI_change_uncertainty_region %>%
      select(who_region, outcome, outcome_label, age_group, change_lower95, change_upper95, n_2000, n_2021),
    by = c("who_region", "outcome", "outcome_label", "age_group")
  )

mortality_CI_change_balanced_global_CI <- mortality_CI_change_uncertainty_balanced_global
mortality_CI_change_balanced_region_CI <- mortality_CI_change_uncertainty_balanced_region

incidence_CI_change_unbalanced_global_CI <- incidence_CI_change %>%
  left_join(
    incidence_CI_change_uncertainty_global %>%
      select(outcome, outcome_label, age_group, change_lower95, change_upper95, n_2000, n_2021),
    by = c("outcome", "outcome_label", "age_group")
  )

incidence_CI_change_unbalanced_region_CI <- incidence_CI_change_region %>%
  left_join(
    incidence_CI_change_uncertainty_region %>%
      select(who_region, outcome, outcome_label, age_group, change_lower95, change_upper95, n_2000, n_2021),
    by = c("who_region", "outcome", "outcome_label", "age_group")
  )

incidence_CI_change_balanced_global_CI <- incidence_CI_change_uncertainty_balanced_global
incidence_CI_change_balanced_region_CI <- incidence_CI_change_uncertainty_balanced_region

############################################################
# 28. BALANCED COUNTRY COUNTS
############################################################

balanced_country_counts_global <- bind_rows(
  mortality_balanced_global %>%
    distinct(country_code, outcome, age_group) %>%
    count(outcome, age_group, name = "n_balanced_countries") %>%
    mutate(measure = "Mortality"),
  incidence_balanced_global %>%
    distinct(country_code, outcome, age_group) %>%
    count(outcome, age_group, name = "n_balanced_countries") %>%
    mutate(measure = "Incidence")
) %>%
  select(measure, everything())

balanced_country_counts_region <- bind_rows(
  mortality_balanced_region %>%
    distinct(country_code, who_region, outcome, age_group) %>%
    count(who_region, outcome, age_group, name = "n_balanced_countries") %>%
    mutate(measure = "Mortality"),
  incidence_balanced_region %>%
    distinct(country_code, who_region, outcome, age_group) %>%
    count(who_region, outcome, age_group, name = "n_balanced_countries") %>%
    mutate(measure = "Incidence")
) %>%
  select(measure, everything())

safe_file_name <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9]+", "_") %>%
    str_replace_all("_+", "_") %>%
    str_remove("^_") %>%
    str_remove("_$")
}

who_plot_regions <- sort(unique(c(
  mortality_balanced_region$who_region,
  incidence_balanced_region$who_region
)))
who_plot_regions <- who_plot_regions[!is.na(who_plot_regions) & nzchar(who_plot_regions)]
############################################################
# 30. PUBLICATION-READY FIGURES (REVISED FOR PEER REVIEW)
# - Clean taxonomic grouping (max 4-6 pathogens per figure)
# - Proper italicized scientific names (via plotmath expressions)
# - Subpanel labels (A), (B), etc.
# - 95% bootstrap CI horizontal error bars in 2021 Dot Plots
############################################################

# Helper: Map raw outcome names to clean scientific labels & plotmath expressions
parse_pathogen_metadata <- function(df) {
  df %>%
    mutate(
      raw_low = tolower(outcome),
      pathogen_key = case_when(
        str_detect(raw_low, "all_foodborne_etiologies|all_taxa") ~ "ALL",
        str_detect(raw_low, "campylobacter") ~ "CAMP",
        str_detect(raw_low, "cryptosporid") ~ "CRYP",
        str_detect(raw_low, "cyclospora") ~ "CYCL",
        str_detect(raw_low, "entamoeba|histolytica") ~ "ENTA",
        str_detect(raw_low, "eaec|enteroaggregative") ~ "EAEC",
        str_detect(raw_low, "epec|enteropathogenic") ~ "EPEC",
        str_detect(raw_low, "etec|enterotoxigenic") ~ "ETEC",
        str_detect(raw_low, "giardia") ~ "GIAR",
        str_detect(raw_low, "norovirus") ~ "NORO",
        str_detect(raw_low, "rotavirus") ~ "ROTA",
        str_detect(raw_low, "salmonella") ~ "SALM",
        str_detect(raw_low, "shigella") ~ "SHIG",
        str_detect(raw_low, "stec|shiga") ~ "STEC",
        str_detect(raw_low, "vibrio|cholerae") ~ "VIBR",
        TRUE ~ outcome_label
      ),
      taxon_group = case_when(
        pathogen_key %in% c("ROTA", "NORO", "CRYP", "GIAR", "ENTA", "CYCL") ~ "GroupA_Viruses_Protozoa",
        pathogen_key %in% c("ETEC", "EPEC", "EAEC", "STEC") ~ "GroupB_Ecoli_Pathotypes",
        pathogen_key %in% c("SHIG", "CAMP", "SALM", "VIBR") ~ "GroupC_Other_Bacteria",
        TRUE ~ "Combined"
      ),
      taxon_title = case_when(
        taxon_group == "GroupA_Viruses_Protozoa" ~ "Viruses and Protozoa",
        taxon_group == "GroupB_Ecoli_Pathotypes" ~ "Diarrheagenic E. coli Pathotypes",
        taxon_group == "GroupC_Other_Bacteria" ~ "Other Enteric Bacteria",
        TRUE ~ "All Foodborne Etiologies"
      ),
      # Plain clean name (for ordering & diagnostics)
      clean_name = case_when(
        pathogen_key == "ALL"  ~ "All foodborne etiologies",
        pathogen_key == "CAMP" ~ "Campylobacter spp.",
        pathogen_key == "CRYP" ~ "Cryptosporidium spp.",
        pathogen_key == "CYCL" ~ "Cyclospora cayetanensis",
        pathogen_key == "ENTA" ~ "Entamoeba histolytica",
        pathogen_key == "EAEC" ~ "Enteroaggregative E. coli (EAEC)",
        pathogen_key == "EPEC" ~ "Enteropathogenic E. coli (EPEC)",
        pathogen_key == "ETEC" ~ "Enterotoxigenic E. coli (ETEC)",
        pathogen_key == "GIAR" ~ "Giardia spp.",
        pathogen_key == "NORO" ~ "Norovirus",
        pathogen_key == "ROTA" ~ "Rotavirus",
        pathogen_key == "SALM" ~ "Non-typhoidal Salmonella spp.",
        pathogen_key == "SHIG" ~ "Shigella spp.",
        pathogen_key == "STEC" ~ "Shiga toxin-producing E. coli (STEC)",
        pathogen_key == "VIBR" ~ "Vibrio cholerae",
        TRUE ~ outcome_label
      ),
      # Plotmath string for proper italicized scientific names
      sci_expr = case_when(
        pathogen_key == "ALL"  ~ "bold('All foodborne etiologies')",
        pathogen_key == "CAMP" ~ "italic('Campylobacter')~'spp.'",
        pathogen_key == "CRYP" ~ "italic('Cryptosporidium')~'spp.'",
        pathogen_key == "CYCL" ~ "italic('Cyclospora cayetanensis')",
        pathogen_key == "ENTA" ~ "italic('Entamoeba histolytica')",
        pathogen_key == "EAEC" ~ "'Enteroaggregative'~italic('E. coli')~'(EAEC)'",
        pathogen_key == "EPEC" ~ "'Enteropathogenic'~italic('E. coli')~'(EPEC)'",
        pathogen_key == "ETEC" ~ "'Enterotoxigenic'~italic('E. coli')~'(ETEC)'",
        pathogen_key == "GIAR" ~ "italic('Giardia')~'spp.'",
        pathogen_key == "NORO" ~ "'Norovirus'",
        pathogen_key == "ROTA" ~ "'Rotavirus'",
        pathogen_key == "SALM" ~ "'Non-typhoidal'~italic('Salmonella')~'spp.'",
        pathogen_key == "SHIG" ~ "italic('Shigella')~'spp.'",
        pathogen_key == "STEC" ~ "'Shiga toxin-producing'~italic('E. coli')~'(STEC)'",
        pathogen_key == "VIBR" ~ "italic('Vibrio cholerae')",
        TRUE ~ paste0("'", clean_name, "'")
      )
    )
}

# High-contrast Okabe-Ito colorblind-safe palette (up to 6 lines per panel)
okabe_ito_6 <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")

# Add (A)-(F) panel labels to WHO regions
label_who_regions <- function(df) {
  region_map <- c(
    "Africa"                = "(A) Africa",
    "Americas"              = "(B) Americas",
    "Eastern Mediterranean" = "(C) Eastern Mediterranean",
    "Europe"                = "(D) Europe",
    "South-East Asia"       = "(E) South-East Asia",
    "Western Pacific"       = "(F) Western Pacific"
  )
  df %>%
    mutate(
      region_panel = ifelse(who_region %in% names(region_map), region_map[who_region], who_region),
      region_panel = factor(region_panel, levels = unname(region_map))
    )
}

############################################################
# 30B. SOCIOECONOMIC INEQUALITY DOT PLOTS WITH 95% CIs, 2021
# (Replaces old Figures 5 & 6 — now includes 95% error bars & italicized names)
############################################################

dotplot_figure_root <- "Figures_Inequality_DotPlots_2021"
dir.create(dotplot_figure_root, showWarnings = FALSE, recursive = TRUE)

make_2021_ci_dotplot_with_errorbars <- function(ci_uncert_data, measure_lower, age_filter, panel_tag) {
  d <- ci_uncert_data %>%
    filter(year == 2021, age_group == age_filter, is.finite(CI)) %>%
    parse_pathogen_metadata() %>%
    arrange(CI) %>%
    mutate(
      clean_name = factor(clean_name, levels = unique(clean_name))
    )
  
  if (nrow(d) == 0) return(NULL)
  
  expr_labels <- setNames(parse(text = d$sci_expr), d$clean_name)
  
  ci_min <- min(d$CI, na.rm = TRUE)
  ci_max <- max(d$CI, na.rm = TRUE)
  
  color_scale <- if (ci_min < 0 && ci_max <= 0) {
    scale_color_gradient(
      name = "Concentration\nIndex (2021)",
      low = "#08519C",
      high = "#6BAED6"
    )
  } else {
    scale_color_gradient2(
      name = "Concentration\nIndex (2021)",
      low = "#2166AC",
      mid = "#878787",
      high = "#B2182B",
      midpoint = 0
    )
  }
  
  age_title <- ifelse(age_filter == "under5", "Children younger than 5 years", "All ages")
  
  ggplot(d, aes(x = CI, y = clean_name, color = CI)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.65, color = "grey30") +
    geom_errorbarh(
      aes(xmin = CI_lower95, xmax = CI_upper95),
      height = 0.25,
      linewidth = 0.65,
      alpha = 0.85,
      na.rm = TRUE
    ) +
    geom_point(size = 3.2, na.rm = TRUE) +
    scale_y_discrete(labels = expr_labels) +
    color_scale +
    labs(
      title = paste0(panel_tag, " ", age_title),
      x = "Concentration Index, 2021 (95% bootstrap CI)",
      y = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12.5),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 9.5, color = "black"),
      legend.position = "right"
    )
}

# Generate 2021 Dot Plots with 95% CI error bars for All ages and Under-5
for (ms in c("Mortality", "Incidence")) {
  src_uncert <- if (ms == "Mortality") {
    mortality_CI_uncertainty_unbalanced_global
  } else {
    incidence_CI_uncertainty_unbalanced_global
  }
  
  p_all <- make_2021_ci_dotplot_with_errorbars(src_uncert, tolower(ms), "all_age", "(A)")
  p_u5  <- make_2021_ci_dotplot_with_errorbars(src_uncert, tolower(ms), "under5", "(B)")
  
  if (!is.null(p_all)) {
    ggsave(
      filename = file.path(dotplot_figure_root, paste0(ms, "_CI_DotPlot_2021_AllAges_95CI.png")),
      plot = p_all, width = 9.5, height = 6.5, dpi = 400, bg = "white"
    )
  }
  if (!is.null(p_u5)) {
    ggsave(
      filename = file.path(dotplot_figure_root, paste0(ms, "_CI_DotPlot_2021_Under5_95CI.png")),
      plot = p_u5, width = 9.5, height = 6.5, dpi = 400, bg = "white"
    )
  }
}

############################################################
# 30C. CLEAN GROUPED PATHOGEN RATE TRENDS (STRATIFIED BY TAXON)
# Avoids 15 overlapping lines per panel; uses (A)-(F) region labels
############################################################

rate_figure_root <- "Figures_Balanced_Pathogen_Comparisons"
dir.create(rate_figure_root, showWarnings = FALSE, recursive = TRUE)

make_grouped_pathogen_rate_plot <- function(data, age_value, measure, taxon_grp) {
  d <- data %>%
    filter(age_group == age_value, year >= 2000, year <= 2021) %>%
    filter(!str_detect(outcome, regex("all_foodborne_etiologies", ignore_case = TRUE))) %>%
    parse_pathogen_metadata() %>%
    filter(taxon_group == taxon_grp) %>%
    label_who_regions() %>%
    mutate(year = as.numeric(year), value = as.numeric(value)) %>%
    group_by(region_panel, pathogen_key, clean_name, sci_expr, taxon_title, year) %>%
    summarise(
      value = if (all(!is.finite(value))) NA_real_ else mean(value[is.finite(value)], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(clean_name, year)
  
  if (nrow(d) == 0) return(NULL)
  
  d <- d %>% mutate(clean_name = factor(clean_name, levels = unique(clean_name)))
  expr_map <- d %>% distinct(clean_name, sci_expr)
  legend_labels <- setNames(parse(text = expr_map$sci_expr), expr_map$clean_name)
  grp_title <- unique(d$taxon_title)[1]
  
  ggplot(d, aes(x = year, y = value, color = clean_name, group = clean_name)) +
    geom_line(linewidth = 0.85, alpha = 0.9, na.rm = TRUE) +
    geom_point(size = 1.1, alpha = 0.75, na.rm = TRUE) +
    facet_wrap(~ region_panel, ncol = 2, scales = "free_y") +
    scale_color_manual(values = okabe_ito_6, labels = legend_labels) +
    scale_x_continuous(breaks = c(2000, 2005, 2010, 2015, 2021), limits = c(2000, 2021)) +
    labs(
      title = paste0(grp_title, " — foodborne diarrheal ", tolower(measure), " trends (2000–2021)"),
      subtitle = paste0(
        ifelse(age_value == "under5", "Children younger than 5 years", "All ages"),
        "; balanced countries; unweighted country mean per 100,000"
      ),
      x = "Year",
      y = "Rate per 100,000",
      color = "Pathogen"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "grey30"),
      strip.text = element_text(face = "bold", size = 10.5, hjust = 0),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.text = element_text(size = 9.5)
    )
}

for (ag in c("all_age", "under5")) {
  for (ms in c("Mortality", "Incidence")) {
    src <- if (ms == "Mortality") mortality_balanced_region else incidence_balanced_region
    for (tg in c("GroupA_Viruses_Protozoa", "GroupB_Ecoli_Pathotypes", "GroupC_Other_Bacteria")) {
      p <- make_grouped_pathogen_rate_plot(src, ag, ms, tg)
      if (!is.null(p)) {
        ggsave(
          filename = file.path(
            rate_figure_root,
            paste0(ms, "_Trends_", ifelse(ag == "under5", "Under5", "AllAges"), "_", tg, ".png")
          ),
          plot = p, width = 12, height = 9.5, dpi = 400, bg = "white"
        )
      }
    }
  }
}

############################################################
# 30D. CLEAN GROUPED PATHOGEN CI TRENDS (STRATIFIED BY TAXON)
# Removes overlapping ribbons; plots clean point trajectories with CI = 0 reference
############################################################

pathogen_CI_figure_root <- "Figures_Balanced_Pathogen_CI_Comparisons"
dir.create(pathogen_CI_figure_root, showWarnings = FALSE, recursive = TRUE)

make_grouped_pathogen_CI_plot <- function(data, age_value, measure, taxon_grp) {
  d <- data %>%
    filter(age_group == age_value, year >= 2000, year <= 2021, is.finite(CI)) %>%
    filter(!str_detect(outcome, regex("all_foodborne_etiologies", ignore_case = TRUE))) %>%
    parse_pathogen_metadata() %>%
    filter(taxon_group == taxon_grp) %>%
    label_who_regions() %>%
    arrange(clean_name, year)
  
  if (nrow(d) == 0) return(NULL)
  
  d <- d %>% mutate(clean_name = factor(clean_name, levels = unique(clean_name)))
  expr_map <- d %>% distinct(clean_name, sci_expr)
  legend_labels <- setNames(parse(text = expr_map$sci_expr), expr_map$clean_name)
  grp_title <- unique(d$taxon_title)[1]
  
  ggplot(d, aes(x = year, y = CI, color = clean_name, group = clean_name)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.55, color = "grey30") +
    geom_line(linewidth = 0.85, alpha = 0.9, na.rm = TRUE) +
    geom_point(size = 1.1, alpha = 0.75, na.rm = TRUE) +
    facet_wrap(~ region_panel, ncol = 2) +
    scale_color_manual(values = okabe_ito_6, labels = legend_labels) +
    scale_x_continuous(breaks = c(2000, 2005, 2010, 2015, 2021), limits = c(2000, 2021)) +
    labs(
      title = paste0(grp_title, " — concentration index trends in ", tolower(measure), " (2000–2021)"),
      subtitle = paste0(
        ifelse(age_value == "under5", "Children younger than 5 years", "All ages"),
        "; balanced countries; CI < 0 indicates pro-poor inequality"
      ),
      x = "Year",
      y = "Concentration Index",
      color = "Pathogen"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 10, color = "grey30"),
      strip.text = element_text(face = "bold", size = 10.5, hjust = 0),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.text = element_text(size = 9.5)
    )
}

for (ag in c("all_age", "under5")) {
  for (ms in c("Mortality", "Incidence")) {
    src <- if (ms == "Mortality") mortality_CI_uncertainty_balanced_region else incidence_CI_uncertainty_balanced_region
    for (tg in c("GroupA_Viruses_Protozoa", "GroupB_Ecoli_Pathotypes", "GroupC_Other_Bacteria")) {
      p <- make_grouped_pathogen_CI_plot(src, ag, ms, tg)
      if (!is.null(p)) {
        ggsave(
          filename = file.path(
            pathogen_CI_figure_root,
            paste0(ms, "_CI_", ifelse(ag == "under5", "Under5", "AllAges"), "_", tg, ".png")
          ),
          plot = p, width = 12, height = 9.5, dpi = 400, bg = "white"
        )
      }
    }
  }
}

cat("\n====================================================\n")
cat("REVISED PUBLICATION FIGURES GENERATED SUCCESSFULLY\n")
cat("====================================================\n")

############################################################
# 31. PREPARE DECOMPOSITION INPUT DATA FOR EXCEL
############################################################

prepare_decomposition_input_table <- function(result_list, measure_name) {
  output <- list()
  if (length(result_list) == 0) return(data.frame())

  for (nm in names(result_list)) {
    obj <- result_list[[nm]]
    if (is.null(obj)) next
    x <- obj$data
    if (!is.data.frame(x) || nrow(x) == 0) next
    x$Measure <- measure_name
    x$Result_ID <- nm
    output[[nm]] <- x
  }

  if (length(output) == 0) return(data.frame())
  bind_rows(output)
}

mortality_decomposition_input_2021 <- prepare_decomposition_input_table(mortality_results, "Mortality")
incidence_decomposition_input_2021 <- prepare_decomposition_input_table(incidence_results, "Incidence")

############################################################
# 32. EXPORT ALL RESULTS TO ONE EXCEL WORKBOOK
############################################################

decomposition_status <- bind_rows(
  mortality_diagnostics %>% mutate(Measure = "Mortality"),
  incidence_diagnostics %>% mutate(Measure = "Incidence")
) %>%
  arrange(Measure, Age_group, Outcome)

safe_excel_df <- function(x) {
  if (is.null(x)) return(data.frame(Status = "Object is NULL", stringsAsFactors = FALSE))
  if (!is.data.frame(x)) return(data.frame(Status = "Object is not a data.frame", stringsAsFactors = FALSE))
  if (nrow(x) == 0) return(data.frame(Status = "No rows returned by the analysis", stringsAsFactors = FALSE))
  x
}

balanced_excel_sheets <- list(
  Decomposition_Status = safe_excel_df(decomposition_status),
  Mortality_Decomposition_2021 = safe_excel_df(mortality_decomposition),
  Incidence_Decomposition_2021 = safe_excel_df(incidence_decomposition),
  Mortality_HC3_2021 = safe_excel_df(mortality_HC3),
  Incidence_HC3_2021 = safe_excel_df(incidence_HC3),
  Mortality_Diagnostics_2021 = safe_excel_df(mortality_diagnostics),
  Incidence_Diagnostics_2021 = safe_excel_df(incidence_diagnostics),
  Mortality_Cook_2021 = safe_excel_df(mortality_Cook),
  Mortality_Influential_2021 = safe_excel_df(mortality_influential),
  Incidence_Cook_2021 = safe_excel_df(incidence_Cook),
  Incidence_Influential_2021 = safe_excel_df(incidence_influential),
  Mortality_Decomp_Input_2021 = safe_excel_df(mortality_decomposition_input_2021),
  Incidence_Decomp_Input_2021 = safe_excel_df(incidence_decomposition_input_2021),
  Mortality_Influence_Sensitivity_Decomposition = safe_excel_df(mortality_influence_sensitivity$decomposition),
  Mortality_Influence_Sensitivity_Comparison = safe_excel_df(mortality_influence_sensitivity$comparison),
  Mortality_Key_Contribution_Sensitivity = safe_excel_df(mortality_influence_key_contributions),
  Mortality_Coefficient_Sign_Sensitivity = safe_excel_df(mortality_influence_coefficient_sign),
  Mortality_Influence_Sensitivity_HC3 = safe_excel_df(mortality_influence_sensitivity$HC3),
  Mortality_Influence_Sensitivity_Diagnostics = safe_excel_df(mortality_influence_sensitivity$diagnostics),
  Incidence_Influence_Sensitivity_Decomposition = safe_excel_df(incidence_influence_sensitivity$decomposition),
  Incidence_Influence_Sensitivity_Comparison = safe_excel_df(incidence_influence_sensitivity$comparison),
  Incidence_Key_Contribution_Sensitivity = safe_excel_df(incidence_influence_key_contributions),
  Incidence_Coefficient_Sign_Sensitivity = safe_excel_df(incidence_influence_coefficient_sign),
  Incidence_Influence_Sensitivity_HC3 = safe_excel_df(incidence_influence_sensitivity$HC3),
  Incidence_Influence_Sensitivity_Diagnostics = safe_excel_df(incidence_influence_sensitivity$diagnostics),
  Mortality_Unbalanced_Rate_Trend_Global = safe_excel_df(mortality_rate_uncertainty_unbalanced_global),
  Mortality_Unbalanced_Rate_Trend_WHO = safe_excel_df(mortality_rate_uncertainty_unbalanced_region),
  Incidence_Unbalanced_Rate_Trend_Global = safe_excel_df(incidence_rate_uncertainty_unbalanced_global),
  Incidence_Unbalanced_Rate_Trend_WHO = safe_excel_df(incidence_rate_uncertainty_unbalanced_region),
  Mortality_Balanced_Rate_Trend_Global = safe_excel_df(mortality_rate_uncertainty_balanced_global),
  Mortality_Balanced_Rate_Trend_WHO = safe_excel_df(mortality_rate_uncertainty_balanced_region),
  Incidence_Balanced_Rate_Trend_Global = safe_excel_df(incidence_rate_uncertainty_balanced_global),
  Incidence_Balanced_Rate_Trend_WHO = safe_excel_df(incidence_rate_uncertainty_balanced_region),
  Mortality_Unbalanced_CI_Global = safe_excel_df(mortality_CI_uncertainty_unbalanced_global),
  Mortality_Unbalanced_CI_WHO = safe_excel_df(mortality_CI_uncertainty_unbalanced_region),
  Incidence_Unbalanced_CI_Global = safe_excel_df(incidence_CI_uncertainty_unbalanced_global),
  Incidence_Unbalanced_CI_WHO = safe_excel_df(incidence_CI_uncertainty_unbalanced_region),
  Mortality_Unbalanced_CI_Change_Global_95CI = safe_excel_df(mortality_CI_change_uncertainty_global),
  Mortality_Unbalanced_CI_Change_WHO_95CI = safe_excel_df(mortality_CI_change_uncertainty_region),
  Incidence_Unbalanced_CI_Change_Global_95CI = safe_excel_df(incidence_CI_change_uncertainty_global),
  Incidence_Unbalanced_CI_Change_WHO_95CI = safe_excel_df(incidence_CI_change_uncertainty_region),
  Mortality_Balanced_CI_Change_Global_95CI = safe_excel_df(mortality_CI_change_uncertainty_balanced_global),
  Mortality_Balanced_CI_Change_WHO_95CI = safe_excel_df(mortality_CI_change_uncertainty_balanced_region),
  Incidence_Balanced_CI_Change_Global_95CI = safe_excel_df(incidence_CI_change_uncertainty_balanced_global),
  Incidence_Balanced_CI_Change_WHO_95CI = safe_excel_df(incidence_CI_change_uncertainty_balanced_region),
  Mortality_Balanced_CI_Global = safe_excel_df(mortality_CI_uncertainty_balanced_global),
  Mortality_Balanced_CI_WHO = safe_excel_df(mortality_CI_uncertainty_balanced_region),
  Mortality_Balanced_CI_Change_Global = safe_excel_df(mortality_CI_change_balanced_global_CI),
  Mortality_Balanced_CI_Change_WHO = safe_excel_df(mortality_CI_change_balanced_region_CI),
  Incidence_Balanced_CI_Global = safe_excel_df(incidence_CI_uncertainty_balanced_global),
  Incidence_Balanced_CI_WHO = safe_excel_df(incidence_CI_uncertainty_balanced_region),
  Incidence_Balanced_CI_Change_Global = safe_excel_df(incidence_CI_change_balanced_global_CI),
  Incidence_Balanced_CI_Change_WHO = safe_excel_df(incidence_CI_change_balanced_region_CI),
  Mortality_Balanced_Trend_Global = safe_excel_df(mortality_balanced_trend_global),
  Mortality_Balanced_Trend_WHO = safe_excel_df(mortality_balanced_trend_region),
  Incidence_Balanced_Trend_Global = safe_excel_df(incidence_balanced_trend_global),
  Incidence_Balanced_Trend_WHO = safe_excel_df(incidence_balanced_trend_region),
  Mortality_Unbalanced_Trend_Global = safe_excel_df(mortality_trend),
  Mortality_Unbalanced_Trend_WHO = safe_excel_df(mortality_trend_region),
  Incidence_Unbalanced_Trend_Global = safe_excel_df(incidence_trend),
  Incidence_Unbalanced_Trend_WHO = safe_excel_df(incidence_trend_region),
  Mortality_Unbalanced_CI_Change_Global = safe_excel_df(mortality_CI_change_unbalanced_global_CI),
  Mortality_Unbalanced_CI_Change_WHO = safe_excel_df(mortality_CI_change_unbalanced_region_CI),
  Incidence_Unbalanced_CI_Change_Global = safe_excel_df(incidence_CI_change_unbalanced_global_CI),
  Incidence_Unbalanced_CI_Change_WHO = safe_excel_df(incidence_CI_change_unbalanced_region_CI),
  Balanced_Country_Counts_Global = safe_excel_df(balanced_country_counts_global),
  Balanced_Country_Counts_WHO = safe_excel_df(balanced_country_counts_region)
)

output_excel <- "FINAL_BALANCED_ANALYSIS_GLOBAL_WHO_2000_2021.xlsx"
writexl::write_xlsx(balanced_excel_sheets, path = output_excel)

write.csv(mortality_CI_uncertainty_balanced_global, "Mortality_CI_Global_BalancedCountries_Bootstrap95CI.csv", row.names = FALSE)
write.csv(incidence_CI_uncertainty_balanced_global, "Incidence_CI_Global_BalancedCountries_Bootstrap95CI.csv", row.names = FALSE)
write.csv(mortality_CI_uncertainty_balanced_region, "Mortality_CI_WHO_BalancedCountries_Bootstrap95CI.csv", row.names = FALSE)
write.csv(incidence_CI_uncertainty_balanced_region, "Incidence_CI_WHO_BalancedCountries_Bootstrap95CI.csv", row.names = FALSE)

############################################################
# 33. FINAL CHECKS
############################################################

cat("\n====================================================\n")
cat("BALANCED ANALYSIS COMPLETED\n")
cat("====================================================\n")
cat("WHO regions detected: ", paste(who_regions, collapse = ", "), "\n", sep = "")
cat("WHO regions used in pathogen figures: ", paste(who_plot_regions, collapse = ", "), "\n", sep = "")
cat("\nTwo 2021 CI dot plots generated:\n  1. Mortality\n  2. Incidence\n")
cat("\nFour comparative pathogen rate figures generated:\n")
cat("  1. Incidence - All ages\n  2. Incidence - Under 5\n  3. Mortality - All ages\n  4. Mortality - Under 5\n")
cat("\nFour comparative pathogen CI figures generated:\n")
cat("  1. Incidence CI - All ages\n  2. Incidence CI - Under 5\n  3. Mortality CI - All ages\n  4. Mortality CI - Under 5\n")
cat("\nDot plots directory: ", dotplot_figure_root, "/\n", sep = "")
cat("Rate figures directory: ", rate_figure_root, "/\n", sep = "")
cat("CI figures directory: ", pathogen_CI_figure_root, "/\n", sep = "")
cat("Excel workbook: ", output_excel, "\n", sep = "")
cat("====================================================\n")

#=======================================================================================
############################################################
# SECTION 34. POPULATION-WEIGHTED SENSITIVITY ANALYSIS
# (Tables and Excel outputs only)
############################################################

WEIGHTED_BOOT_REPS <- 2000L
WEIGHTED_SEED <- 20261209L
BALANCED_YEARS <- 2000:2021

set.seed(WEIGHTED_SEED)

weighted_output_root <- "Population_Weighted_Sensitivity"
dir.create(weighted_output_root, showWarnings = FALSE, recursive = TRUE)

population_lookup <- dat_country %>%
  transmute(
    country_code,
    year = as.integer(as.character(year)),
    population = suppressWarnings(as.numeric(population)),
    population_5_years = suppressWarnings(as.numeric(population_5_years))
  )

if (anyDuplicated(population_lookup[c("country_code", "year")]) > 0) {
  stop("Duplicate country-year population records detected in dat_country.")
}

add_age_appropriate_weight <- function(data) {
  data %>%
    mutate(year = as.integer(as.character(year))) %>%
    left_join(population_lookup, by = c("country_code", "year")) %>%
    mutate(
      gni = suppressWarnings(as.numeric(gni)),
      population_weight = dplyr::case_when(
        age_group == "under5" ~ population_5_years,
        age_group == "all_age" ~ population,
        TRUE ~ NA_real_
      ),
      weight_source = dplyr::case_when(
        age_group == "under5" ~ "Population younger than 5 years",
        age_group == "all_age" ~ "Total population",
        TRUE ~ NA_character_
      ),
      population_weight = ifelse(
        is.finite(population_weight) & population_weight > 0,
        population_weight, NA_real_
      )
    )
}

mortality_weighted_long <- add_age_appropriate_weight(mortality_long)
incidence_weighted_long <- add_age_appropriate_weight(incidence_long)

weighted_data_quality <- bind_rows(
  mortality_weighted_long %>%
    transmute(measure = "Mortality", age_group, weight_source, gni, population_weight, outcome_value = mortality),
  incidence_weighted_long %>%
    transmute(measure = "Incidence", age_group, weight_source, gni, population_weight, outcome_value = incidence)
) %>%
  group_by(measure, age_group, weight_source) %>%
  summarise(
    n_rows = n(),
    n_valid_outcome = sum(is.finite(outcome_value)),
    n_valid_gni = sum(is.finite(gni)),
    n_valid_weights = sum(is.finite(population_weight) & population_weight > 0),
    n_complete_for_weighted_CI = sum(
      is.finite(outcome_value) & is.finite(gni) & is.finite(population_weight) & population_weight > 0
    ),
    .groups = "drop"
  )

weighted_mean_safe <- function(y, w) {
  ok <- is.finite(y) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(y[ok] * w[ok]) / sum(w[ok])
}

weighted_fractional_rank <- function(gni, w) {
  ok <- is.finite(gni) & is.finite(w) & w > 0
  out <- rep(NA_real_, length(gni))
  if (!any(ok)) return(out)

  original_index <- which(ok)
  ord <- order(gni[ok], method = "radix")
  g_sorted <- gni[ok][ord]
  w_sorted <- w[ok][ord]

  tie_run <- rle(g_sorted)
  group_id_sorted <- rep(seq_along(tie_run$lengths), tie_run$lengths)
  group_weight <- as.numeric(rowsum(w_sorted, group_id_sorted, reorder = FALSE)[, 1])

  cumulative_before <- c(0, head(cumsum(group_weight), -1))
  rank_by_group <- (cumulative_before + 0.5 * group_weight) / sum(group_weight)
  rank_sorted <- rank_by_group[group_id_sorted]

  out[original_index[ord]] <- rank_sorted
  out
}

weighted_concentration_index <- function(y, gni, w) {
  ok <- is.finite(y) & is.finite(gni) & is.finite(w) & w > 0
  y <- y[ok]; gni <- gni[ok]; w <- w[ok]
  if (length(y) < 3L) return(NA_real_)

  mu <- weighted_mean_safe(y, w)
  if (!is.finite(mu) || mu == 0) return(NA_real_)

  r <- weighted_fractional_rank(gni, w)
  ok_r <- is.finite(r)
  y <- y[ok_r]; w <- w[ok_r]; r <- r[ok_r]
  if (length(y) < 3L) return(NA_real_)

  mu <- weighted_mean_safe(y, w)
  r_bar <- weighted_mean_safe(r, w)
  if (!is.finite(mu) || mu == 0 || !is.finite(r_bar)) return(NA_real_)

  cov_wr <- sum(w * (y - mu) * (r - r_bar)) / sum(w)
  as.numeric(2 * cov_wr / mu)
}

boot_weighted_mean_ci <- function(y, w, B = WEIGHTED_BOOT_REPS, conf = 0.95) {
  ok <- is.finite(y) & is.finite(w) & w > 0
  y <- y[ok]; w <- w[ok]
  n <- length(y)
  estimate <- weighted_mean_safe(y, w)

  if (n < 2L || !is.finite(estimate)) {
    return(c(estimate = estimate, lower = NA_real_, upper = NA_real_, n = n))
  }

  vals <- replicate(B, {
    ii <- sample.int(n, n, replace = TRUE)
    weighted_mean_safe(y[ii], w[ii])
  })
  vals <- vals[is.finite(vals)]
  if (length(vals) < max(100L, ceiling(0.5 * B))) {
    return(c(estimate = estimate, lower = NA_real_, upper = NA_real_, n = n))
  }

  qq <- quantile(vals, c((1 - conf) / 2, 1 - (1 - conf) / 2), na.rm = TRUE, names = FALSE, type = 7)
  c(estimate = estimate, lower = qq[1], upper = qq[2], n = n)
}

boot_weighted_ci <- function(y, gni, w, B = WEIGHTED_BOOT_REPS, conf = 0.95) {
  ok <- is.finite(y) & is.finite(gni) & is.finite(w) & w > 0
  y <- y[ok]; gni <- gni[ok]; w <- w[ok]
  n <- length(y)
  estimate <- weighted_concentration_index(y, gni, w)

  if (n < 3L || !is.finite(estimate)) {
    return(c(estimate = estimate, lower = NA_real_, upper = NA_real_, n = n))
  }

  vals <- replicate(B, {
    ii <- sample.int(n, n, replace = TRUE)
    weighted_concentration_index(y[ii], gni[ii], w[ii])
  })
  vals <- vals[is.finite(vals)]
  if (length(vals) < max(100L, ceiling(0.5 * B))) {
    return(c(estimate = estimate, lower = NA_real_, upper = NA_real_, n = n))
  }

  qq <- quantile(vals, c((1 - conf) / 2, 1 - (1 - conf) / 2), na.rm = TRUE, names = FALSE, type = 7)
  c(estimate = estimate, lower = qq[1], upper = qq[2], n = n)
}

make_weighted_rate_summary <- function(data, value_var, by_region = FALSE, sample_label = "Unbalanced") {
  group_vars <- c("outcome", "outcome_label", "age_group", "year")
  if (by_region) group_vars <- c("who_region", group_vars)

  data %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      z <- boot_weighted_mean_ci(.x[[value_var]], .x$population_weight)
      data.frame(
        weighted_mean_rate = unname(z["estimate"]),
        weighted_rate_lower95 = unname(z["lower"]),
        weighted_rate_upper95 = unname(z["upper"]),
        n_countries = as.integer(unname(z["n"])),
        total_population_weight = sum(.x$population_weight[is.finite(.x$population_weight) & .x$population_weight > 0], na.rm = TRUE)
      )
    }) %>%
    ungroup() %>%
    mutate(sample = sample_label, geography = if (by_region) "WHO region" else "Global")
}

make_weighted_CI_summary <- function(data, value_var, by_region = FALSE, sample_label = "Unbalanced") {
  group_vars <- c("outcome", "outcome_label", "age_group", "year")
  if (by_region) group_vars <- c("who_region", group_vars)

  data %>%
    group_by(across(all_of(group_vars))) %>%
    group_modify(~ {
      z <- boot_weighted_ci(.x[[value_var]], .x$gni, .x$population_weight)
      data.frame(
        weighted_CI = unname(z["estimate"]),
        weighted_CI_lower95 = unname(z["lower"]),
        weighted_CI_upper95 = unname(z["upper"]),
        n_countries = as.integer(unname(z["n"])),
        total_population_weight = sum(.x$population_weight[is.finite(.x$population_weight) & .x$population_weight > 0], na.rm = TRUE)
      )
    }) %>%
    ungroup() %>%
    mutate(
      sample = sample_label,
      geography = if (by_region) "WHO region" else "Global",
      direction = case_when(
        is.na(weighted_CI) ~ NA_character_,
        weighted_CI < 0 ~ "Pro-poor",
        weighted_CI > 0 ~ "Pro-rich",
        TRUE ~ "No socioeconomic inequality"
      )
    )
}

mortality_weighted_rate_unbalanced_global <- make_weighted_rate_summary(mortality_weighted_long, "mortality", FALSE, "Unbalanced")
mortality_weighted_rate_unbalanced_region <- make_weighted_rate_summary(mortality_weighted_long, "mortality", TRUE, "Unbalanced")
incidence_weighted_rate_unbalanced_global <- make_weighted_rate_summary(incidence_weighted_long, "incidence", FALSE, "Unbalanced")
incidence_weighted_rate_unbalanced_region <- make_weighted_rate_summary(incidence_weighted_long, "incidence", TRUE, "Unbalanced")

mortality_weighted_CI_unbalanced_global <- make_weighted_CI_summary(mortality_weighted_long, "mortality", FALSE, "Unbalanced")
mortality_weighted_CI_unbalanced_region <- make_weighted_CI_summary(mortality_weighted_long, "mortality", TRUE, "Unbalanced")
incidence_weighted_CI_unbalanced_global <- make_weighted_CI_summary(incidence_weighted_long, "incidence", FALSE, "Unbalanced")
incidence_weighted_CI_unbalanced_region <- make_weighted_CI_summary(incidence_weighted_long, "incidence", TRUE, "Unbalanced")

prepare_weighted_balanced <- function(data, value_var) {
  data %>%
    mutate(
      year = as.integer(as.character(year)),
      value = suppressWarnings(as.numeric(.data[[value_var]])),
      gni = suppressWarnings(as.numeric(gni)),
      population_weight = suppressWarnings(as.numeric(population_weight))
    ) %>%
    filter(year %in% BALANCED_YEARS)
}

get_weighted_balanced <- function(data, by_region = FALSE) {
  group_keys <- c("country_code", "outcome", "outcome_label", "age_group")
  if (by_region) {
    group_keys <- c("who_region", group_keys)
    data <- data %>% filter(!is.na(who_region), who_region != "")
  }

  data <- data %>% filter(!is.na(country_code), country_code != "")

  eligible_ids <- data %>%
    group_by(across(all_of(group_keys))) %>%
    summarise(
      n_years = n_distinct(year),
      n_complete = sum(year %in% BALANCED_YEARS & is.finite(value) & is.finite(gni) & is.finite(population_weight) & population_weight > 0),
      .groups = "drop"
    ) %>%
    filter(n_years == length(BALANCED_YEARS), n_complete == length(BALANCED_YEARS)) %>%
    select(all_of(group_keys))

  data %>%
    semi_join(eligible_ids, by = group_keys) %>%
    arrange(across(all_of(group_keys)), year)
}

mortality_weighted_source <- prepare_weighted_balanced(mortality_weighted_long, "mortality")
incidence_weighted_source <- prepare_weighted_balanced(incidence_weighted_long, "incidence")

mortality_weighted_balanced_global <- get_weighted_balanced(mortality_weighted_source, FALSE)
mortality_weighted_balanced_region <- get_weighted_balanced(mortality_weighted_source, TRUE)
incidence_weighted_balanced_global <- get_weighted_balanced(incidence_weighted_source, FALSE)
incidence_weighted_balanced_region <- get_weighted_balanced(incidence_weighted_source, TRUE)

mortality_weighted_rate_balanced_global <- make_weighted_rate_summary(mortality_weighted_balanced_global, "value", FALSE, "Balanced")
mortality_weighted_rate_balanced_region <- make_weighted_rate_summary(mortality_weighted_balanced_region, "value", TRUE, "Balanced")
incidence_weighted_rate_balanced_global <- make_weighted_rate_summary(incidence_weighted_balanced_global, "value", FALSE, "Balanced")
incidence_weighted_rate_balanced_region <- make_weighted_rate_summary(incidence_weighted_balanced_region, "value", TRUE, "Balanced")

mortality_weighted_CI_balanced_global <- make_weighted_CI_summary(mortality_weighted_balanced_global, "value", FALSE, "Balanced")
mortality_weighted_CI_balanced_region <- make_weighted_CI_summary(mortality_weighted_balanced_region, "value", TRUE, "Balanced")
incidence_weighted_CI_balanced_global <- make_weighted_CI_summary(incidence_weighted_balanced_global, "value", FALSE, "Balanced")
incidence_weighted_CI_balanced_region <- make_weighted_CI_summary(incidence_weighted_balanced_region, "value", TRUE, "Balanced")

boot_weighted_CI_change <- function(y0, gni0, w0, y1, gni1, w1, B = WEIGHTED_BOOT_REPS, conf = 0.95) {
  ok0 <- is.finite(y0) & is.finite(gni0) & is.finite(w0) & w0 > 0
  ok1 <- is.finite(y1) & is.finite(gni1) & is.finite(w1) & w1 > 0
  y0 <- y0[ok0]; gni0 <- gni0[ok0]; w0 <- w0[ok0]
  y1 <- y1[ok1]; gni1 <- gni1[ok1]; w1 <- w1[ok1]
  n0 <- length(y0); n1 <- length(y1)

  ci0 <- weighted_concentration_index(y0, gni0, w0)
  ci1 <- weighted_concentration_index(y1, gni1, w1)
  delta <- ci1 - ci0

  if (n0 < 3L || n1 < 3L || !is.finite(delta)) {
    return(c(estimate = delta, lower = NA_real_, upper = NA_real_, n_2000 = n0, n_2021 = n1))
  }

  vals <- replicate(B, {
    i0 <- sample.int(n0, n0, replace = TRUE)
    i1 <- sample.int(n1, n1, replace = TRUE)
    weighted_concentration_index(y1[i1], gni1[i1], w1[i1]) - weighted_concentration_index(y0[i0], gni0[i0], w0[i0])
  })
  vals <- vals[is.finite(vals)]
  if (length(vals) < max(100L, ceiling(0.5 * B))) {
    return(c(estimate = delta, lower = NA_real_, upper = NA_real_, n_2000 = n0, n_2021 = n1))
  }

  qq <- quantile(vals, c((1 - conf) / 2, 1 - (1 - conf) / 2), na.rm = TRUE, names = FALSE, type = 7)
  c(estimate = delta, lower = qq[1], upper = qq[2], n_2000 = n0, n_2021 = n1)
}

make_weighted_CI_change <- function(data, value_var, by_region = FALSE, sample_label = "Unbalanced") {
  keys <- c("outcome", "outcome_label", "age_group")
  if (by_region) keys <- c("who_region", keys)

  data %>%
    filter(year %in% c(2000, 2021)) %>%
    group_by(across(all_of(keys))) %>%
    group_modify(~ {
      z0 <- .x[.x$year == 2000, , drop = FALSE]
      z1 <- .x[.x$year == 2021, , drop = FALSE]
      z <- boot_weighted_CI_change(z0[[value_var]], z0$gni, z0$population_weight, z1[[value_var]], z1$gni, z1$population_weight)
      data.frame(
        weighted_CI_change_2000_2021 = unname(z["estimate"]),
        change_lower95 = unname(z["lower"]),
        change_upper95 = unname(z["upper"]),
        n_2000 = as.integer(unname(z["n_2000"])),
        n_2021 = as.integer(unname(z["n_2021"]))
      )
    }) %>%
    ungroup() %>%
    mutate(sample = sample_label, geography = if (by_region) "WHO region" else "Global")
}

mortality_weighted_CI_change_unbalanced_global <- make_weighted_CI_change(mortality_weighted_long, "mortality", FALSE, "Unbalanced")
mortality_weighted_CI_change_unbalanced_region <- make_weighted_CI_change(mortality_weighted_long, "mortality", TRUE, "Unbalanced")
incidence_weighted_CI_change_unbalanced_global <- make_weighted_CI_change(incidence_weighted_long, "incidence", FALSE, "Unbalanced")
incidence_weighted_CI_change_unbalanced_region <- make_weighted_CI_change(incidence_weighted_long, "incidence", TRUE, "Unbalanced")

mortality_weighted_CI_change_balanced_global <- make_weighted_CI_change(mortality_weighted_balanced_global, "value", FALSE, "Balanced")
mortality_weighted_CI_change_balanced_region <- make_weighted_CI_change(mortality_weighted_balanced_region, "value", TRUE, "Balanced")
incidence_weighted_CI_change_balanced_global <- make_weighted_CI_change(incidence_weighted_balanced_global, "value", FALSE, "Balanced")
incidence_weighted_CI_change_balanced_region <- make_weighted_CI_change(incidence_weighted_balanced_region, "value", TRUE, "Balanced")

run_weighted_decomposition <- function(data, outcome_var, outcome_name, age_group, year_value = 2021) {
  base_vars <- c(
    "country_code", "country_name", "year", outcome_var,
    "gni_per_capita", "mean_years_of_schooling_years", "urban_pop",
    "uhc_service_coverage_index_sdg_3_8_1", "out_of_pocket_expenditure_as_che",
    "population_using_at_least_basic_drinking_water_services_percent",
    "population", "population_5_years"
  )
  if (age_group != "under5") base_vars <- c(base_vars, "population_ages_65")

  x <- data %>%
    filter(as.integer(as.character(year)) == year_value) %>%
    select(all_of(base_vars)) %>%
    mutate(
      outcome = suppressWarnings(as.numeric(.data[[outcome_var]])),
      gni = suppressWarnings(as.numeric(gni_per_capita)),
      education = suppressWarnings(as.numeric(mean_years_of_schooling_years)),
      urban = suppressWarnings(as.numeric(urban_pop)),
      uhc = suppressWarnings(as.numeric(uhc_service_coverage_index_sdg_3_8_1)),
      oop = suppressWarnings(as.numeric(out_of_pocket_expenditure_as_che)),
      water = suppressWarnings(as.numeric(population_using_at_least_basic_drinking_water_services_percent)),
      age65 = if (age_group == "under5") NA_real_ else suppressWarnings(as.numeric(population_ages_65)),
      population_weight = if (age_group == "under5") suppressWarnings(as.numeric(population_5_years)) else suppressWarnings(as.numeric(population))
    )

  variables <- if (age_group == "under5") c("gni", "education", "urban", "uhc", "oop", "water") else c("gni", "education", "urban", "age65", "uhc", "oop", "water")
  complete_vars <- c("outcome", "gni", "population_weight", variables)
  ok <- complete.cases(x[, complete_vars, drop = FALSE])
  for (v in complete_vars) ok <- ok & is.finite(x[[v]])
  x <- x[ok & x$population_weight > 0, , drop = FALSE]
  n <- nrow(x)

  if (n < length(variables) + 3L) {
    return(list(
      decomposition = data.frame(),
      diagnostics = data.frame(Outcome = outcome_name, Age_group = age_group, Year = year_value, N = n, Status = "Not estimable"),
      HC3 = data.frame(), data = x
    ))
  }

  x$wls_weight <- x$population_weight / mean(x$population_weight)
  formula <- as.formula(paste("outcome ~", paste(variables, collapse = " + ")))
  model <- lm(formula, data = x, weights = wls_weight)

  outcome_ci <- weighted_concentration_index(x$outcome, x$gni, x$population_weight)
  outcome_mean <- weighted_mean_safe(x$outcome, x$population_weight)

  rows <- lapply(variables, function(v) {
    beta <- unname(coef(model)[v])
    mean_x <- weighted_mean_safe(x[[v]], x$population_weight)
    ci_x <- weighted_concentration_index(x[[v]], x$gni, x$population_weight)
    elasticity <- beta * mean_x / outcome_mean
    contribution <- elasticity * ci_x
    data.frame(
      Outcome = outcome_name, Age_group = age_group, Year = year_value,
      Variable = v, Beta_WLS = beta, Weighted_Mean = mean_x,
      Weighted_CI = ci_x, Elasticity = elasticity, Contribution = contribution,
      Percentage_contribution = ifelse(is.finite(outcome_ci) && outcome_ci != 0, 100 * contribution / outcome_ci, NA_real_)
    )
  }) %>% bind_rows()

  residual <- outcome_ci - sum(rows$Contribution, na.rm = TRUE)
  rows <- bind_rows(rows, data.frame(
    Outcome = outcome_name, Age_group = age_group, Year = year_value,
    Variable = "Residual", Beta_WLS = NA_real_, Weighted_Mean = NA_real_,
    Weighted_CI = NA_real_, Elasticity = NA_real_, Contribution = residual,
    Percentage_contribution = ifelse(is.finite(outcome_ci) && outcome_ci != 0, 100 * residual / outcome_ci, NA_real_)
  ))

  hc3 <- tryCatch({
    z <- lmtest::coeftest(model, vcov. = sandwich::vcovHC(model, type = "HC3"))
    data.frame(
      Outcome = outcome_name, Age_group = age_group, Year = year_value,
      Term = rownames(z), Estimate = as.numeric(z[, 1]),
      Std_Error_HC3 = as.numeric(z[, 2]), Statistic = as.numeric(z[, 3]),
      P_value = as.numeric(z[, 4]), row.names = NULL
    )
  }, error = function(e) data.frame())

  diagnostics <- data.frame(
    Outcome = outcome_name, Age_group = age_group, Year = year_value,
    N = n, Total_population_weight = sum(x$population_weight),
    Weighted_outcome_mean = outcome_mean, Weighted_concentration_index = outcome_ci,
    Decomposition_sum = sum(rows$Contribution, na.rm = TRUE),
    Decomposition_gap = sum(rows$Contribution, na.rm = TRUE) - outcome_ci,
    Status = "Completed"
  )

  list(decomposition = rows, diagnostics = diagnostics, HC3 = hc3, model = model, data = x)
}

weighted_mortality_decomposition_results <- list()
for (i in seq_len(nrow(mortality_decomposition_list))) {
  ov <- mortality_decomposition_list$outcome[i]
  ag <- mortality_decomposition_list$age_group[i]
  weighted_mortality_decomposition_results[[ov]] <- tryCatch(
    run_weighted_decomposition(dat_country, ov, mortality_decomposition_list$outcome_label[i], ag, 2021),
    error = function(e) list(decomposition = data.frame(), diagnostics = data.frame(), HC3 = data.frame())
  )
}

weighted_incidence_decomposition_results <- list()
for (i in seq_len(nrow(incidence_decomposition_list))) {
  ov <- incidence_decomposition_list$outcome[i]
  ag <- incidence_decomposition_list$age_group[i]
  weighted_incidence_decomposition_results[[ov]] <- tryCatch(
    run_weighted_decomposition(dat_country, ov, incidence_decomposition_list$outcome_label[i], ag, 2021),
    error = function(e) list(decomposition = data.frame(), diagnostics = data.frame(), HC3 = data.frame())
  )
}

combine_weighted_decomp <- function(x, element) {
  if (length(x) == 0L) return(data.frame())
  bind_rows(lapply(x, function(z) if (is.null(z[[element]])) data.frame() else z[[element]]))
}

weighted_mortality_decomposition <- combine_weighted_decomp(weighted_mortality_decomposition_results, "decomposition")
weighted_incidence_decomposition <- combine_weighted_decomp(weighted_incidence_decomposition_results, "decomposition")
weighted_mortality_decomposition_diagnostics <- combine_weighted_decomp(weighted_mortality_decomposition_results, "diagnostics")
weighted_incidence_decomposition_diagnostics <- combine_weighted_decomp(weighted_incidence_decomposition_results, "diagnostics")
weighted_mortality_decomposition_HC3 <- combine_weighted_decomp(weighted_mortality_decomposition_results, "HC3")
weighted_incidence_decomposition_HC3 <- combine_weighted_decomp(weighted_incidence_decomposition_results, "HC3")

weighted_unweighted_comparison <- bind_rows(
  mortality_weighted_CI_unbalanced_global %>%
    select(outcome, outcome_label, age_group, year, weighted_CI) %>%
    inner_join(mortality_CI %>% select(outcome, age_group, year, unweighted_CI = CI), by = c("outcome", "age_group", "year")) %>%
    mutate(measure = "Mortality"),
  incidence_weighted_CI_unbalanced_global %>%
    select(outcome, outcome_label, age_group, year, weighted_CI) %>%
    inner_join(incidence_CI %>% select(outcome, age_group, year, unweighted_CI = CI), by = c("outcome", "age_group", "year")) %>%
    mutate(measure = "Incidence")
) %>%
  mutate(
    CI_difference_weighted_minus_unweighted = weighted_CI - unweighted_CI,
    absolute_CI_difference = abs(CI_difference_weighted_minus_unweighted)
  )

weighted_rate_comparison <- bind_rows(
  mortality_weighted_rate_unbalanced_global %>%
    select(outcome, outcome_label, age_group, year, weighted_mean_rate) %>%
    inner_join(mortality_trend %>% select(outcome, age_group, year, unweighted_mean_rate = mean_mortality), by = c("outcome", "age_group", "year")) %>%
    mutate(measure = "Mortality"),
  incidence_weighted_rate_unbalanced_global %>%
    select(outcome, outcome_label, age_group, year, weighted_mean_rate) %>%
    inner_join(incidence_trend %>% select(outcome, age_group, year, unweighted_mean_rate = mean_incidence), by = c("outcome", "age_group", "year")) %>%
    mutate(measure = "Incidence")
) %>%
  mutate(rate_difference_weighted_minus_unweighted = weighted_mean_rate - unweighted_mean_rate)
boot_decomp_contributions <- function(decomp_obj, weighted = FALSE, B = 1000L, seed = 20261213L) {
  if (is.null(decomp_obj) || is.null(decomp_obj$data) ||
      is.null(decomp_obj$decomposition) || !is.data.frame(decomp_obj$decomposition) ||
      nrow(decomp_obj$decomposition) == 0L || nrow(decomp_obj$data) < 4L) {
    return(data.frame())
  }
  
  age_grp <- if (!is.null(decomp_obj$age_group) && length(decomp_obj$age_group) > 0L) {
    as.character(decomp_obj$age_group[1])
  } else if ("Age_group" %in% names(decomp_obj$decomposition) && nrow(decomp_obj$decomposition) > 0L) {
    as.character(decomp_obj$decomposition$Age_group[1])
  } else if (!is.null(decomp_obj$diagnostics) && "Age_group" %in% names(decomp_obj$diagnostics) && nrow(decomp_obj$diagnostics) > 0L) {
    as.character(decomp_obj$diagnostics$Age_group[1])
  } else {
    NA_character_
  }
  
  if (is.na(age_grp) || !nzchar(age_grp)) {
    return(data.frame())
  }
  
  outcome_label <- if (!is.null(decomp_obj$outcome_name) && length(decomp_obj$outcome_name) > 0L) {
    as.character(decomp_obj$outcome_name[1])
  } else if ("Outcome" %in% names(decomp_obj$decomposition) && nrow(decomp_obj$decomposition) > 0L) {
    as.character(decomp_obj$decomposition$Outcome[1])
  } else {
    NA_character_
  }
  
  yr <- if (!is.null(decomp_obj$year) && length(decomp_obj$year) > 0L) {
    decomp_obj$year[1]
  } else if ("Year" %in% names(decomp_obj$decomposition) && nrow(decomp_obj$decomposition) > 0L) {
    decomp_obj$decomposition$Year[1]
  } else {
    2021L
  }
  
  set.seed(seed)
  df <- decomp_obj$data
  n <- nrow(df)
  
  vars <- if (age_grp == "under5") {
    c("gni", "education", "urban", "uhc", "oop", "water")
  } else {
    c("gni", "education", "urban", "age65", "uhc", "oop", "water")
  }
  form <- as.formula(paste("outcome ~", paste(vars, collapse = " + ")))
  
  contrib_mat <- matrix(NA_real_, nrow = B, ncol = length(vars))
  pct_mat <- matrix(NA_real_, nrow = B, ncol = length(vars))
  colnames(contrib_mat) <- colnames(pct_mat) <- vars
  
  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)
    sb <- df[idx, , drop = FALSE]
    
    if (weighted) {
      if (!("population_weight" %in% names(sb))) return(data.frame())
      mean_w <- mean(sb$population_weight, na.rm = TRUE)
      if (!is.finite(mean_w) || mean_w <= 0) next
      sb$wls_weight <- sb$population_weight / mean_w
      m_b <- tryCatch(lm(form, data = sb, weights = wls_weight), error = function(e) NULL)
      if (is.null(m_b)) next
      mu_b <- weighted_mean_safe(sb$outcome, sb$population_weight)
      ci_b <- weighted_concentration_index(sb$outcome, sb$gni, sb$population_weight)
    } else {
      m_b <- tryCatch(lm(form, data = sb), error = function(e) NULL)
      if (is.null(m_b)) next
      mu_b <- mean(sb$outcome, na.rm = TRUE)
      ci_b <- concentration_index(sb$outcome, sb$gni)
    }
    
    if (!is.finite(mu_b) || mu_b == 0 || !is.finite(ci_b) || ci_b == 0) next
    
    for (v in vars) {
      if (!(v %in% names(sb)) || !(v %in% names(coef(m_b)))) next
      beta_b <- unname(coef(m_b)[v])
      if (weighted) {
        mean_x_b <- weighted_mean_safe(sb[[v]], sb$population_weight)
        ci_x_b <- weighted_concentration_index(sb[[v]], sb$gni, sb$population_weight)
      } else {
        mean_x_b <- mean(sb[[v]], na.rm = TRUE)
        ci_x_b <- concentration_index(sb[[v]], sb$gni)
      }
      el_b <- beta_b * mean_x_b / mu_b
      c_b <- el_b * ci_x_b
      contrib_mat[b, v] <- c_b
      pct_mat[b, v] <- 100 * c_b / ci_b
    }
  }
  
  base_rows <- decomp_obj$decomposition %>% filter(Variable != "Residual")
  out <- lapply(seq_len(nrow(base_rows)), function(r) {
    v <- base_rows$Variable[r]
    if (!(v %in% colnames(contrib_mat))) return(NULL)
    c_q <- quantile(contrib_mat[, v], c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    p_q <- quantile(pct_mat[, v], c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    data.frame(
      Weighting = ifelse(weighted, "Population-Weighted", "Unweighted"),
      Outcome = outcome_label,
      Age_group = age_grp,
      Year = yr,
      Variable = v,
      Contribution = base_rows$Contribution[r],
      Contrib_Lower95 = c_q[1],
      Contrib_Upper95 = c_q[2],
      Percentage_contribution = base_rows$Percentage_contribution[r],
      PctContrib_Lower95 = p_q[1],
      PctContrib_Upper95 = p_q[2],
      stringsAsFactors = FALSE
    )
  })
  bind_rows(out)
}

decomp_boot_unweighted <- bind_rows(
  bind_rows(lapply(mortality_results, boot_decomp_contributions, weighted = FALSE)),
  bind_rows(lapply(incidence_results, boot_decomp_contributions, weighted = FALSE))
)

decomp_boot_weighted <- bind_rows(
  bind_rows(lapply(weighted_mortality_decomposition_results, boot_decomp_contributions, weighted = TRUE)),
  bind_rows(lapply(weighted_incidence_decomposition_results, boot_decomp_contributions, weighted = TRUE))
)

decomp_boot_all <- bind_rows(decomp_boot_unweighted, decomp_boot_weighted)
write.csv(decomp_boot_all, "Table_Decomposition_2021_Bootstrap95CI_All.csv", row.names = FALSE)
cat("Saved decomposition bootstrap 95% CIs to Table_Decomposition_2021_Bootstrap95CI_All.csv (rows:", nrow(decomp_boot_all), ")\n")


safe_excel_weighted <- function(x) {
  if (is.null(x) || !is.data.frame(x) || nrow(x) == 0L || ncol(x) == 0L) {
    return(data.frame(Status = "No rows / not estimable"))
  }
  x
}

weighted_excel_sheets <- list(
  Weight_QC = safe_excel_weighted(weighted_data_quality),
  Decomp_Boot95CI = safe_excel_weighted(decomp_boot_weighted),
  M_Rate_U_Global = safe_excel_weighted(mortality_weighted_rate_unbalanced_global),
  M_Rate_U_WHO = safe_excel_weighted(mortality_weighted_rate_unbalanced_region),
  I_Rate_U_Global = safe_excel_weighted(incidence_weighted_rate_unbalanced_global),
  I_Rate_U_WHO = safe_excel_weighted(incidence_weighted_rate_unbalanced_region),
  M_Rate_B_Global = safe_excel_weighted(mortality_weighted_rate_balanced_global),
  M_Rate_B_WHO = safe_excel_weighted(mortality_weighted_rate_balanced_region),
  I_Rate_B_Global = safe_excel_weighted(incidence_weighted_rate_balanced_global),
  I_Rate_B_WHO = safe_excel_weighted(incidence_weighted_rate_balanced_region),
  M_CI_U_Global = safe_excel_weighted(mortality_weighted_CI_unbalanced_global),
  M_CI_U_WHO = safe_excel_weighted(mortality_weighted_CI_unbalanced_region),
  I_CI_U_Global = safe_excel_weighted(incidence_weighted_CI_unbalanced_global),
  I_CI_U_WHO = safe_excel_weighted(incidence_weighted_CI_unbalanced_region),
  M_CI_B_Global = safe_excel_weighted(mortality_weighted_CI_balanced_global),
  M_CI_B_WHO = safe_excel_weighted(mortality_weighted_CI_balanced_region),
  I_CI_B_Global = safe_excel_weighted(incidence_weighted_CI_balanced_global),
  I_CI_B_WHO = safe_excel_weighted(incidence_weighted_CI_balanced_region),
  M_CIChange_U_Global = safe_excel_weighted(mortality_weighted_CI_change_unbalanced_global),
  M_CIChange_U_WHO = safe_excel_weighted(mortality_weighted_CI_change_unbalanced_region),
  I_CIChange_U_Global = safe_excel_weighted(incidence_weighted_CI_change_unbalanced_global),
  I_CIChange_U_WHO = safe_excel_weighted(incidence_weighted_CI_change_unbalanced_region),
  M_CIChange_B_Global = safe_excel_weighted(mortality_weighted_CI_change_balanced_global),
  M_CIChange_B_WHO = safe_excel_weighted(mortality_weighted_CI_change_balanced_region),
  I_CIChange_B_Global = safe_excel_weighted(incidence_weighted_CI_change_balanced_global),
  I_CIChange_B_WHO = safe_excel_weighted(incidence_weighted_CI_change_balanced_region),
  M_Decomp_W_2021 = safe_excel_weighted(weighted_mortality_decomposition),
  I_Decomp_W_2021 = safe_excel_weighted(weighted_incidence_decomposition),
  M_Decomp_QC = safe_excel_weighted(weighted_mortality_decomposition_diagnostics),
  I_Decomp_QC = safe_excel_weighted(weighted_incidence_decomposition_diagnostics),
  M_Decomp_HC3 = safe_excel_weighted(weighted_mortality_decomposition_HC3),
  I_Decomp_HC3 = safe_excel_weighted(weighted_incidence_decomposition_HC3),
  W_vs_U_CI = safe_excel_weighted(weighted_unweighted_comparison),
  W_vs_U_Rates = safe_excel_weighted(weighted_rate_comparison)
)

weighted_workbook_path <- file.path(weighted_output_root, "WHO_Population_Weighted_Sensitivity_Results.xlsx")
writexl::write_xlsx(weighted_excel_sheets, weighted_workbook_path)

cat("\n====================================================\n")
cat("POPULATION-WEIGHTED SENSITIVITY ANALYSIS COMPLETED\n")
cat("Weighted results workbook: ", weighted_workbook_path, "\n", sep = "")
cat("====================================================\n")

#=======================================================================================
#=======================================================================================
############################################################
# SECTION 34B. UNWEIGHTED RESULTS WORKBOOK IN IDENTICAL
# STRUCTURE AS THE POPULATION-WEIGHTED WORKBOOK + RATE CHANGES
############################################################

cat("\n====================================================\n")
cat("STARTING SECTION 34B: UNWEIGHTED WORKBOOK (FIXED & WITH RATE CHANGES)\n")
cat("====================================================\n")

unweighted_matching_output_root <- "Unweighted_Matching_Sheets"
dir.create(unweighted_matching_output_root, showWarnings = FALSE, recursive = TRUE)

# 1. Unweighted QC table (analogous to Weight_QC)
unweighted_data_quality <- bind_rows(
  mortality_long %>%
    transmute(measure = "Mortality", age_group, weight_source = "Equal country weight (Unweighted)",
              gni, outcome_value = mortality),
  incidence_long %>%
    transmute(measure = "Incidence", age_group, weight_source = "Equal country weight (Unweighted)",
              gni, outcome_value = incidence)
) %>%
  group_by(measure, age_group, weight_source) %>%
  summarise(
    n_rows = n(),
    n_valid_outcome = sum(is.finite(outcome_value)),
    n_valid_gni = sum(is.finite(gni)),
    n_complete_for_unweighted_CI = sum(is.finite(outcome_value) & is.finite(gni)),
    .groups = "drop"
  )

# 2. Helpers to format Rate tables identically to weighted rate sheets
format_unweighted_rate_sheet <- function(df) {
  df %>%
    transmute(
      outcome, outcome_label, age_group, year,
      unweighted_mean_rate = mean_rate,
      unweighted_rate_lower95 = rate_lower95,
      unweighted_rate_upper95 = rate_upper95,
      n_countries = as.integer(n_countries),
      sample, geography
    )
}

format_unweighted_rate_sheet_who <- function(df) {
  df %>%
    transmute(
      who_region, outcome, outcome_label, age_group, year,
      unweighted_mean_rate = mean_rate,
      unweighted_rate_lower95 = rate_lower95,
      unweighted_rate_upper95 = rate_upper95,
      n_countries = as.integer(n_countries),
      sample, geography
    )
}

# 2B. Bootstrap 2000-2021 Rate Change (Mortality & Incidence, Unbalanced & Balanced)
boot_rate_change <- function(data, value_var, B = BOOT_REPS_UNBALANCED, conf = 0.95) {
  d2000 <- data %>% filter(as.integer(as.character(year)) == 2000L)
  d2021 <- data %>% filter(as.integer(as.character(year)) == 2021L)
  
  y0 <- suppressWarnings(as.numeric(d2000[[value_var]]))
  y1 <- suppressWarnings(as.numeric(d2021[[value_var]]))
  y0 <- y0[is.finite(y0)]
  y1 <- y1[is.finite(y1)]
  n0 <- length(y0)
  n1 <- length(y1)
  
  m0 <- if (n0 > 0L) mean(y0) else NA_real_
  m1 <- if (n1 > 0L) mean(y1) else NA_real_
  delta <- m1 - m0
  pct_change <- if (is.finite(m0) && m0 != 0) 100 * delta / abs(m0) else NA_real_
  
  if (n0 < 2L || n1 < 2L || !is.finite(delta)) {
    return(c(
      rate_2000 = m0,
      rate_2021 = m1,
      unweighted_rate_change_2000_2021 = delta,
      relative_rate_change_percent = pct_change,
      change_lower95 = NA_real_,
      change_upper95 = NA_real_,
      n_2000 = n0,
      n_2021 = n1
    ))
  }
  
  vals <- replicate(B, mean(sample(y1, n1, replace = TRUE)) - mean(sample(y0, n0, replace = TRUE)))
  alpha <- (1 - conf) / 2
  q <- quantile(vals, c(alpha, 1 - alpha), names = FALSE, na.rm = TRUE)
  
  c(
    rate_2000 = m0,
    rate_2021 = m1,
    unweighted_rate_change_2000_2021 = delta,
    relative_rate_change_percent = pct_change,
    change_lower95 = q[1],
    change_upper95 = q[2],
    n_2000 = n0,
    n_2021 = n1
  )
}

make_rate_change_uncertainty <- function(data, value_var, by_region = FALSE, sample_label = "Unbalanced") {
  if (by_region) {
    out <- data %>%
      group_by(who_region, outcome, outcome_label, age_group) %>%
      group_modify(~ {
        z <- boot_rate_change(.x, value_var)
        as.data.frame(as.list(z), check.names = FALSE)
      }) %>%
      ungroup() %>%
      mutate(
        n_2000 = as.integer(n_2000),
        n_2021 = as.integer(n_2021),
        sample = sample_label,
        geography = "WHO region"
      )
  } else {
    out <- data %>%
      group_by(outcome, outcome_label, age_group) %>%
      group_modify(~ {
        z <- boot_rate_change(.x, value_var)
        as.data.frame(as.list(z), check.names = FALSE)
      }) %>%
      ungroup() %>%
      mutate(
        n_2000 = as.integer(n_2000),
        n_2021 = as.integer(n_2021),
        sample = sample_label,
        geography = "Global"
      )
  }
  out
}

mortality_rate_change_unbalanced_global <- make_rate_change_uncertainty(mortality_long, "mortality", FALSE, "Unbalanced")
mortality_rate_change_unbalanced_region <- make_rate_change_uncertainty(mortality_long, "mortality", TRUE, "Unbalanced")
incidence_rate_change_unbalanced_global <- make_rate_change_uncertainty(incidence_long, "incidence", FALSE, "Unbalanced")
incidence_rate_change_unbalanced_region <- make_rate_change_uncertainty(incidence_long, "incidence", TRUE, "Unbalanced")

mortality_rate_change_balanced_global <- make_rate_change_uncertainty(mortality_balanced_global, "value", FALSE, "Balanced")
mortality_rate_change_balanced_region <- make_rate_change_uncertainty(mortality_balanced_region, "value", TRUE, "Balanced")
incidence_rate_change_balanced_global <- make_rate_change_uncertainty(incidence_balanced_global, "value", FALSE, "Balanced")
incidence_rate_change_balanced_region <- make_rate_change_uncertainty(incidence_balanced_region, "value", TRUE, "Balanced")

# 3. Helpers to format CI tables identically to weighted CI sheets
format_unweighted_CI_sheet <- function(df) {
  df %>%
    transmute(
      outcome, outcome_label, age_group, year,
      unweighted_CI = CI,
      unweighted_CI_lower95 = CI_lower95,
      unweighted_CI_upper95 = CI_upper95,
      n_countries = as.integer(n_countries),
      sample, geography,
      direction = case_when(
        is.na(CI) ~ NA_character_,
        CI < 0 ~ "Pro-poor",
        CI > 0 ~ "Pro-rich",
        TRUE ~ "No socioeconomic inequality"
      )
    )
}

format_unweighted_CI_sheet_who <- function(df) {
  df %>%
    transmute(
      who_region, outcome, outcome_label, age_group, year,
      unweighted_CI = CI,
      unweighted_CI_lower95 = CI_lower95,
      unweighted_CI_upper95 = CI_upper95,
      n_countries = as.integer(n_countries),
      sample, geography,
      direction = case_when(
        is.na(CI) ~ NA_character_,
        CI < 0 ~ "Pro-poor",
        CI > 0 ~ "Pro-rich",
        TRUE ~ "No socioeconomic inequality"
      )
    )
}

# 4. Helpers to format CI Change tables identically to weighted CI change sheets
format_unweighted_CI_change_sheet <- function(df) {
  df %>%
    transmute(
      outcome, outcome_label, age_group,
      unweighted_CI_change_2000_2021 = absolute_CI_change,
      change_lower95,
      change_upper95,
      n_2000 = as.integer(n_2000),
      n_2021 = as.integer(n_2021),
      sample, geography
    )
}

format_unweighted_CI_change_sheet_who <- function(df) {
  df %>%
    transmute(
      who_region, outcome, outcome_label, age_group,
      unweighted_CI_change_2000_2021 = absolute_CI_change,
      change_lower95,
      change_upper95,
      n_2000 = as.integer(n_2000),
      n_2021 = as.integer(n_2021),
      sample, geography
    )
}

# 5. Format Unweighted 2021 Decomposition, QC, and HC3 tables identically
format_unweighted_decomp_sheet <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(data.frame())
  df %>%
    transmute(
      Outcome, Age_group, Year, Variable,
      Beta_OLS = Beta,
      Unweighted_Mean = Mean,
      Unweighted_CI = CI,
      Elasticity,
      Contribution,
      Percentage_contribution
    )
}

format_unweighted_decomp_qc <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(data.frame())
  df %>%
    transmute(
      Outcome, Age_group, Year, N,
      Unweighted_outcome_mean = Outcome_Mean,
      Unweighted_concentration_index = Concentration_Index,
      Decomposition_sum = Decomposition_Sum,
      Decomposition_gap = Decomposition_Gap,
      Status = Analysis_status
    )
}

format_unweighted_decomp_hc3 <- function(res_list) {
  if (length(res_list) == 0L) return(data.frame())
  bind_rows(lapply(res_list, function(obj) {
    if (is.null(obj) || is.null(obj$HC3) || nrow(obj$HC3) == 0L) return(data.frame())
    obj$HC3 %>%
      mutate(Outcome = obj$outcome_name, Age_group = obj$age_group, Year = obj$year) %>%
      select(Outcome, Age_group, Year, Term, Estimate, Std_Error_HC3, Statistic, P_value)
  }))
}

unweighted_u_vs_w_ci <- weighted_unweighted_comparison %>%
  mutate(
    CI_difference_unweighted_minus_weighted = unweighted_CI - weighted_CI
  ) %>%
  select(
    outcome, outcome_label, age_group, year,
    unweighted_CI, weighted_CI, measure,
    CI_difference_unweighted_minus_weighted, absolute_CI_difference
  )

unweighted_u_vs_w_rates <- weighted_rate_comparison %>%
  mutate(
    rate_difference_unweighted_minus_weighted = unweighted_mean_rate - weighted_mean_rate
  ) %>%
  select(
    outcome, outcome_label, age_group, year,
    unweighted_mean_rate, weighted_mean_rate, measure,
    rate_difference_unweighted_minus_weighted
  )

unweighted_matching_excel_sheets <- list(
  Unweighted_QC          = safe_excel_weighted(unweighted_data_quality),
  Decomp_Boot95CI = safe_excel_weighted(decomp_boot_unweighted),
  M_Rate_U_Global        = safe_excel_weighted(format_unweighted_rate_sheet(mortality_rate_uncertainty_unbalanced_global)),
  M_Rate_U_WHO           = safe_excel_weighted(format_unweighted_rate_sheet_who(mortality_rate_uncertainty_unbalanced_region)),
  I_Rate_U_Global        = safe_excel_weighted(format_unweighted_rate_sheet(incidence_rate_uncertainty_unbalanced_global)),
  I_Rate_U_WHO           = safe_excel_weighted(format_unweighted_rate_sheet_who(incidence_rate_uncertainty_unbalanced_region)),
  M_Rate_B_Global        = safe_excel_weighted(format_unweighted_rate_sheet(mortality_rate_uncertainty_balanced_global)),
  M_Rate_B_WHO           = safe_excel_weighted(format_unweighted_rate_sheet_who(mortality_rate_uncertainty_balanced_region)),
  I_Rate_B_Global        = safe_excel_weighted(format_unweighted_rate_sheet(incidence_rate_uncertainty_balanced_global)),
  I_Rate_B_WHO           = safe_excel_weighted(format_unweighted_rate_sheet_who(incidence_rate_uncertainty_balanced_region)),
  M_RateChange_U_Global  = safe_excel_weighted(mortality_rate_change_unbalanced_global),
  M_RateChange_U_WHO     = safe_excel_weighted(mortality_rate_change_unbalanced_region),
  I_RateChange_U_Global  = safe_excel_weighted(incidence_rate_change_unbalanced_global),
  I_RateChange_U_WHO     = safe_excel_weighted(incidence_rate_change_unbalanced_region),
  M_RateChange_B_Global  = safe_excel_weighted(mortality_rate_change_balanced_global),
  M_RateChange_B_WHO     = safe_excel_weighted(mortality_rate_change_balanced_region),
  I_RateChange_B_Global  = safe_excel_weighted(incidence_rate_change_balanced_global),
  I_RateChange_B_WHO     = safe_excel_weighted(incidence_rate_change_balanced_region),
  M_CI_U_Global          = safe_excel_weighted(format_unweighted_CI_sheet(mortality_CI_uncertainty_unbalanced_global)),
  M_CI_U_WHO             = safe_excel_weighted(format_unweighted_CI_sheet_who(mortality_CI_uncertainty_unbalanced_region)),
  I_CI_U_Global          = safe_excel_weighted(format_unweighted_CI_sheet(incidence_CI_uncertainty_unbalanced_global)),
  I_CI_U_WHO             = safe_excel_weighted(format_unweighted_CI_sheet_who(incidence_CI_uncertainty_unbalanced_region)),
  M_CI_B_Global          = safe_excel_weighted(format_unweighted_CI_sheet(mortality_CI_uncertainty_balanced_global)),
  M_CI_B_WHO             = safe_excel_weighted(format_unweighted_CI_sheet_who(mortality_CI_uncertainty_balanced_region)),
  I_CI_B_Global          = safe_excel_weighted(format_unweighted_CI_sheet(incidence_CI_uncertainty_balanced_global)),
  I_CI_B_WHO             = safe_excel_weighted(format_unweighted_CI_sheet_who(incidence_CI_uncertainty_balanced_region)),
  M_CIChange_U_Global    = safe_excel_weighted(format_unweighted_CI_change_sheet(mortality_CI_change_uncertainty_global)),
  M_CIChange_U_WHO       = safe_excel_weighted(format_unweighted_CI_change_sheet_who(mortality_CI_change_uncertainty_region)),
  I_CIChange_U_Global    = safe_excel_weighted(format_unweighted_CI_change_sheet(incidence_CI_change_uncertainty_global)),
  I_CIChange_U_WHO       = safe_excel_weighted(format_unweighted_CI_change_sheet_who(incidence_CI_change_uncertainty_region)),
  M_CIChange_B_Global    = safe_excel_weighted(format_unweighted_CI_change_sheet(mortality_CI_change_uncertainty_balanced_global)),
  M_CIChange_B_WHO       = safe_excel_weighted(format_unweighted_CI_change_sheet_who(mortality_CI_change_uncertainty_balanced_region)),
  I_CIChange_B_Global    = safe_excel_weighted(format_unweighted_CI_change_sheet(incidence_CI_change_uncertainty_balanced_global)),
  I_CIChange_B_WHO       = safe_excel_weighted(format_unweighted_CI_change_sheet_who(incidence_CI_change_uncertainty_balanced_region)),
  M_Decomp_U_2021        = safe_excel_weighted(format_unweighted_decomp_sheet(mortality_decomposition)),
  I_Decomp_U_2021        = safe_excel_weighted(format_unweighted_decomp_sheet(incidence_decomposition)),
  M_Decomp_QC            = safe_excel_weighted(format_unweighted_decomp_qc(mortality_diagnostics)),
  I_Decomp_QC            = safe_excel_weighted(format_unweighted_decomp_qc(incidence_diagnostics)),
  M_Decomp_HC3           = safe_excel_weighted(format_unweighted_decomp_hc3(mortality_results)),
  I_Decomp_HC3           = safe_excel_weighted(format_unweighted_decomp_hc3(incidence_results)),
  U_vs_W_CI              = safe_excel_weighted(unweighted_u_vs_w_ci),
  U_vs_W_Rates           = safe_excel_weighted(unweighted_u_vs_w_rates)
)

unweighted_matching_workbook_path <- file.path(
  unweighted_matching_output_root,
  "WHO_Unweighted_Analysis_Matching_Sheets_Results.xlsx"
)
writexl::write_xlsx(unweighted_matching_excel_sheets, unweighted_matching_workbook_path)

cat("\n====================================================\n")
cat("SECTION 34B COMPLETED: UNWEIGHTED MATCHING WORKBOOK\n")
cat("Unweighted results workbook: ", unweighted_matching_workbook_path, "\n", sep = "")
cat("====================================================\n")
#=======================================================================================
############################################################
# SECTION 35. DECOMPOSITION SENSITIVITY ANALYSIS (2021)
# Log-GNI, Log-Outcome, and GLM Specifications
############################################################

cat("\n====================================================\n")
cat("STARTING SECTION 35: LOG-GNI, LOG-OUTCOME & GLM SENSITIVITY\n")
cat("====================================================\n")

sens_decomp_output_root <- "Decomposition_Sensitivity_LogGNI_GLM"
dir.create(sens_decomp_output_root, showWarnings = FALSE, recursive = TRUE)

prepare_sens_decomp_data <- function(data, outcome_var, age_group, year_value = 2021) {
  base_vars <- c(
    "country_code", "country_name", "who_region", "year", outcome_var,
    "gni_per_capita", "mean_years_of_schooling_years", "urban_pop",
    "uhc_service_coverage_index_sdg_3_8_1", "out_of_pocket_expenditure_as_che",
    "population_using_at_least_basic_drinking_water_services_percent",
    "population", "population_5_years"
  )
  if (age_group != "under5") {
    base_vars <- c(base_vars, "population_ages_65")
  }

  df <- data %>%
    filter(as.integer(as.character(year)) == year_value) %>%
    select(all_of(base_vars)) %>%
    mutate(
      outcome = suppressWarnings(as.numeric(.data[[outcome_var]])),
      gni_raw = suppressWarnings(as.numeric(gni_per_capita)),
      education = suppressWarnings(as.numeric(mean_years_of_schooling_years)),
      urban = suppressWarnings(as.numeric(urban_pop)),
      uhc = suppressWarnings(as.numeric(uhc_service_coverage_index_sdg_3_8_1)),
      oop = suppressWarnings(as.numeric(out_of_pocket_expenditure_as_che)),
      water = suppressWarnings(as.numeric(population_using_at_least_basic_drinking_water_services_percent)),
      age65 = if (age_group == "under5") NA_real_ else suppressWarnings(as.numeric(population_ages_65)),
      population_weight = if (age_group == "under5") {
        suppressWarnings(as.numeric(population_5_years))
      } else {
        suppressWarnings(as.numeric(population))
      }
    )

  df$log_gni <- ifelse(is.finite(df$gni_raw) & df$gni_raw > 0, log(df$gni_raw), NA_real_)

  covs_to_check <- if (age_group == "under5") {
    c("outcome", "gni_raw", "log_gni", "education", "urban", "uhc", "oop", "water", "population_weight")
  } else {
    c("outcome", "gni_raw", "log_gni", "education", "urban", "age65", "uhc", "oop", "water", "population_weight")
  }

  ok <- complete.cases(df[, covs_to_check, drop = FALSE])
  for (v in covs_to_check) ok <- ok & is.finite(df[[v]])
  df <- df[ok & df$population_weight > 0, , drop = FALSE]
  df
}

run_single_sens_decomp <- function(
    df,
    outcome_name,
    measure_name,
    age_group,
    weighted = FALSE,
    spec_type = c("Log_GNI_Linear", "Log_Log_Linear", "GLM_Gamma_RawGNI", "GLM_Gamma_LogGNI"),
    year_value = 2021
) {
  spec_type <- match.arg(spec_type)
  weight_label <- if (weighted) "Population-Weighted" else "Unweighted"
  gni_var_used <- if (spec_type %in% c("Log_GNI_Linear", "Log_Log_Linear", "GLM_Gamma_LogGNI")) "log_gni" else "gni_raw"

  variables <- if (age_group == "under5") {
    c(gni_var_used, "education", "urban", "uhc", "oop", "water")
  } else {
    c(gni_var_used, "education", "urban", "age65", "uhc", "oop", "water")
  }

  n_obs <- nrow(df)
  if (n_obs < length(variables) + 3L) {
    return(list(decomposition = data.frame(), HC3 = data.frame(), diagnostics = data.frame()))
  }

  df_mod <- df
  if (any(df_mod$outcome <= 0)) {
    min_pos <- min(df_mod$outcome[df_mod$outcome > 0], na.rm = TRUE)
    eps <- if (is.finite(min_pos)) min_pos * 1e-4 else 1e-6
    df_mod$outcome_pos <- df_mod$outcome + eps
  } else {
    df_mod$outcome_pos <- df_mod$outcome
  }
  df_mod$log_outcome <- log(df_mod$outcome_pos)

  if (weighted) {
    outcome_CI <- weighted_concentration_index(df_mod$outcome, df_mod$gni_raw, df_mod$population_weight)
    outcome_mean <- weighted_mean_safe(df_mod$outcome, df_mod$population_weight)
    df_mod$model_weight <- df_mod$population_weight / mean(df_mod$population_weight)
  } else {
    outcome_CI <- concentration_index(df_mod$outcome, df_mod$gni_raw)
    outcome_mean <- mean(df_mod$outcome, na.rm = TRUE)
    df_mod$model_weight <- 1
  }

  lhs_var <- if (spec_type == "Log_Log_Linear") "log_outcome" else "outcome_pos"
  formula_obj <- as.formula(paste(lhs_var, "~", paste(variables, collapse = " + ")))

  model <- NULL
  model_family_desc <- ""

  if (spec_type %in% c("Log_GNI_Linear", "Log_Log_Linear")) {
    model <- tryCatch(lm(formula_obj, data = df_mod, weights = model_weight), error = function(e) NULL)
    model_family_desc <- if (spec_type == "Log_Log_Linear") {
      ifelse(weighted, "WLS (ln-Outcome, ln-GNI)", "OLS (ln-Outcome, ln-GNI)")
    } else {
      ifelse(weighted, "WLS (Raw Outcome, ln-GNI)", "OLS (Raw Outcome, ln-GNI)")
    }
  } else {
    model <- tryCatch(
      glm(formula_obj, data = df_mod, family = Gamma(link = "log"), weights = model_weight),
      error = function(e) NULL
    )
    if (!is.null(model) && isTRUE(model$converged)) {
      model_family_desc <- "GLM Gamma (log link)"
    } else {
      model <- tryCatch(
        glm(formula_obj, data = df_mod, family = quasipoisson(link = "log"), weights = model_weight),
        error = function(e) NULL
      )
      model_family_desc <- "GLM Quasi-Poisson (log link)"
    }
  }

  if (is.null(model) || !is.finite(outcome_CI) || !is.finite(outcome_mean) || outcome_mean == 0) {
    return(list(decomposition = data.frame(), HC3 = data.frame(), diagnostics = data.frame()))
  }

  if (spec_type == "Log_Log_Linear") {
    resid_log <- residuals(model)
    smear_factor <- if (weighted) {
      weighted_mean_safe(exp(resid_log), df_mod$population_weight)
    } else {
      mean(exp(resid_log), na.rm = TRUE)
    }
    mu_hat <- as.numeric(exp(predict(model)) * smear_factor)
  } else if (spec_type != "Log_GNI_Linear") {
    mu_hat <- as.numeric(predict(model, type = "response"))
  }

  hc3_df <- tryCatch({
    z <- lmtest::coeftest(model, vcov. = sandwich::vcovHC(model, type = "HC3"))
    data.frame(
      Measure = measure_name, Outcome = outcome_name, Age_group = age_group,
      Weighting = weight_label, Specification = spec_type, Year = year_value,
      Term = rownames(z), Estimate = as.numeric(z[, 1]),
      Std_Error_HC3 = as.numeric(z[, 2]), Statistic = as.numeric(z[, 3]),
      P_value = as.numeric(z[, 4]), row.names = NULL, stringsAsFactors = FALSE
    )
  }, error = function(e) data.frame())

  decomp_rows <- lapply(variables, function(v) {
    beta <- unname(coef(model)[v])
    p_val_hc3 <- if (nrow(hc3_df) > 0 && v %in% hc3_df$Term) hc3_df$P_value[hc3_df$Term == v][1] else NA_real_

    if (weighted) {
      mean_x <- weighted_mean_safe(df_mod[[v]], df_mod$population_weight)
      ci_x <- weighted_concentration_index(df_mod[[v]], df_mod$gni_raw, df_mod$population_weight)
    } else {
      mean_x <- mean(df_mod[[v]], na.rm = TRUE)
      ci_x <- concentration_index(df_mod[[v]], df_mod$gni_raw)
    }

    if (spec_type == "Log_GNI_Linear") {
      marginal_effect <- beta
    } else {
      if (weighted) {
        marginal_effect <- weighted_mean_safe(beta * mu_hat, df_mod$population_weight)
      } else {
        marginal_effect <- mean(beta * mu_hat, na.rm = TRUE)
      }
    }

    elasticity <- marginal_effect * mean_x / outcome_mean
    contribution <- elasticity * ci_x
    pct_contrib <- if (outcome_CI != 0) 100 * contribution / outcome_CI else NA_real_

    data.frame(
      Measure = measure_name,
      Outcome = outcome_name,
      Age_group = age_group,
      Weighting = weight_label,
      Specification = spec_type,
      Model_Type = model_family_desc,
      Year = year_value,
      Variable = v,
      Coef_Beta = beta,
      P_value_HC3 = p_val_hc3,
      Avg_Marginal_Effect = marginal_effect,
      Mean_X = mean_x,
      CI_X = ci_x,
      Elasticity = elasticity,
      Contribution = contribution,
      Percentage_contribution = pct_contrib,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()

  residual_contrib <- outcome_CI - sum(decomp_rows$Contribution, na.rm = TRUE)
  residual_pct <- if (outcome_CI != 0) 100 * residual_contrib / outcome_CI else NA_real_

  decomp_rows <- bind_rows(
    decomp_rows,
    data.frame(
      Measure = measure_name, Outcome = outcome_name, Age_group = age_group,
      Weighting = weight_label, Specification = spec_type, Model_Type = model_family_desc,
      Year = year_value, Variable = "Residual", Coef_Beta = NA_real_, P_value_HC3 = NA_real_,
      Avg_Marginal_Effect = NA_real_, Mean_X = NA_real_, CI_X = NA_real_,
      Elasticity = NA_real_, Contribution = residual_contrib,
      Percentage_contribution = residual_pct, stringsAsFactors = FALSE
    )
  )

  vif_vals <- tryCatch(car::vif(model), error = function(e) NULL)
  gni_vif <- if (!is.null(vif_vals) && gni_var_used %in% names(vif_vals)) unname(vif_vals[gni_var_used]) else NA_real_
  max_vif <- if (!is.null(vif_vals)) max(as.numeric(vif_vals), na.rm = TRUE) else NA_real_

  cooks_d <- tryCatch(cooks.distance(model), error = function(e) rep(NA_real_, n_obs))
  max_cook <- if (any(is.finite(cooks_d))) max(cooks_d, na.rm = TRUE) else NA_real_
  max_cook_country <- if (any(is.finite(cooks_d))) df_mod$country_name[which.max(cooks_d)] else NA_character_

  aic_val <- tryCatch(AIC(model), error = function(e) NA_real_)
  r2_or_dev <- if (spec_type %in% c("Log_GNI_Linear", "Log_Log_Linear")) {
    summary(model)$r.squared
  } else {
    1 - (model$deviance / model$null.deviance)
  }

  diag_df <- data.frame(
    Measure = measure_name, Outcome = outcome_name, Age_group = age_group,
    Weighting = weight_label, Specification = spec_type, Model_Type = model_family_desc,
    Year = year_value, N = n_obs, Outcome_CI = outcome_CI,
    Explained_CI_Sum = sum(decomp_rows$Contribution[decomp_rows$Variable != "Residual"], na.rm = TRUE),
    Residual_CI = residual_contrib, Residual_Pct = residual_pct,
    GNI_VIF = gni_vif, Max_VIF = max_vif,
    Max_Cooks_D = max_cook, Top_Influential_Country = max_cook_country,
    R2_or_PseudoR2 = r2_or_dev, AIC = aic_val,
    Status = "Completed", stringsAsFactors = FALSE
  )

  list(decomposition = decomp_rows, HC3 = hc3_df, diagnostics = diag_df)
}

specs_to_run <- c("Log_GNI_Linear", "Log_Log_Linear", "GLM_Gamma_RawGNI", "GLM_Gamma_LogGNI")
all_sens_decomp_list <- list()
all_sens_hc3_list <- list()
all_sens_diag_list <- list()
idx <- 1L

outcome_tasks <- bind_rows(
  mortality_decomposition_list %>% mutate(measure = "Mortality"),
  incidence_decomposition_list %>% mutate(measure = "Incidence")
)

for (i in seq_len(nrow(outcome_tasks))) {
  ov <- outcome_tasks$outcome[i]
  ol <- outcome_tasks$outcome_label[i]
  ag <- outcome_tasks$age_group[i]
  ms <- outcome_tasks$measure[i]

  df_2021 <- prepare_sens_decomp_data(dat_country, ov, ag, year_value = 2021)

  for (w_flag in c(FALSE, TRUE)) {
    for (sp in specs_to_run) {
      res <- run_single_sens_decomp(df_2021, ol, ms, ag, w_flag, sp, 2021)
      if (nrow(res$decomposition) > 0) all_sens_decomp_list[[idx]] <- res$decomposition
      if (nrow(res$HC3) > 0) all_sens_hc3_list[[idx]] <- res$HC3
      if (nrow(res$diagnostics) > 0) all_sens_diag_list[[idx]] <- res$diagnostics
      idx <- idx + 1L
    }
  }
}

sens_decomp_all <- bind_rows(all_sens_decomp_list)
sens_hc3_all <- bind_rows(all_sens_hc3_list)
sens_diag_all <- bind_rows(all_sens_diag_list)

baseline_unweighted_clean <- bind_rows(
  mortality_decomposition %>% mutate(Measure = "Mortality"),
  incidence_decomposition %>% mutate(Measure = "Incidence")
) %>%
  transmute(
    Measure, Outcome, Age_group, Weighting = "Unweighted",
    Specification = "1_Baseline_Linear_RawGNI",
    Variable = ifelse(Variable == "gni", "GNI_term", Variable),
    Percentage_contribution
  )

baseline_weighted_clean <- bind_rows(
  weighted_mortality_decomposition %>% mutate(Measure = "Mortality"),
  weighted_incidence_decomposition %>% mutate(Measure = "Incidence")
) %>%
  transmute(
    Measure, Outcome, Age_group, Weighting = "Population-Weighted",
    Specification = "1_Baseline_Linear_RawGNI",
    Variable = ifelse(Variable == "gni", "GNI_term", Variable),
    Percentage_contribution
  )

spec_name_map <- c(
  "Log_GNI_Linear"   = "2_LogGNI_Linear",
  "Log_Log_Linear"   = "3_LogOutcome_LogGNI",
  "GLM_Gamma_RawGNI" = "4_GLM_Gamma_RawGNI",
  "GLM_Gamma_LogGNI" = "5_GLM_Gamma_LogGNI"
)

sens_clean_for_compare <- sens_decomp_all %>%
  transmute(
    Measure, Outcome, Age_group, Weighting,
    Specification = recode(Specification, !!!spec_name_map),
    Variable = ifelse(Variable %in% c("gni_raw", "log_gni"), "GNI_term", Variable),
    Percentage_contribution
  )

decomp_specification_comparison <- bind_rows(
  baseline_unweighted_clean,
  baseline_weighted_clean,
  sens_clean_for_compare
) %>%
  pivot_wider(names_from = Specification, values_from = Percentage_contribution) %>%
  arrange(Weighting, Measure, Age_group, Outcome)

gni_sign_check_table <- sens_decomp_all %>%
  filter(Variable %in% c("gni_raw", "log_gni")) %>%
  left_join(
    sens_diag_all %>% select(Measure, Outcome, Age_group, Weighting, Specification, GNI_VIF, Max_Cooks_D, Top_Influential_Country),
    by = c("Measure", "Outcome", "Age_group", "Weighting", "Specification")
  ) %>%
  mutate(
    Coef_Sign = ifelse(Coef_Beta > 0, "Positive (+)", "Negative (-)"),
    Contribution_Sign = ifelse(Contribution > 0, "Same direction as CI", "Offsetting CI (-%)")
  ) %>%
  select(
    Weighting, Measure, Age_group, Outcome, Specification, Variable,
    Coef_Beta, P_value_HC3, Coef_Sign, Elasticity, Contribution,
    Percentage_contribution, Contribution_Sign, GNI_VIF, Max_Cooks_D, Top_Influential_Country
  ) %>%
  arrange(Weighting, Measure, Age_group, Specification)

write.csv(decomp_specification_comparison, file.path(sens_decomp_output_root, "Table_1_PctContribution_All_Models.csv"), row.names = FALSE)
write.csv(gni_sign_check_table, file.path(sens_decomp_output_root, "Table_2_GNI_Sign_VIF_Outlier_Check.csv"), row.names = FALSE)

sens_excel_sheets <- list(
  Pct_Contribution_Compare = decomp_specification_comparison,
  GNI_Sign_and_VIF_Check   = gni_sign_check_table,
  Unweighted_Decomp        = sens_decomp_all %>% filter(Weighting == "Unweighted"),
  Unweighted_HC3           = sens_hc3_all %>% filter(Weighting == "Unweighted"),
  Unweighted_Diagnostics   = sens_diag_all %>% filter(Weighting == "Unweighted"),
  Weighted_Decomp          = sens_decomp_all %>% filter(Weighting == "Population-Weighted"),
  Weighted_HC3             = sens_hc3_all %>% filter(Weighting == "Population-Weighted"),
  Weighted_Diagnostics     = sens_diag_all %>% filter(Weighting == "Population-Weighted")
)

sens_workbook_path <- file.path(sens_decomp_output_root, "Decomposition_Sensitivity_LogGNI_and_GLM_2021.xlsx")
writexl::write_xlsx(sens_excel_sheets, path = sens_workbook_path)

cat("\n====================================================\n")
cat("SECTION 35 COMPLETED SUCCESSFULLY\n")
cat("Excel workbook: ", sens_workbook_path, "\n", sep = "")
cat("====================================================\n")


# ==============================================================================
# SECTION 36. SANITATION COLLINEARITY DIAGNOSTICS (VIF & CORRELATIONS)
# AND SENSITIVITY DECOMPOSITION INCLUDING BASIC SANITATION (2021)
# ==============================================================================

san_candidates <- grep("sanit", names(dat_country), ignore.case = TRUE, value = TRUE)
print(san_candidates)
san_var <- san_candidates[1] 

run_sanitation_sensitivity <- function(outcome_var, outcome_label, age_group) {
  base_vars <- c(
    "country_code", "country_name", "year", outcome_var,
    "gni_per_capita", "mean_years_of_schooling_years", "urban_pop",
    "uhc_service_coverage_index_sdg_3_8_1", "out_of_pocket_expenditure_as_che",
    "population_using_at_least_basic_drinking_water_services_percent",
    san_var
  )
  if (age_group != "under5") base_vars <- c(base_vars, "population_ages_65")
  
  df <- dat_country %>%
    filter(as.integer(as.character(year)) == 2021) %>%
    select(all_of(base_vars)) %>%
    mutate(
      outcome    = as.numeric(.data[[outcome_var]]),
      gni        = as.numeric(gni_per_capita),
      education  = as.numeric(mean_years_of_schooling_years),
      urban      = as.numeric(urban_pop),
      uhc        = as.numeric(uhc_service_coverage_index_sdg_3_8_1),
      oop        = as.numeric(out_of_pocket_expenditure_as_che),
      water      = as.numeric(population_using_at_least_basic_drinking_water_services_percent),
      sanitation = as.numeric(.data[[san_var]]),
      age65      = if (age_group == "under5") NA_real_ else as.numeric(population_ages_65)
    )
  
  vars <- if (age_group == "under5") {
    c("gni", "education", "urban", "uhc", "oop", "water", "sanitation")
  } else {
    c("gni", "education", "urban", "age65", "uhc", "oop", "water", "sanitation")
  }
  
  df <- df[complete.cases(df[, c("outcome", vars)]), ]
  form <- as.formula(paste("outcome ~", paste(vars, collapse = " + ")))
  mod <- lm(form, data = df)
  
  # 1. VIF values (with sanitation included)
  vif_df <- data.frame(
    Outcome = outcome_label, Age_group = age_group, N = nrow(df),
    Variable = names(car::vif(mod)),
    VIF_with_Sanitation = as.numeric(car::vif(mod))
  )
  
  # 2. Pairwise correlations
  cor_mat <- round(cor(df[, vars], use = "complete.obs"), 3)
  cor_df <- as.data.frame(cor_mat) %>% tibble::rownames_to_column("Variable")
  
  # 3. Decomposition with sanitation included
  ci_y <- concentration_index(df$outcome, df$gni)
  mu_y <- mean(df$outcome)
  hc3 <- lmtest::coeftest(mod, vcov. = sandwich::vcovHC(mod, type = "HC3"))
  
  decomp_df <- lapply(vars, function(v) {
    b <- unname(coef(mod)[v])
    mx <- mean(df[[v]])
    cix <- concentration_index(df[[v]], df$gni)
    el <- b * mx / mu_y
    cont <- el * cix
    data.frame(
      Outcome = outcome_label, Age_group = age_group, N = nrow(df),
      Variable = v, Beta = b, HC3_SE = hc3[v, 2], P_value = hc3[v, 4],
      CI_X = cix, Elasticity = el, Contribution = cont,
      Pct_Contribution = 100 * cont / ci_y
    )
  }) %>% bind_rows()
  
  list(vif = vif_df, cor = cor_df, decomp = decomp_df)
}

tasks_2021 <- bind_rows(
  mortality_decomposition_list %>% mutate(lbl = paste0("Mortality_", age_group)),
  incidence_decomposition_list %>% mutate(lbl = paste0("Incidence_", age_group))
)

san_res <- lapply(seq_len(nrow(tasks_2021)), function(i) {
  run_sanitation_sensitivity(tasks_2021$outcome[i], tasks_2021$outcome_label[i], tasks_2021$age_group[i])
})

writexl::write_xlsx(
  list(
    VIF_With_Sanitation    = bind_rows(lapply(san_res, `[[`, "vif")),
    Correlations_AllAge    = san_res[[2]]$cor,
    Correlations_Under5    = san_res[[1]]$cor,
    Decomp_With_Sanitation = bind_rows(lapply(san_res, `[[`, "decomp"))
  ),
  "Sanitation_Collinearity_Sensitivity_2021.xlsx"
)

# ==============================================================================
# SECTION 37. SENSITIVITY ANALYSIS: REPLACING DRINKING WATER WITH SANITATION
# ON IDENTICAL COMPLETE SAMPLE (2021)
# ==============================================================================

san_candidates <- grep("sanit", names(dat_country), ignore.case = TRUE, value = TRUE)
print(san_candidates)
san_var <- san_candidates[1] # 
run_replace_water_with_sanitation <- function(outcome_var, outcome_label, age_group) {
  base_cols <- c(
    "country_code", "country_name", "year", outcome_var,
    "gni_per_capita", "mean_years_of_schooling_years", "urban_pop",
    "uhc_service_coverage_index_sdg_3_8_1", "out_of_pocket_expenditure_as_che",
    "population_using_at_least_basic_drinking_water_services_percent",
    san_var
  )
  if (age_group != "under5") base_cols <- c(base_cols, "population_ages_65")
  
  df <- dat_country %>%
    filter(as.integer(as.character(year)) == 2021) %>%
    select(all_of(base_cols)) %>%
    mutate(
      outcome    = as.numeric(.data[[outcome_var]]),
      gni        = as.numeric(gni_per_capita),
      education  = as.numeric(mean_years_of_schooling_years),
      urban      = as.numeric(urban_pop),
      uhc        = as.numeric(uhc_service_coverage_index_sdg_3_8_1),
      oop        = as.numeric(out_of_pocket_expenditure_as_che),
      water      = as.numeric(population_using_at_least_basic_drinking_water_services_percent),
      sanitation = as.numeric(.data[[san_var]]),
      age65      = if (age_group == "under5") NA_real_ else as.numeric(population_ages_65)
    )
  
  common_covs <- if (age_group == "under5") {
    c("gni", "education", "urban", "uhc", "oop")
  } else {
    c("gni", "education", "urban", "age65", "uhc", "oop")
  }
  
  #  sanitation و water
  df_sub <- df[complete.cases(df[, c("outcome", common_covs, "water", "sanitation")]), ]
  ci_y <- concentration_index(df_sub$outcome, df_sub$gni)
  mu_y <- mean(df_sub$outcome)
  
  fit_spec <- function(wash_col, spec_name) {
    vars_use <- c(common_covs, wash_col)
    mod <- lm(as.formula(paste("outcome ~", paste(vars_use, collapse = " + "))), data = df_sub)
    hc3 <- lmtest::coeftest(mod, vcov. = sandwich::vcovHC(mod, type = "HC3"))
    vif_vals <- car::vif(mod)
    
    lapply(vars_use, function(v) {
      b <- unname(coef(mod)[v])
      mx <- mean(df_sub[[v]])
      cix <- concentration_index(df_sub[[v]], df_sub$gni)
      el <- b * mx / mu_y
      cont <- el * cix
      data.frame(
        Specification = spec_name,
        Outcome = outcome_label,
        Age_group = age_group,
        N = nrow(df_sub),
        Overall_CI = ci_y,
        Variable = v,
        Beta = b,
        HC3_SE = hc3[v, 2],
        P_value = hc3[v, 4],
        VIF = unname(vif_vals[v]),
        CI_X = cix,
        Elasticity = el,
        Contribution = cont,
        Pct_Contribution = 100 * cont / ci_y
      )
    }) %>% bind_rows()
  }
  
  bind_rows(
    fit_spec("water",      "Primary_WASH_Water"),
    fit_spec("sanitation", "Sensitivity_Replace_With_Sanitation")
  )
}

tasks_2021 <- bind_rows(
  mortality_decomposition_list,
  incidence_decomposition_list
)

replace_res <- lapply(seq_len(nrow(tasks_2021)), function(i) {
  run_replace_water_with_sanitation(
    tasks_2021$outcome[i],
    tasks_2021$outcome_label[i],
    tasks_2021$age_group[i]
  )
}) %>% bind_rows()

writexl::write_xlsx(
  list(Replace_Water_With_Sanitation = replace_res),
  "Sensitivity_Replace_Water_With_Sanitation_2021.xlsx"
)
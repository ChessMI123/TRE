
cases <- FAS[, .(LopNr, Sex, baseline,
                 B_Year = as.integer(substr(FODDAT, 1, 4)))]

cases[, Year_MACE := year(baseline)]
cases[, Age_MACE := Year_MACE - B_Year]

cases <- cases[complete.cases(Sex, Age_MACE, Year_MACE)]

cases[, set := .I]











###############################################################################
# CASES
###############################################################################

cases <- copy(FAS)

# Calculate age and calendar year at MACE
cases[, Year_MACE := year(baseline)]
cases[, Age_MACE := Year_MACE - year(FODDAT)]

# Remove missing matching variables
cases <- cases[complete.cases(Sex, Age_MACE, Year_MACE)]

# Create matched set identifier
cases[, set := .I]













# Exclude emigration before MACE
mig <- as.data.table(read_parquet(file.path(der, "emigrations.parquet")))

TPR <- TPR[!mig, on = .(LopNr, INDATUM_MACE > migdate)]

# Exclude CVD before MACE
CVD <- as.data.table(read_parquet(file.path(der, "FirstTimeOutcome_CVD.parquet")))

TPR <- TPR[!CVD, on = .(LopNr, INDATUM_MACE > INDATUM_CVD)]



# Exclude Down syndrome, tuberous sclerosis and neurofibromatosis
excl_com <- unique(rbindlist(list(
  read_parquet(file.path(der, "excl_downs_syndome.parquet"), col_select = "LopNr"),
  read_parquet(file.path(der, "excl_Tub_sclerosis.parquet"), col_select = "LopNr"),
  read_parquet(file.path(der, "excl_Neurofibromatosis.parquet"), col_select = "LopNr")
)))

TPR <- TPR[!excl_com, on = "LopNr"]




# Remove individuals with childhood cancer
TPR <- TPR[!CCS, on = "LopNr"]

# Exclude potential controls with re-used PIN
TPR <- TPR[aterpnr == 0]




secondary_mace <- mace %>%
  left_join(adsl2 %>% select(LopNr, baseline, Diagnose),
            by = join_by(LopNr, INDATUM_MACE > baseline)) %>%
  filter(Diagnose_MACE != Diagnose) %>%
  distinct(LopNr, .keep_all = TRUE) %>%
  select(LopNr, INDATUM_MACE, Diagnose_MACE)

adsl3 <- adsl2 %>%
  left_join(secondary_mace, by = "LopNr")



time_to_event_comprisk <- function(data, event) {

  ind_col   <- paste0("INDATUM_", event)
  event_col <- paste0(event, "comprisk")
  years_col <- paste0(event, "compriskyrs")

  data %>%
    mutate(
      !!event_col := case_when(
        !is.na(.data[[ind_col]]) & .data[[ind_col]] <= cens ~ 1,
        !is.na(deathdt) & deathdt == cens                 ~ 2,
        TRUE                                             ~ 0
      ),

      !!years_col := as.numeric(
        if_else(.data[[event_col]] == 1, .data[[ind_col]], cens) - baseline
      ) / 365.25,

      !!event_col := factor(
        .data[[event_col]],
        levels = c(0, 1, 2),
        labels = c("Censored", "Event", "Death")
      )
    )
}



adsl3 <- adsl3 %>%
  time_to_event_comprisk("MACE") %>%













adsl3[adsl3$LopNr == 11434109, c("INDATUM_MACE", "Diagnose_MACE")] <- NA



check <- adsl3 %>%
  filter(deathdt == INDATUM_MACE, Diagnose_MACE != "CV death") %>%
  select(LopNr, baseline, deathdt, INDATUM_MACE, Diagnose_MACE)




adsl3 <- adsl2 %>%
  left_join(
    mace,
    by = join_by(LopNr, closest(baseline < INDATUM_MACE)),
    multiple = "first"
  )


adsl3 <- adsl2 %>%
  left_join(
    mace,
    by = join_by(LopNr, baseline < INDATUM_MACE)
  ) %>%
  distinct(LopNr, .keep_all = TRUE)









# * For many individuals with aterpnr == 1, two death records exist:
# one from the 1900s and one from the 2000s.
# Within each priority level, the most recent death date is preferred,
# as these individuals are included in most studies despite aterpnr == 1.

# ** AR could be obtained directly from the death register. However,
# for a few individuals with aterpnr == 1, the registered year does not
# correspond to the derived death date. Therefore, AR is derived from
# deathdt to ensure consistency. ULORSAK may also be incorrect for
# these individuals and should be interpreted with caution.





# Add underlying cause of death from the latest death record
all_cause_death <- all_cause_death %>%
  left_join(
    death %>%
      arrange(LopNr, desc(DODSDAT)) %>%
      distinct(LopNr, .keep_all = TRUE) %>%
      select(LopNr, AR, ULORSAK),
    by = "LopNr"
  )



check <- all_cause_death %>%
  filter(!is.na(AR), AR != year(deathdt)) %>%
  select(LopNr, AR, deathdt, ULORSAK, aterpnr_death)




check <- death %>%
  select(LopNr, DODSDAT_death = DODSDAT) %>%
  inner_join(
    death_avi %>% select(LopNr, DODSDAT_death_avi = DODSDAT),
    by = "LopNr"
  ) %>%
  filter(DODSDAT_death != DODSDAT_death_avi)




# Add underlying cause of death
all_cause_death <- all_cause_death %>%
  left_join(death %>% select(LopNr, ULORSAK), by = "LopNr")



# For many individuals with aterpnr == 1, two death records exist:
# one from the 1900s and one from the 2000s.
# Prioritize the most recent death record, as these individuals are
# included in most studies despite having aterpnr == 1.

death <- death %>%
  arrange(LopNr, desc(DODSDAT)) %>%
  distinct(LopNr, .keep_all = TRUE)





c(10157655, 4253133, 5511586, 11908486, 6210840,
  5378186, 1418175, 8143590, 1399698, 1425571,
  920034, 1505741, 13762723, 9792641, 2943699,
  13818383, 4355347, 4904243, 556728, 7080795,
  11107650, 4998482, 4411364)













check_TPR <- bind_rows(
  death %>% select(LopNr, DODSDAT),
  death_avi %>% select(LopNr, DODSDAT)
) %>%
  left_join(SwedeHF, by = "LopNr") %>%
  left_join(TPR %>% select(LopNr, DODSDAT_TPR), by = "LopNr") %>%
  mutate(
    deathdt_raw     = ymd(DODSDAT, quiet = TRUE),
    deathdt_SwedeHF = ymd(DODSDAT_SwedeHF, quiet = TRUE),
    deathdt_TPR     = ymd(DODSDAT_TPR, quiet = TRUE)
  ) %>%
  group_by(LopNr) %>%
  filter(
    all(is.na(deathdt_raw)),
    all(is.na(deathdt_SwedeHF)),
    any(!is.na(deathdt_TPR))
  ) %>%
  ungroup()



n_distinct(check_TPR$LopNr)



check_TPR %>%
  select(LopNr, DODSDAT, DODSDAT_TPR) %>%
  distinct() %>%
  arrange(LopNr) %>%
  View()




check_TPR %>%
  mutate(
    deathdt_imputed = format_date(DODSDAT),
    diff_days = as.numeric(deathdt_TPR - deathdt_imputed)
  ) %>%
  select(LopNr, DODSDAT, DODSDAT_TPR,
         deathdt_imputed, deathdt_TPR, diff_days) %>%
  distinct() %>%
  arrange(LopNr) %>%
  View()











left_join(read_parquet(file.path(der, "FirstTimeOutcome_MACE.parquet")) %>%
            select(LopNr, INDATUM_MACE),
          by = "LopNr") %>%
mutate(baseline = if_else(
  INDATUM_MACE >= pmax(diadt %m+% years(5), ymd("1990-01-01")),
  INDATUM_MACE,
  as.Date(NA)
)) %>%
filter(!is.na(baseline))




death <- read_parquet(file.path(der, "all_cause_death.parquet")) %>%
  select(LopNr, deathdt) %>%
  distinct()

ctrl_parents <- ctrl_parents %>%
  left_join(
    death %>% rename(deathdt_Far = deathdt),
    by = c("LopNr_Far" = "LopNr"),
    na_matches = "never"
  ) %>%
  left_join(
    death %>% rename(deathdt_Mor = deathdt),
    by = c("LopNr_Mor" = "LopNr"),
    na_matches = "never"
  ) %>%
  left_join(
    death %>% rename(deathdt_AdFar = deathdt),
    by = c("LopNr_AdFar" = "LopNr"),
    na_matches = "never"
  ) %>%
  left_join(
    death %>% rename(deathdt_AdMor = deathdt),
    by = c("LopNr_AdMor" = "LopNr"),
    na_matches = "never"
  )


parents_yearly <- ctrl_parents %>%
  mutate(
    across(starts_with(c("adoptdt", "deathdt")), year),
    birth_year = Fodelsor
  ) %>%
  pivot_longer(
    cols = c(birth_year, starts_with(c("adoptdt", "deathdt"))),
    values_to = "Year",
    values_drop_na = TRUE
  ) %>%
  select(LopNr, Year) %>%
  distinct() %>%
  left_join(ctrl_parents, by = "LopNr") %>%
  filter(Year >= Fodelsor) %>%
  mutate(
    Mother = case_when(
      Year >= year(adoptdt_mor) & Year >= year(deathdt_AdMor) ~ NA,
      Year >= year(adoptdt_mor) ~ LopNr_AdMor,
      Year >= year(deathdt_Mor) ~ NA,
      TRUE ~ LopNr_Mor
    ),
    Father = case_when(
      Year >= year(adoptdt_far) & Year >= year(deathdt_AdFar) ~ NA,
      Year >= year(adoptdt_far) ~ LopNr_AdFar,
      Year >= year(deathdt_Far) ~ NA,
      TRUE ~ LopNr_Far
    )
  ) %>%
  select(LopNr, Year, Mother, Father) %>%
  distinct() %>%
  arrange(LopNr, Year)





















par_ad <- par_ad %>%
  mutate(
    adoptdt_far      = format_date(DatFranAdFar),
    adoptdt_mor      = format_date(DatFranAdMor),
    stop_adoptdt_far = format_date(DatTillAdFar),
    stop_adoptdt_mor = format_date(DatTillAdMor)
  )




# Convert to Date, replacing unknown month/day with 01.
format_date <- function(x) {
  x <- as.character(x)
  x <- trimws(x)

  date_string <- case_when(
    nchar(x) == 8 & substr(x, 5, 8) == "0000" ~ paste0(substr(x, 1, 4), "0101"),
    nchar(x) == 8 & substr(x, 7, 8) == "00"   ~ paste0(substr(x, 1, 6), "01"),
    nchar(x) == 6 & substr(x, 1, 2) %in% c("19", "20") ~ paste0(x, "01"),
    TRUE ~ x
  )

  ymd(date_string, quiet = TRUE)
}










par_ad %>%
  select(DatFranAdMor, DatFranAdFar, DatTillAdMor, DatTillAdFar) %>%
  pivot_longer(everything(), names_to = "variable", values_to = "datum") %>%
  filter(!is.na(datum)) %>%
  filter(is.na(ymd(datum, quiet = TRUE))) %>%
  count(variable, datum, sort = TRUE)














baseline_1y <- function(data, Name) {

  message(Name)
  file_path <- file.path(der, paste0("EVENTS_", Name, ".parquet"))

  if (!file.exists(file_path)) {
    message("File not found: ", file_path)
    return(data)
  }

  tmp <- read_parquet(file_path) %>%
    select(LopNr, INDATUM)

  col_name <- paste0("bl_1y_", Name)

  if (col_name %in% colnames(data)) {
    data <- data %>% select(-all_of(col_name))
  }

  df_adsl <- data %>%
    left_join(tmp, by = "LopNr")

  df_temporary <- df_adsl %>%
    filter(INDATUM >= baseline %m-% years(1),
           INDATUM < baseline)

  df_for_join <- data.frame(LopNr = unique(df_temporary$LopNr)) %>%
    mutate(!!sym(col_name) := 1)

  data <- data %>%
    left_join(df_for_join, by = "LopNr")

  data[col_name][is.na(data[col_name])] <- 0
  data[[col_name]] <- ynf(data[[col_name]])

  return(data)
}
























baseline <- function(data, Name) {

  message(Name)
  file_path <- file.path(der, paste0("EVENTS_", Name, ".parquet"))

  if (!file.exists(file_path)) {
    file_path <- file.path(meds, paste0("EVENTS_", Name, "_prescription.parquet"))
  }

  if (!file.exists(file_path)) {
    message("File not found: ", file_path)
    return(data)
  }

  tmp <- read_parquet(file_path)

  date_var <- if ("INDATUM" %in% names(tmp)) "INDATUM" else
              if ("EDATUM" %in% names(tmp)) "EDATUM" else
              paste0("EDATUM_", Name)

  tmp <- tmp %>%
    transmute(LopNr, INDATUM = .data[[date_var]])

  col_name <- paste0("bl_", Name)

  if (col_name %in% colnames(data)) {
    data <- data %>% select(-all_of(col_name))
  }

  df_adsl <- data %>%
    left_join(tmp, by = "LopNr")

  df_temporary <- df_adsl %>%
    filter(INDATUM < baseline)

  df_for_join <- data.frame(LopNr = unique(df_temporary$LopNr)) %>%
    mutate(!!sym(col_name) := 1)

  data <- data %>%
    left_join(df_for_join, by = "LopNr")

  data[col_name][is.na(data[col_name])] <- 0
  data[[col_name]] <- ynf(data[[col_name]])

  return(data)
}




baseline_7y <- function(data, Name) {

  message(Name)
  file_path <- file.path(der, paste0("EVENTS_", Name, ".parquet"))

  if (!file.exists(file_path)) {
    file_path <- file.path(meds, paste0("EVENTS_", Name, "_prescription.parquet"))
  }

  if (!file.exists(file_path)) {
    message("File not found: ", file_path)
    return(data)
  }

  tmp <- read_parquet(file_path)

  date_var <- if ("INDATUM" %in% names(tmp)) "INDATUM" else
              if ("EDATUM" %in% names(tmp)) "EDATUM" else
              paste0("EDATUM_", Name)

  tmp <- tmp %>%
    transmute(LopNr, INDATUM = .data[[date_var]])

  col_name <- paste0("bl_7y_", Name)

  if (col_name %in% colnames(data)) {
    data <- data %>% select(-all_of(col_name))
  }

  df_adsl <- data %>%
    left_join(tmp, by = "LopNr")

  df_temporary <- df_adsl %>%
    filter(INDATUM >= baseline %m-% years(7),
           INDATUM < baseline)

  df_for_join <- data.frame(LopNr = unique(df_temporary$LopNr)) %>%
    mutate(!!sym(col_name) := 1)

  data <- data %>%
    left_join(df_for_join, by = "LopNr")

  data[col_name][is.na(data[col_name])] <- 0
  data[[col_name]] <- ynf(data[[col_name]])

  return(data)
}




















pval_func <- function(pval) {
  case_when(
    is.na(pval)  ~ "",
    pval > 0.1   ~ sprintf("%.2f", pval),
    pval >= 0.001 ~ sprintf("%.3f", pval),
    TRUE         ~ "<0.001"
  )
}


collect() %>%
{if (!is.null(ICD_CODE_EX)) filter(., !grepl(ICD_CODE_EX, ATC)) else .} %>%
print_time()

message(paste("Started creating data for", NAME,
              "with ICD_CODE:", ICD_CODE,
              if (!is.null(ICD_CODE_EX)) paste("excluding:", ICD_CODE_EX) else ""))












rm(list = ls())

library(arrow)
library(dplyr)
library(splines)

# Read in data
advl_aggreg <- open_dataset(
  "/safe/data/APNC/SCARLET mortality/Data/Derived/advl_aggreg.parquet"
) %>% collect()

advl_aggreg$CCS_kohort <- relevel(
  as.factor(advl_aggreg$CCS_kohort), ref = "0"
)

# Prediction grid
age <- seq(min(advl_aggreg$age, na.rm = TRUE),
           max(advl_aggreg$age, na.rm = TRUE),
           length.out = 200)

# Define fixed knots
spline_df <- 2

k <- quantile(advl_aggreg$age,
              probs = seq(0, 1, length.out = spline_df + 1),
              na.rm = TRUE)

k_inner <- k[-c(1, length(k))]
k_bound <- k[c(1, length(k))]

# Fit Poisson model with age-varying group effect
fit <- glm(
  death ~ ns(age, knots = k_inner,
             Boundary.knots = k_bound) * CCS_kohort +
    sex + as.factor(y) + offset(log(N)),
  family = poisson(),
  data = advl_aggreg
)

# Extract relevant coefficients
coef_names <- c(
  "CCS_kohort1",
  grep(":CCS_kohort1$", names(coef(fit)), value = TRUE)
)

b <- coef(fit)[coef_names]
V <- vcov(fit)[coef_names, coef_names]

# Function to calculate SIR and 95% CI
rate_ratio <- function(t) {

  X <- cbind(1, ns(t, knots = k_inner,
                  Boundary.knots = k_bound))

  logSIR <- as.numeric(X %*% b)

  SE_LOGSIR <- sqrt(rowSums((X %*% V) * X))

  data.frame(
    age   = t,
    sir   = exp(logSIR),
    lower = exp(logSIR - qnorm(0.975) * SE_LOGSIR),
    upper = exp(logSIR + qnorm(0.975) * SE_LOGSIR)
  )
}

SIR_df <- rate_ratio(age)

# Save data to make the plot in SAS
writexl::write_xlsx(
  x = SIR_df,
  path = "/safe/data/APNC/SCARLET mortality/Data/Results/SIRspline.xlsx"
)





































# Calculate for all exposures
ARR_table <- map_dfr(
  c("Hypertension", "Diabetes", "Dyslipidemia", "exposures"),
  ~ calculate_ARR(adtte, outcome = "MACE", .x, adj = FALSE)
)

# Manually specify confidence intervals
ARR_manual <- tibble(
  Outcome   = "MACE",
  Exposure  = c("Hypertension", "Diabetes", "Dyslipidemia", "exposures"),
  Group     = "Cases",
  ARR_lower = c(42.6, 15.8, 45.2, 86.6),
  ARR_upper = c(79.3, 39.7, 80.5, 138.0)
)

ARR_MACE <- ARR_table %>%
  left_join(ARR_manual, by = c("Outcome", "Exposure", "Group")) %>%
  mutate(
    ARR = ifelse(Group == "Cases",
                 sprintf("%.1f (%.1f - %.1f)", ARR, ARR_lower, ARR_upper),
                 "")
  )














# BMI at first delivery following cancer diagnosis from 1992 onward
FAS_birth_BMI <- FAS_birth %>%
  mutate(BFODDAT = as.Date(BFODDAT),
         diadt = as.Date(diadt)) %>%
  filter(mother_case == 1,
         BFODDAT >= as.Date("1992-01-01"),
         BFODDAT > diadt) %>%
  group_by(LopNr, mother_group) %>%
  slice_min(BFODDAT, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  filter(!is.na(MVIKT) & !is.na(MLANGD)) %>%
  mutate(BMI = as.numeric(MVIKT) / ((as.numeric(MLANGD)/100)^2),
         BMI_group = case_when(
           BMI < 18.5 ~ 1,
           BMI < 25   ~ 2,
           BMI < 30   ~ 3,
           BMI >= 30  ~ 4
         ),
         BMI_group = factor(BMI_group,
                            levels = 1:4,
                            labels = c("Underweight",
                                       "Normal weight",
                                       "Overweight",
                                       "Obesity")))

get_disease_all(Disease = "Other_cancer", ICD10 = "^C",
                ICD10_excl = "^C91|^C50|^C921|^C1[6-8]|^C64|^C34|^C254|^C73|^C659|^C669|^C67|^C680|^C688|^C689")


attr(adsl$bl_Other_cancer, "label") <- "Other cancers"




cancer_vars <- c(
  "bl_ALL",
  "bl_Breast_cancer",
  "bl_CML",
  "bl_GIST",
  "bl_Kidney_cancer",
  "bl_Lung_cancer",
  "bl_pNET",
  "bl_Thyroid_cancer",
  "bl_Urothelial_cancer"
)

FAS <- FAS %>%
  mutate(
    n_cancers = rowSums(across(all_of(cancer_vars), ~ . == "Yes"),
                       na.rm = TRUE)
  )







# Priority of death dates:
# 1. Valid original date in death
# 2. Valid original date in death_avi
# 3. Valid date in SwedeHF
# 4. Imputed date using format_DODSDAT()




all_cause_death <- bind_rows(
  death %>% select(LopNr, DODSDAT, aterpnr),
  death_avi %>% select(LopNr, DODSDAT, aterpnr)
) %>%
  left_join(
    SwedeHF %>% select(LopNr, DODSDAT_SwedeHF = DODSDAT),
    by = "LopNr"
  ) %>%
  mutate(
    deathdt_raw = ymd(DODSDAT, quiet = TRUE),
    deathdt_SwedeHF = ymd(DODSDAT_SwedeHF, quiet = TRUE)
  ) %>%
  arrange(is.na(deathdt_raw)) %>%
  mutate(
    deathdt = coalesce(
      deathdt_raw,
      deathdt_SwedeHF,
      format_DODSDAT(DODSDAT)
    )
  ) %>%
  filter(!is.na(deathdt)) %>%
  distinct(LopNr, .keep_all = TRUE) %>%
  select(LopNr, deathdt, aterpnr)







check %>%
  inner_join(
    SwedeHF %>% select(LopNr, DODSDAT),
    by = "LopNr",
    suffix = c("_death", "_SwedeHF")
  ) %>%
  filter(!is.na(DODSDAT_SwedeHF))



check <- death %>%
  filter(is.na(ymd(DODSDAT, quiet = TRUE))) %>%
  anti_join(death_avi, by = "LopNr") %>%
  select(LopNr, DODSDAT)

check




all_cause_death <- all_cause_death %>%
  mutate(aterpnr_death = if_else(
    LopNr %in% c(70474, 199679, 201485, 202246, 210478, 420163, 626109),
    1, 0
  ))








all_cause_death <- bind_rows(
  death %>% select(LopNr, DODSDAT),
  death_avi %>% select(LopNr, DODSDAT)
) %>%
  mutate(
    deathdt_raw = ymd(DODSDAT, quiet = TRUE),
    deathdt = format_DODSDAT(DODSDAT)
  ) %>%
  filter(!is.na(deathdt)) %>%
  arrange(is.na(deathdt_raw)) %>%
  distinct(LopNr, .keep_all = TRUE) %>%
  select(LopNr, deathdt)






all_cause_death <- bind_rows(
  death %>% select(LopNr, DODSDAT),
  death_avi %>% select(LopNr, DODSDAT)
) %>%
  mutate(
    deathdt_raw = ymd(DODSDAT, quiet = TRUE),
    deathdt_fmt = format_DODSDAT(DODSDAT)
  ) %>%
  summarise(
    deathdt = coalesce(
      first(deathdt_raw, na_rm = TRUE),
      first(deathdt_fmt, na_rm = TRUE)
    ),
    .by = LopNr
  ) %>%
  filter(!is.na(deathdt))













all_cause_death <- bind_rows(
  death %>% select(LopNr, DODSDAT),
  death_avi %>% select(LopNr, DODSDAT)
) %>%
  summarise(
    deathdt = coalesce(
      first(ymd(DODSDAT, quiet = TRUE), na_rm = TRUE),
      first(format_DODSDAT(DODSDAT), na_rm = TRUE)
    ),
    .by = LopNr
  ) %>%
  filter(!is.na(deathdt))


ymd(c("20230000", "20230500", "202305", "20230512"),
    quiet = TRUE)















check <- death %>%
  select(LopNr, DODSDAT) %>%
  inner_join(
    death_avi %>% select(LopNr, DODSDAT),
    by = "LopNr",
    suffix = c("_death", "_avi")
  ) %>%
  filter(DODSDAT_death != DODSDAT_avi) %>%
  arrange(LopNr)

check

death <- open_dataset(file.path(parquet,"ut_r_dors_34759_2025.parquet")) %>% collect() 

death_avi <- open_dataset(file.path(parquet,"ut_r_dors_avi_34759_2025.parquet")) %>% collect() 







# Convert DODSDAT to Date, replacing unknown month/day with 01.
format_DODSDAT <- function(x) {
  x <- as.character(x)
  x <- trimws(x)

  date_string <- case_when(
    nchar(x) == 8 & substr(x, 5, 8) == "0000" ~ paste0(substr(x, 1, 4), "0101"),
    nchar(x) == 8 & substr(x, 7, 8) == "00" ~ paste0(substr(x, 1, 6), "01"),
    nchar(x) == 6 & substr(x, 1, 2) %in% c("19", "20") ~ paste0(x, "01"),
    TRUE ~ x
  )

  ymd(date_string, quiet = TRUE)
}







# Main death register
death <- open_dataset(file.path(parquet,"ut_r_dors_34759_2025.parquet")) %>% collect() %>%
         rename(LopNr= LopNr_PersonNr) %>%
         filter(!LopNr %in% c(3225424,2389236,3484010,1403448)) %>% # These are LopNr with wrong death format but correct one in avi
         mutate(deathdt = format_DODSDAT(DODSDAT))



# Supplementary death register (AVI)
death_avi <- open_dataset(file.path(parquet,"ut_r_dors_avi_34759_2025.parquet")) %>% collect() %>%
             rename(LopNr= LopNr_PersonNr) %>%
             filter(!LopNr %in% c(456326,87319,238110)) %>% # These are LopNr with wrong death format but correct one in main
             mutate(deathdt = format_DODSDAT(DODSDAT))


# Keep all main-register records; add AVI records only for new patients.
all_cause_death <- bind_rows(
  death %>% select(LopNr, DODSDAT, deathdt),
  death_avi %>% anti_join(death, by = "LopNr") %>% select(LopNr, DODSDAT, deathdt)
)

# Retain first recorded death on or after 2000-01-01 for each patient.
all_cause_death <- all_cause_death %>%
  filter(!is.na(deathdt), deathdt >= as.Date("2018-01-01")) %>%
  arrange(LopNr, deathdt) %>%
  group_by(LopNr) %>%
  slice(1) %>%
  ungroup() %>%
  select(LopNr,deathdt)

all_cause_death %>% write_parquet(file.path(der,"all_cause_death.parquet"))



























###############################################################################
# CASES
###############################################################################

cases <- copy(STUDY_GROUPS)

cases <- cases[!is.na(Baseline_date)]

# Require survival beyond MACE
cases <- cases[is.na(Death_dt) | Death_dt > Baseline_date]

# Calculate age and calendar year at MACE
cases[, Year_MACE := as.integer(format(Baseline_date, "%Y"))]
cases[, Age_MACE := Year_MACE - B_Year]

# Remove missing matching variables
cases <- cases[complete.cases(Sex, Age_MACE, Year_MACE)]

cases <- unique(cases, by = "LopNr")

# Create matched set identifier
cases[, set := .I]



###############################################################################
# CREATE STRATA = SEX x AGE_MACE x YEAR_MACE
###############################################################################

setkey(controls, Sex, Age_MACE, Year_MACE)

strata <- controls[, .(start = .I[1L], n = .N),
                   by = .(Sex, Age_MACE, Year_MACE)]

cases <- strata[cases, on = .(Sex, Age_MACE, Year_MACE)]

cases[is.na(n), n := 0L]


###############################################################################
# MATCHING
###############################################################################

sel <- data.table(set = integer(),
                  row = integer())

used <- rep(FALSE, nrow(controls))

for (i in sample.int(nrow(cases))) {

  if (cases$n[i] == 0L) next

  rows <- seq.int(cases$start[i], length.out = cases$n[i])

  # Exclude already selected controls
  rows <- rows[!used[rows]]

  if (length(rows) < k) next

  selected <- rows[sample.int(length(rows), k)]

  sel <- rbind(sel, data.table(set = cases$set[i],
                             row = selected))

  used[selected] <- TRUE
}


###############################################################################
# FINAL MATCHED POPULATION
###############################################################################

matched_cases <- cases[set %in% sel$set]

matched_controls <- controls[sel$row]
matched_controls[, set := sel$set]

matched_cases[, risk_group := 1L]
matched_controls[, risk_group := 0L]

matched_cases[, c("start", "n") := NULL]

matched <- rbindlist(list(matched_cases, matched_controls),
                     use.names = TRUE, fill = TRUE)

setorder(matched, set, -risk_group)



# Number of cases and controls
table(matched$risk_group)

# Number of individuals per matched set
table(matched[, .N, by = set]$N)

# Unmatched cases
unmatched <- cases[!set %in% sel$set]

nrow(unmatched)

# Check duplicated individuals
anyDuplicated(matched$LopNr)

# Validate matching criteria
matched[, .(
  Sex_match  = uniqueN(Sex) == 1,
  Age_match  = uniqueN(Age_MACE) == 1,
  Year_match = uniqueN(Year_MACE) == 1
), by = set]



arrow::write_parquet(excl_downs_syndome, file.path(der, "excl_downs_syndome.parquet"))

excl_downs_syndome <- read.csv(
  "/safe/data/APNC/SCARLET Riskfactors/Data/Derived/excl_downs_syndome.csv"
)

parquet_get_dia_events <-   function(REG="SV",Name="MI",ICD_string = "^I21|^I22",ICD_exclude=NULL, position = 1,Year_min=1996,Year_max=Inf){
  print(paste0(Name,": ",REG,": ", ICD_string))
  file_name <-
    dplyr::case_when(REG=="SV"~"/safe/data/Original data 2026/PARQUET/ut_r_par_sv_34759_2025.parquet",
                     REG=="OV"~"/safe/data/Original data 2026/PARQUET/ut_r_par_ov_34759_2025.parquet",
                     REG=="CDR"~"/safe/data/Original data 2026/PARQUET/ut_r_dors_34759_2025.parquet",
                     REG=="VPR"~"/safe/data/Original data 2026/PARQUET/VPR_diags.parquet",
                     TRUE~"/safe/data/Original data 2026/PARQUET/ut_r_par_sv_34759_2025.parquet")

  number_of_columns <- dplyr::case_when(REG=="CDR"~48,
                                       REG=="VPR"~6,
                                       TRUE~30)

  apa_string <-
    paste0("open_dataset('",file_name,"') %>% rename(LopNr= LopNr_PersonNr) %>%",
           if_else(REG=="CDR", 'mutate(HDIA=ULORSAK) %>% mutate(UTDATUM=as_date(paste(substr(DODSDAT,1,4),if_else(substr(DODSDAT,5,6)=="00"|substr(DODSDAT,5,6)=="","01",substr(DODSDAT,5,6)),if_else(substr(DODSDAT,7,8)=="00"|substr(DODSDAT,7,8)=="","01",substr(DODSDAT,7,8)),sep="-"))) %>% ', ""),
           " mutate(across(c(HDIA,DIA1:DIA",number_of_columns,"),~sub('\\\\.|\\\\,|\\\\-','',.))) %>%
           filter(AR>=",Year_min,",AR<",Year_max,") %>%",
           if_else(position!=1,
                   paste0("filter(if_any(.cols=c(HDIA,DIA1:DIA",number_of_columns,"),.fns=list(G=~grepl('",ICD_string,"',.x)))) %>%"),
                   paste0("filter(grepl('",ICD_string,"',HDIA)) %>%")),
           "group_by(LopNr) %>%",
           dplyr::case_when(REG=="SV"~"arrange(UTDATUM,.by_group = TRUE) %>%",
                            REG=="OV"~"mutate(UTDATUM=INDATUM) %>% arrange(INDATUM,.by_group = TRUE) %>%",
                            REG=="CDR"~"mutate(INDATUM=UTDATUM) %>% arrange(UTDATUM,.by_group = TRUE) %>%",
                            REG=="VPR"~"mutate(INDATUM=UTDATUM) %>% arrange(UTDATUM,.by_group = TRUE) %>%",
                            TRUE~"arrange(INDATUM,.by_group = TRUE) %>%"),
           "collect() %>%",
           if_else(!is.null(ICD_exclude),
                   if_else(position!=1,
                           paste0("filter(!if_any(.cols=c(HDIA,DIA1:DIA", number_of_columns, "),.fns=list(G=~grepl('", ICD_exclude, "',.x)))) %>%"),
                           paste0("filter(!grepl('", ICD_exclude, "',HDIA)) %>%")), ""),
           dplyr::case_when(REG=="SV"~"select(LopNr,AR,INDATUM,UTDATUM,HDIA,DIA1:DIA30,ALDER,KON) %>%",
                            REG=="OV"~"select(LopNr,AR,INDATUM,UTDATUM,HDIA,DIA1:DIA30) %>%",
                            REG=="CDR"~"select(LopNr,AR,UTDATUM,INDATUM,HDIA,DIA1:DIA48) %>%",
                            REG=="VPR"~"select(LopNr,AR,UTDATUM,INDATUM,HDIA,DIA1:DIA6) %>%",
                            TRUE~"select(LopNr,AR,INDATUM,UTDATUM,HDIA,DIA1:DIA30,ALDER,KON) %>%"),
           "identity()")
  apa <- eval(parse(text=apa_string)) %>% mutate(Diagnose=Name,Reg=REG)
  return(apa)
}




















get_disease <- function(Disease = "Overall_CV_Diag",
                        Register = c("SV", "OV"),
                        Position = 2,
                        YearICD10 = c(1970, 2025),
                        ICD10 = "^I|^Q2[2-3]|^Q243<^Q244",
                        ICD10_excl = NULL) {

  X_list <- list()

  # INPATIENT ICD10
  if ("SV" %in% Register) {
    X_list[["SV"]] <- parquet_get_dia_events(REG="SV", Name = Disease, ICD_string = ICD10,ICD_exclude = ICD10_excl, position = Position,Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  # OUTPATIENT ICD10
  if ("OV" %in% Register) {
    X_list[["OV"]] <- parquet_get_dia_events(REG="OV", Name = Disease, ICD_string = ICD10,ICD_exclude = ICD10_excl, position = Position, Year_min = max(1987, YearICD10[1]), Year_max = YearICD10[2])
  }

  # CDR ICD10
  if ("CDR" %in% Register) {
    X_list[["CDR"]] <- parquet_get_dia_events("CDR", Name = Disease, ICD_string = ICD10, position = Position,Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  #  colnames(X_SV)==colnames(X_OV) #kontroll
  # Combine registers and keep first diagnosis
  X <- bind_rows(X_list) %>%
    group_by(LopNr) %>%
    arrange(INDATUM, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    select(LopNr, INDATUM, Diagnose,UTDATUM)

  # Add disease-specific variables
  X[, paste0("INDATUM_", Disease)] <- X$INDATUM
  X[, paste0("UTDATUM_", Disease)] <- X$UTDATUM
  X[, Disease] <- 1

  # Save only final dataset
  X %>%write_parquet(file.path(der,paste0("FirstTimeOutcome_",Disease, ".parquet")))

}


















































get_disease <- function(Disease = "Overall_CV_Diag",
                        Register = c("SV", "OV"),
                        Position = 2,
                        YearICD10 = c(2018, 2026),
                        ICD10 = "^I|^Q2[2-3]|^Q243<^Q244",
                        ICD10_excl = NULL) {

  X_list <- list()

  # INPATIENT ICD10
  if ("SV" %in% Register) {
    X_list[["SV"]] <- parquet_get_dia_events(REG="SV", Name = Disease, ICD_string = ICD10,ICD_exclude = ICD10_excl, position = Position,Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  # OUTPATIENT ICD10
  if ("OV" %in% Register) {
    X_list[["OV"]] <- parquet_get_dia_events(REG="OV", Name = Disease, ICD_string = ICD10,ICD_exclude = ICD10_excl, position = Position, Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  # CDR ICD10
  if ("CDR" %in% Register) {
    X_list[["CDR"]] <- parquet_get_dia_events("CDR", Name = Disease, ICD_string = ICD10, position = Position,Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  #  colnames(X_SV)==colnames(X_OV) #kontroll
  # Combine registers and keep first diagnosis
  X <- bind_rows(X_list) %>%
    group_by(LopNr) %>%
    arrange(INDATUM, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    select(LopNr, INDATUM, Diagnose,UTDATUM)

  # Add disease-specific variables
  X[, paste0("INDATUM_", Disease)] <- X$INDATUM
  X[, paste0("UTDATUM_", Disease)] <- X$UTDATUM
  X[, Disease] <- 1

  # Save only final dataset
  X %>%write_parquet(file.path(der,paste0("FirstTimeOutcome_",Disease, ".parquet")))

}


















































21 (28.8%)	7 (3.6%)	21 (6.9%)
17 (23.3%)	34 (17.7%)	70 (22.9%)
11 (15.1%)	61 (31.8%)	85 (27.8%)
8 (11.0%)	25 (13.0%)	117 (38.2%)
5 (6.8%)	10 (5.2%)	32 (10.5%)
3 (4.1%)	11 (5.7%)	23 (7.5%)
2 (2.7%)	58 (30.2%)	62 (20.3%)
2 (2.7%)	1 (0.5%)	18 (5.9%)
1 (1.4%)	3 (1.6%)	74 (24.2%)
3 (4.1%)	34 (17.7%)	37 (12.1%)

n_CV_5y_priorDeath <- lapply(CV_5y_priorDeath$Disease, function(Disease) {

  read_parquet(file.path(der, paste0("EVENTS_", Disease, ".parquet"))) %>%
    inner_join(adsl %>%
                 filter(CV_death_ULORSAK == 1 & !is.na(deathdt)) %>%
                 select(LopNr, deathdt), by = "LopNr") %>%
    mutate(diff = as.numeric(deathdt - INDATUM) / 365.25) %>%
    filter(diff >= 0 & diff <= 5) %>%
    select(LopNr)

}) %>%
  bind_rows() %>%
  summarise(n = n_distinct(LopNr)) %>%
  pull(n)










look <- adsl %>%
  filter(CV_death_ULORSAK == 1 & !is.na(deathdt)) %>%
  select(LopNr, CV_dia_validation_5y) %>%
  left_join(CV_5y_priorDeath, by = "LopNr") %>%
  mutate(`Heart disease` = coalesce(`Heart disease`, 0))










count_prior_death <- function(Disease) {

  read_parquet(file.path(der, paste0("EVENTS_", Disease, ".parquet"))) %>%
    inner_join(adsl %>% filter(CV_death_ULORSAK == 0 & !is.na(deathdt)) %>%
                 select(LopNr, deathdt), by = "LopNr") %>%
    mutate(diff = as.numeric(deathdt - INDATUM) / 365.25) %>%
    filter(diff >= 0 & diff <= 5) %>%
    summarise(Disease = Disease,
              n = n_distinct(LopNr))
}


CV_5y_priorDeath <- bind_rows(
  count_prior_death("Heart disease"),
  count_prior_death("Rheumatic heart diseases"),
  count_prior_death("Hypertension"),
  count_prior_death("Ischemic Heart Disease"),
  count_prior_death("Diseases of pulmonary circulation"),
  count_prior_death("Pericardial disease"),
  count_prior_death("Endocarditis_Valvular disease"),
  count_prior_death("Myocarditis"),
  count_prior_death("Cardiomyopathy"),
  count_prior_death("Arrhythmias"),
  count_prior_death("Heart Failure"),
  count_prior_death("Other heart diseases"),
  count_prior_death("Cerebrovascular disease"),
  count_prior_death("Diseases of arteries and arterioles"),
  count_prior_death("Diseases of veins and lymphatics"),
  count_prior_death("Other disorders of the circulatory system")
) %>% arrange(desc(n))















## Overall cardiovascular disease
get_disease(Disease = "Heart disease", ICD8 = "^39|^40|^41|^42|^43|^44|^45[0-8]", ICD9 = "^39|^40|^41|^42|^43|^44|^45", ICD10 = "^I")

## Rheumatic heart diseases
get_disease(Disease = "Rheumatic heart diseases", ICD = "^39[0-8]|^I0[0-9]")

## Hypertension
get_disease(Disease = "Hypertension", ICD8 = "^40[0-4]", ICD9 = "^40[1-5]", ICD10 = "^I1[0-5]")

## Ischemic heart disease
get_disease(Disease = "Ischemic Heart Disease", ICD = "^41[0-4]|^I2[0-5]")

## Diseases of pulmonary circulation
get_disease(Disease = "Diseases of pulmonary circulation", ICD8 = "^426|^450", ICD9 = "^41[5-7]", ICD10 = "^I2[6-8]")

## Pericardial disease
get_disease(Disease = "Pericardial disease", ICD = "^420|^423|^I3[0-2]")

## Endocarditis/Valvular disease
get_disease(Disease = "Endocarditis_Valvular disease", ICD = "^421|^424|^I3[3-9]")

## Myocarditis
get_disease(Disease = "Myocarditis", ICD = "^422|^I4[01]")

## Cardiomyopathy
get_disease(Disease = "Cardiomyopathy", ICD = "^425|^I4[23]")

## Arrhythmias
get_disease(Disease = "Arrhythmias", ICD8 = "^427[2-8]|^4279[0-8]", ICD9 = "^426|^427", ICD10 = "^I4[4-9]")

## Heart failure
get_disease(Disease = "Heart Failure", ICD8 = "^4270|^42710", ICD9 = "^428", ICD10 = "^I50")

## Other heart diseases
get_disease(Disease = "Other heart diseases", ICD8 = "^42799|^428|^429", ICD9 = "^429", ICD10 = "^I5[12]")

## Cerebrovascular disease
get_disease(Disease = "Cerebrovascular disease", ICD = "^43[0-8]|^I6[0-9]")

## Diseases of arteries and arterioles
get_disease(Disease = "Diseases of arteries and arterioles", ICD8 = "^44[0-8]", ICD9 = "^44[0-9]", ICD10 = "^I7[0-9]")

## Diseases of veins and lymphatics
get_disease(Disease = "Diseases of veins and lymphatics", ICD = "^45[1-7]|^I8[0-9]")

## Other disorders of the circulatory system
get_disease(Disease = "Other disorders of the circulatory system", ICD8 = "^458", ICD9 = "^45[8-9]", ICD10 = "^I9[5-9]")











get_disease <- function(Disease = "Overall_CV_Diag",
                        Register = c("SV", "OV"),
                        Position = 2,
                        Years = c(1970, 2025),
                        ICD = NULL,
                        ICD10 = NULL,
                        ICD9 = NULL,
                        ICD8 = NULL) {

  X_list <- list()

  for (REG in Register) {

    # Combined ICD definition
    if (!is.null(ICD)) {

      X_list[[REG]] <- parquet_get_dia(REG = REG, Name = Disease, ICD_string = ICD, position = Position, Year_min = Years[1], Year_max = Years[2] + 1)

    } else {

      # ICD8
      if (!is.null(ICD8) & Years[1] <= 1986 & Years[2] >= 1970) {
        X_list[[paste0(REG, "_ICD8")]] <- parquet_get_dia(REG = REG, Name = Disease, ICD_string = ICD8, position = Position, Year_min = max(Years[1], 1970), Year_max = min(Years[2], 1986) + 1)
      }

      # ICD9
      if (!is.null(ICD9) & Years[1] <= 1996 & Years[2] >= 1987) {
        X_list[[paste0(REG, "_ICD9")]] <- parquet_get_dia(REG = REG, Name = Disease, ICD_string = ICD9, position = Position, Year_min = max(Years[1], 1987), Year_max = min(Years[2], 1996) + 1)
      }

      # ICD10
      if (!is.null(ICD10) & Years[2] >= 1997) {
        X_list[[paste0(REG, "_ICD10")]] <- parquet_get_dia(REG = REG, Name = Disease, ICD_string = ICD10, position = Position, Year_min = max(Years[1], 1997), Year_max = Years[2] + 1)
      }
    }
  }

  # Combine registers and ICD versions
  X <- bind_rows(X_list) %>%
    group_by(LopNr) %>%
    arrange(INDATUM, .by_group = TRUE) %>%
    ungroup() %>%
    select(LopNr, INDATUM)

  # Save final dataset
  X %>% write_parquet(file.path(der, paste0("EVENTS_", Disease, ".parquet")))

  return(X)
}





















count_prior_death <- function(Disease, ICD10) {

  get_disease(Disease = Disease, ICD10 = ICD10) %>%
    inner_join(adsl %>% filter(CV_death_ULORSAK == 0 & !is.na(deathdt)) %>%
                 select(LopNr, deathdt), by = "LopNr") %>%
    mutate(diff = as.numeric(deathdt - INDATUM) / 365.25) %>%
    filter(diff >= 0 & diff <= 5) %>%
    summarise(Disease = Disease,
              n = n_distinct(LopNr))
}


CV_5y_priorDeath <- bind_rows(
  count_prior_death("Rheumatic heart diseases", "^39[0-8]|^I0[0-9]"),
  count_prior_death("Hypertension", "^40[1-5]|^I1[0-5]"),
  count_prior_death("Ischemic Heart Disease", "^41[0-4]|^I2[0-5]"),
  count_prior_death("Diseases of pulmonary circulation", "^41[5-7]|^I2[6-8]"),
  count_prior_death("Pericardial disease", "^420|^423|^I3[0-2]"),
  count_prior_death("Endocarditis/Valvular disease", "^421|^424|^I3[3-9]"),
  count_prior_death("Myocarditis", "^422|^I40|^I41"),
  count_prior_death("Cardiomyopathy", "^425|^I42|^I43"),
  count_prior_death("Arrhythmias", "^426|^427|^I4[4-9]"),
  count_prior_death("Heart Failure", "^428|^I50"),
  count_prior_death("Other heart diseases", "^429|^I51|^I52"),
  count_prior_death("Cerebrovascular disease", "^43[0-8]|^I6[0-9]"),
  count_prior_death("Diseases of arteries and arterioles", "^44[0-9]|^I7[0-9]"),
  count_prior_death("Diseases of veins and lymphatics", "^45[1-7]|^I8[0-9]"),
  count_prior_death("Other disorders of the circulatory system", "^458|^459|^I9[5-9]")
) %>% arrange(desc(n))







event_fmt <- function(n, N) {
  N <- rep_len(N, length(n))
  ifelse(N == 0,
         sprintf("%d/%d", n, N),
         sprintf("%d/%d (%.1f%%)", n, N, 100 * n / N))
}





event_fmt <- function(n, N) {
  ifelse(N == 0,
         sprintf("%d/%d", n, N),
         sprintf("%d/%d (%.1f%%)", n, N, 100 * n / N))
}


T5 <- COD_CV %>%
  mutate(n_prop = event_fmt(n, n_COD_CV)) %>%
  arrange(desc(n)) %>%
  select(COD_CV, n_prop, n)

n_COD_CV <- adsl %>% filter(CV_death_ULORSAK == 1) %>% nrow()


COD_CV_Contributing <- adsl %>%
  select(LopNr) %>%
  inner_join(CV_death_Contributing, by = "LopNr") %>%
  group_by(cause_of_death_spec) %>%
  summarise(n = n_distinct(LopNr), .groups = "drop") %>%
  arrange(desc(n))

n_COD_CV_Contributing <- adsl %>%
  semi_join(CV_death_Contributing, by = "LopNr") %>%
  summarise(N = n_distinct(LopNr)) %>%
  pull(N)

COD_CV_Contributing <- COD_CV_Contributing %>%
  mutate(n_prop = event_fmt(n, n_COD_CV_Contributing))




CV_death_Contributing <- bind_rows(HD, RHD, HT, IHD, pulm_circ, pericardial, valvular, myocarditis, cardiomyopathy, arrythmia, HF, oth_HD, Cerebovascular, arteries, veins, other_circ) %>%
  rename(cause_of_death_spec = cause_of_death) %>%
  distinct(LopNr, cause_of_death_spec) %>%
  arrange(LopNr)

rm(HD, RHD, HT, IHD, pulm_circ, pericardial, valvular, myocarditis, cardiomyopathy, arrythmia, HF, oth_HD, Cerebovascular, arteries, veins, other_circ)

CV_death_Contributing %>% write_parquet("/safe/data/APNC/SCARLET mortality/Data/Derived/CV_death_Contributing.parquet")










## Diseases of the veins and lymphatics
veins <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^45[1-7]|^I8", .)) & !grepl("^45[1-7]|^I8", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "vein_lymph") %>% select(LopNr, cause_of_death) %>% ungroup()


## Other disorders of the circulatory system
other_circ1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^458", .)) & !grepl("^458", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "other_circ") %>% select(LopNr, cause_of_death) %>% ungroup()

other_circ2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^45[8-9]", .)) & !grepl("^45[8-9]", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "other_circ") %>% select(LopNr, cause_of_death) %>% ungroup()

other_circ3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I9[5-9]", .)) & !grepl("^I9[5-9]", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "other_circ") %>% select(LopNr, cause_of_death) %>% ungroup()

other_circ <- bind_rows(other_circ1, other_circ2, other_circ3)
rm(other_circ1, other_circ2, other_circ3)


















## Other heart diseases
oth_HD1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^42799|^428|^429", .)) & !grepl("^42799|^428|^429", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "other_HD") %>% select(LopNr, cause_of_death) %>% ungroup()

oth_HD2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^429", .)) & !grepl("^429", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "other_HD") %>% select(LopNr, cause_of_death) %>% ungroup()

oth_HD3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I51|^I52", .)) & !grepl("^I51|^I52", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "other_HD") %>% select(LopNr, cause_of_death) %>% ungroup()

oth_HD <- bind_rows(oth_HD1, oth_HD2, oth_HD3)
rm(oth_HD1, oth_HD2, oth_HD3)


## Cerebrovascular disease
Cerebovascular <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^43[0-8]|^I6", .)) & !grepl("^43[0-8]|^I6", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "cerebrovascular") %>% select(LopNr, cause_of_death) %>% ungroup()


## Diseases of arteries and arterioles
arteries1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^44[0-8]", .)) & !grepl("^44[0-8]", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "arteries_arterioles") %>% select(LopNr, cause_of_death) %>% ungroup()

arteries2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^44", .)) & !grepl("^44", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "arteries_arterioles") %>% select(LopNr, cause_of_death) %>% ungroup()

arteries3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I7", .)) & !grepl("^I7", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "arteries_arterioles") %>% select(LopNr, cause_of_death) %>% ungroup()

arteries <- bind_rows(arteries1, arteries2, arteries3)
rm(arteries1, arteries2, arteries3)





























## Pericardial disease
pericardial <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^420|^423|^I3[0-2]", .)) & !grepl("^420|^423|^I3[0-2]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "pericardial") %>% select(LopNr, cause_of_death) %>% ungroup()


## Endocarditis/Valvular disease
valvular <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^421|^424|^I3[3-9]", .)) & !grepl("^421|^424|^I3[3-9]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "valvular") %>% select(LopNr, cause_of_death) %>% ungroup()


## Myocarditis
myocarditis <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^422|^I4[01]", .)) & !grepl("^422|^I4[01]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "myocarditis") %>% select(LopNr, cause_of_death) %>% ungroup()


## Cardiomyopathy
cardiomyopathy <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^425|^I4[23]", .)) & !grepl("^425|^I4[23]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "cardiomyopathy") %>% select(LopNr, cause_of_death) %>% ungroup()


## Arrhythmias
arrythmia1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^427[2-8]|^4279[0-8]", .)) & !grepl("^427[2-8]|^4279[0-8]", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "arrythmia") %>% select(LopNr, cause_of_death) %>% ungroup()

arrythmia2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^426|^427", .)) & !grepl("^426|^427", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "arrythmia") %>% select(LopNr, cause_of_death) %>% ungroup()

arrythmia3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I4[4-9]", .)) & !grepl("^I4[4-9]", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "arrythmia") %>% select(LopNr, cause_of_death) %>% ungroup()

arrythmia <- bind_rows(arrythmia1, arrythmia2, arrythmia3)
rm(arrythmia1, arrythmia2, arrythmia3)


## Heart failure
HF1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^4270|^42710", .)) & !grepl("^4270|^42710", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "HF") %>% select(LopNr, cause_of_death) %>% ungroup()

HF2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^428", .)) & !grepl("^428", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "HF") %>% select(LopNr, cause_of_death) %>% ungroup()

HF3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I50", .)) & !grepl("^I50", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "HF") %>% select(LopNr, cause_of_death) %>% ungroup()

HF <- bind_rows(HF1, HF2, HF3)
rm(HF1, HF2, HF3)
















## Ischemic heart disease
IHD <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^41[0-4]|^I2[0-5]", .)) & !grepl("^41[0-4]|^I2[0-5]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "IHD") %>% select(LopNr, cause_of_death) %>% ungroup()


## Diseases of the pulmonary circulation
pulm_circ1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^426|^450", .)) & !grepl("^426|^450", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "pulm_circ") %>% select(LopNr, cause_of_death) %>% ungroup()

pulm_circ2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^41[5-7]", .)) & !grepl("^41[5-7]", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "pulm_circ") %>% select(LopNr, cause_of_death) %>% ungroup()

pulm_circ3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I2[6-8]", .)) & !grepl("^I2[6-8]", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "pulm_circ") %>% select(LopNr, cause_of_death) %>% ungroup()

pulm_circ <- bind_rows(pulm_circ1, pulm_circ2, pulm_circ3)
rm(pulm_circ1, pulm_circ2, pulm_circ3)



pulm_circx <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^426|^450|^41[5-7]|^I2[6-8]", .)) & !grepl("^426|^450|^41[5-7]|^I2[6-8]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "pulm_circ") %>% select(LopNr, cause_of_death) %>% ungroup()























HTx <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^40[0-5]|^I1[0-5]", .)) & !grepl("^40[0-5]|^I1[0-5]", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "ht") %>% select(LopNr, cause_of_death) %>% ungroup()

## Rheumatic heart diseases
RHD <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^39[0-8]|^I0", .)) & !grepl("^39[0-8]|^I0", ULORSAK) & AR >= 1975 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "rheum_heart_disease") %>% select(LopNr, cause_of_death) %>% ungroup()

## Hypertension
HT1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^40[0-4]", .)) & !grepl("^40[0-4]", ULORSAK) & AR >= 1975 & AR <= 1986) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "ht") %>% select(LopNr, cause_of_death) %>% ungroup()

HT2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^40[1-5]", .)) & !grepl("^40[1-5]", ULORSAK) & AR >= 1987 & AR <= 1996) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "ht") %>% select(LopNr, cause_of_death) %>% ungroup()

HT3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I1[0-5]", .)) & !grepl("^I1[0-5]", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% mutate(cause_of_death = "ht") %>% select(LopNr, cause_of_death) %>% ungroup()

HT <- bind_rows(HT1, HT2, HT3)
rm(HT1, HT2, HT3)












HD1 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^39|^40|^41|^42|^43|^44|^45[0-8]", .)) & !grepl("^39|^40|^41|^42|^43|^44|^45[0-8]", ULORSAK) & AR >= 1975 & AR < 1986) %>% group_by(LopNr) %>% slice(1) %>% ungroup()

HD2 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^39|^40|^41|^42|^43|^44|^45", .)) & !grepl("^39|^40|^41|^42|^43|^44|^45", ULORSAK) & AR >= 1987 & AR < 1996) %>% group_by(LopNr) %>% slice(1) %>% ungroup()

HD3 <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^I", .)) & !grepl("^I", ULORSAK) & AR >= 1997 & AR <= 2023) %>% group_by(LopNr) %>% slice(1) %>% ungroup()

HD <- bind_rows(HD1, HD2, HD3)

HD <- d1 %>% filter(if_any(MORSAK1:MORSAK41, ~ grepl("^39|^40|^41|^42|^43|^44|^45|^I", .)) & !grepl("^39|^40|^41|^42|^43|^44|^45|^I", ULORSAK)) %>% group_by(LopNr) %>% slice(1) %>% ungroup()








get_disease(Disease = "Heart disease", ICD10 = "^39|^40|^41|^42|^43|^44|^45|^I")

get_disease(Disease = "Rheumatic heart diseases", ICD10 = "^39[0-8]|^I0[0-9]")

get_disease(Disease = "Hypertension", ICD10 = "^40[1-5]|^I1[0-5]")

get_disease(Disease = "Ischemic Heart Disease", ICD10 = "^41[0-4]|^I2[0-5]")

get_disease(Disease = "Diseases of pulmonary circulation", ICD10 = "^41[5-7]|^I2[6-8]")

get_disease(Disease = "Pericardial disease", ICD10 = "^420|^423|^I3[0-2]")

get_disease(Disease = "Endocarditis/Valvular disease", ICD10 = "^421|^424|^I3[3-9]")

get_disease(Disease = "Myocarditis", ICD10 = "^422|^I40|^I41")

get_disease(Disease = "Cardiomyopathy", ICD10 = "^425|^I42|^I43")

get_disease(Disease = "Arrhythmias", ICD10 = "^426|^427|^I4[4-9]")

get_disease(Disease = "Heart Failure", ICD10 = "^428|^I50")

get_disease(Disease = "Other heart diseases", ICD10 = "^429|^I51|^I52")

get_disease(Disease = "Cerebrovascular disease", ICD10 = "^43[0-8]|^I6[0-9]")

get_disease(Disease = "Diseases of arteries and arterioles", ICD10 = "^44[0-9]|^I7[0-9]")

get_disease(Disease = "Diseases of veins and lymphatics", ICD10 = "^45[1-7]|^I8[0-9]")

get_disease(Disease = "Other disorders of the circulatory system", ICD10 = "^458|^459|^I9[5-9]")



















get_disease <- function(Disease = "Overall_CV_Diag",
                        Register = c("SV", "OV"),
                        Position = 2,
                        YearICD10 = c(2018, 2026),
                        ICD10 = "^I|^Q2[2-3]|^Q243<^Q244",
                        ICD10_excl = NULL) {

  X_list <- list()

  # INPATIENT ICD10
  if ("SV" %in% Register) {
    X_list[["SV"]] <- parquet_get_dia_events(REG="SV", Name = Disease, ICD_string = ICD10, ICD_exclude = ICD10_excl, position = Position, Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  # OUTPATIENT ICD10
  if ("OV" %in% Register) {
    X_list[["OV"]] <- parquet_get_dia_events(REG="OV", Name = Disease, ICD_string = ICD10, ICD_exclude = ICD10_excl, position = Position, Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  # CDR ICD10
  if ("CDR" %in% Register) {
    X_list[["CDR"]] <- parquet_get_dia_events("CDR", Name = Disease, ICD_string = ICD10, position = Position, Year_min = YearICD10[1], Year_max = YearICD10[2])
  }

  # colnames(X_SV)==colnames(X_OV) #kontroll
  # Combine registers and keep first diagnosis
  X <- bind_rows(X_list) %>%
    group_by(LopNr) %>%
    arrange(INDATUM, .by_group = TRUE) %>%
    slice(1) %>%
    ungroup() %>%
    select(LopNr, INDATUM, Diagnose,UTDATUM)

  # Add disease-specific variables
  X[, paste0("INDATUM_", Disease)] <- X$INDATUM
  X[, paste0("UTDATUM_", Disease)] <- X$UTDATUM
  X[, Disease] <- 1

  # Save only final dataset
  X %>%write_parquet(file.path(der,paste0("FirstTimeOutcome_",Disease, ".parquet")))

}





































set.seed(123)

split_adtte <- split(adtte, adtte$LopNr)
ids <- names(split_adtte)

ARR_boot <- replicate(5000, {

  sampled_ids <- sample(ids, length(ids), replace = TRUE)
  boot_data <- bind_rows(split_adtte[sampled_ids])

  tryCatch(
    calculate_ARR(data = boot_data,
                  event = "MACE",
                  tde = "Hypertension",
                  adj = TRUE) %>%
      filter(group == "Cases") %>%
      pull(ARR) %>%
      as.numeric(),
    error = function(e) NA_real_
  )
})

# 95% percentile confidence interval
CI <- quantile(ARR_boot, c(0.025, 0.975), na.rm = TRUE)

CI7 <- data.frame(
  lower = unname(CI[1]),
  upper = unname(CI[2])
)









calculate_ARR <- function(data, event, tde, adj = FALSE) {

  cases    <- filter(data, group == "cases")
  controls <- filter(data, group == "controls")

  # Select adjustment variables
  covs_cases    <- if (adj) adjustments[[event]][["cases"]] else NULL
  covs_controls <- if (adj) adjustments[[event]][["controls"]] else NULL

  # Create model formulas
  formula_cases    <- reformulate(c(tde, covs_cases), response = event)
  formula_controls <- reformulate(c(tde, covs_controls), response = event)
  formula_overall  <- reformulate("group", response = event)

  # Poisson regression
  fit_cases    <- glm(formula_cases,    offset = log(person_time), family = poisson(link = "log"), data = cases)
  fit_controls <- glm(formula_controls, offset = log(person_time), family = poisson(link = "log"), data = controls)
  fit_overall  <- glm(formula_overall,  offset = log(person_time), family = poisson(link = "log"), data = data)

  # Rate ratios
  RR_cases     <- exp(coef(fit_cases)[tde])
  RR_controls  <- exp(coef(fit_controls)[tde])
  RR_survivors <- exp(coef(fit_overall)["groupcases"])

  # 95% confidence intervals
  CI_cases    <- exp(confint.default(fit_cases)[tde, ])
  CI_controls <- exp(confint.default(fit_controls)[tde, ])

  # Proportion of events among exposed
  pd_cases    <- mean(cases[[tde]][cases[[event]] == 1], na.rm = TRUE)
  pd_controls <- mean(controls[[tde]][controls[[event]] == 1], na.rm = TRUE)

  # Population attributable fractions
  PAF_cases    <- as.numeric(pd_cases * ((RR_cases - 1) / RR_cases))
  PAF_controls <- as.numeric(pd_controls * ((RR_controls - 1) / RR_controls))

  # Attributable relative rate
  ARR <- as.numeric(PAF_cases * RR_survivors)

  # Return results
  tibble(
    event = event,
    tde   = tde,
    group = c("Cases", "Controls"),
    RR    = c(sprintf("%.2f (%.2f-%.2f)", RR_cases, CI_cases[1], CI_cases[2]),
              sprintf("%.2f (%.2f-%.2f)", RR_controls, CI_controls[1], CI_controls[2])),
    pd    = round(c(pd_cases, pd_controls) * 100, 2),
    PAF   = round(c(PAF_cases, PAF_controls) * 100, 2),
    ARR   = c(sprintf("%.2f", ARR * 100), "")
  )
}















library(dplyr)

adjustments <- list(
  MACE = list(
    cases = c("sex", "risk_group", "age_baseline", "radiation_to_brain"),
    controls = c("sex", "age_baseline")
  ),
  HF = list(
    cases = c("sex", "risk_group", "age_baseline", "radiation_to_brain"),
    controls = c("sex", "age_baseline")
  )
)

calculate_ARR <- function(data, outcome = NULL, adj = FALSE) {

  cases <- filter(data, group == "cases")
  controls <- filter(data, group == "controls")

  # Select adjustment variables
  covs_cases <- if (adj) adjustments[[outcome]][["cases"]] else NULL
  covs_controls <- if (adj) adjustments[[outcome]][["controls"]] else NULL

  # Create model formulas
  formula_cases <- reformulate(
    c("tde", covs_cases), response = "event"
  )

  formula_controls <- reformulate(
    c("tde", covs_controls), response = "event"
  )

  # Poisson regression
  fit_cases <- glm(
    formula_cases,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = cases
  )

  fit_controls <- glm(
    formula_controls,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = controls
  )

  fit_overall <- glm(
    event ~ group,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = data
  )

  # Rate ratios
  RR_cases <- exp(coef(fit_cases)["tde"])
  RR_controls <- exp(coef(fit_controls)["tde"])
  RR_survivors <- exp(coef(fit_overall)["groupcases"])

  # Proportion of events among exposed
  pd_cases <- mean(cases$tde[cases$event == 1], na.rm = TRUE)
  pd_controls <- mean(controls$tde[controls$event == 1], na.rm = TRUE)

  # Population attributable fractions
  PAF_cases <- as.numeric(pd_cases * ((RR_cases - 1) / RR_cases))
  PAF_controls <- as.numeric(pd_controls * ((RR_controls - 1) / RR_controls))

  # Attributable relative rate
  ARR <- as.numeric(PAF_cases * RR_survivors)

  # Return results
  c(
    ARR = ARR,
    PAF_cases = PAF_cases,
    PAF_controls = PAF_controls
  )
}































calculate_ARR <- function(data, adj = NULL) {

  cases <- filter(data, group == "cases")
  controls <- filter(data, group == "controls")

  # Select adjustment variables
  covs_cases <- if (is.null(adj)) NULL else adj[["cases"]]
  covs_controls <- if (is.null(adj)) NULL else adj[["controls"]]

  # Create model formulas
  formula_cases <- reformulate(
    c("tde", covs_cases), response = "event"
  )

  formula_controls <- reformulate(
    c("tde", covs_controls), response = "event"
  )

  # Poisson regression
  fit_cases <- glm(
    formula_cases,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = cases
  )

  fit_controls <- glm(
    formula_controls,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = controls
  )

  fit_overall <- glm(
    event ~ group,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = data
  )

  # Rate ratios
  RR_cases <- exp(coef(fit_cases)["tde"])
  RR_controls <- exp(coef(fit_controls)["tde"])
  RR_survivors <- exp(coef(fit_overall)["groupcases"])

  # Proportion of events among exposed
  pd_cases <- mean(cases$tde[cases$event == 1], na.rm = TRUE)
  pd_controls <- mean(controls$tde[controls$event == 1], na.rm = TRUE)

  # Population attributable fractions
  PAF_cases <- as.numeric(pd_cases * (RR_cases - 1) / RR_cases)
  PAF_controls <- as.numeric(pd_controls * (RR_controls - 1) / RR_controls)

  # Attributable relative rate
  ARR <- as.numeric(PAF_cases * RR_survivors)

  c(
    ARR = ARR,
    PAF_cases = PAF_cases,
    PAF_controls = PAF_controls
  )
}

















































calculate_ARR <- function(data, outcome = NULL, adj = NULL) {

  cases <- filter(data, group == "cases")
  controls <- filter(data, group == "controls")

  # Select adjustment variables for outcome and group
  covs_cases <- if (is.null(adj)) NULL else adj[[outcome]][["cases"]]
  covs_controls <- if (is.null(adj)) NULL else adj[[outcome]][["controls"]]

  # Create model formulas
  formula_cases <- reformulate(
    c("tde", covs_cases), response = "event"
  )

  formula_controls <- reformulate(
    c("tde", covs_controls), response = "event"
  )

  # Poisson regression
  fit_cases <- glm(
    formula_cases,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = cases
  )

  fit_controls <- glm(
    formula_controls,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = controls
  )

  fit_overall <- glm(
    event ~ group,
    offset = log(person_time),
    family = poisson(link = "log"),
    data = data
  )

  # Rate ratios
  RR_cases <- exp(coef(fit_cases)["tde"])
  RR_controls <- exp(coef(fit_controls)["tde"])
  RR_survivors <- exp(coef(fit_overall)["groupcases"])

  # Proportion of events among exposed
  pd_cases <- mean(cases$tde[cases$event == 1], na.rm = TRUE)
  pd_controls <- mean(controls$tde[controls$event == 1], na.rm = TRUE)

  # Population attributable fractions
  PAF_cases <- as.numeric(pd_cases * (RR_cases - 1) / RR_cases)
  PAF_controls <- as.numeric(pd_controls * (RR_controls - 1) / RR_controls)

  # Attributable relative rate
  ARR <- as.numeric(PAF_cases * RR_survivors)

  c(
    ARR = ARR,
    PAF_cases = PAF_cases,
    PAF_controls = PAF_controls
  )
}




geom_text(
  data = events %>% filter(LopNr %in% ids, event == "deathdt"),
  aes(x = date, colour = event),
  label = "\u2620",
  family = "Segoe UI Symbol",
  size = 6,
  show.legend = FALSE
) +



Konstantinos Konstantinou, Konstantinos.konstantinou@apnc.se, +46 76 400 200 9






Continuous variables were summarised using mean, standard deviation (SD), median and range, and categorical variables using frequencies and percentages.

Time-to-event outcomes were summarised using the number of events, median follow-up time (with first and third quartiles), and incidence rates per 100 person-years with corresponding 95% confidence intervals (CIs) calculated using exact Poisson limits.

Where a sufficient number of events was available, unadjusted and adjusted Cox proportional hazards regression models were fitted to estimate hazard ratios (HRs) and corresponding 95% CIs. The proportional hazards assumption was assessed by including an interaction term between treatment group and the logarithm of follow-up time.

Cumulative incidence functions were estimated and presented graphically, accounting for death as a competing event.

Data analyses were conducted using R (v.4.3.3; R Core Team, 2024) with packages: cmprsk (v.2.2.11), and survival (v.3.5.8). Exploratory analyses were evaluated at a significance level of 0.05.






library(dplyr)
library(cmprsk)
library(ggplot2)
library(patchwork)
library(scales)

# ---- Load data --------------------------------------------------------------

load(file.path(res, "adsl.RData"))

FAS <- adsl %>%
  filter(excl == 0) %>%
  mutate(
    Major_bleedingcomprisk = case_when(
      Major_bleeding == 1 & INDATUM_Major_bleeding <= cens ~ 1L,
      !is.na(deathdt) & deathdt <= cens ~ 2L,
      TRUE ~ 0L
    ),
    Major_bleedingcompriskmonths = Major_bleedingmonths
  )

# ---- Prepare data -----------------------------------------------------------

df <- FAS %>%
  mutate(
    grp = factor(treatment, levels = c("LMWH", "DOAC")),
    time = Major_bleedingcompriskmonths,
    status = Major_bleedingcomprisk
  ) %>%
  filter(
    !is.na(time),
    !is.na(status),
    !is.na(grp)
  )

grp_colours <- c(
  LMWH = "#5c6bc3",
  DOAC = "#930a21"
)

fontname <- "Arial"

ticks <- c(0:6, 12:15)

# ---- Cumulative incidence ---------------------------------------------------

cif_curve <- function(d) {

  fit <- cuminc(
    ftime = d$time,
    fstatus = d$status,
    cencode = 0
  )

  est <- fit[["1 1"]]

  if (is.null(est)) {
    return(data.frame(
      time = c(0, max(d$time)),
      cif = c(0, 0)
    ))
  }

  data.frame(
    time = est$time,
    cif = est$est
  )
}

cif <- df %>%
  group_by(grp) %>%
  group_modify(~ cif_curve(.x)) %>%
  ungroup()

# ---- Number at risk ---------------------------------------------------------

risk <- do.call(
  rbind,
  lapply(
    split(df, df$grp, drop = TRUE),
    function(d) {
      data.frame(
        grp = d$grp[1],
        time = ticks,
        n = sapply(ticks, function(t) sum(d$time >= t))
      )
    }
  )
)

# ---- Compress x-axis between months 6 and 12 --------------------------------

compress_time <- function(x) {
  case_when(
    x <= 6  ~ x,
    x >= 12 ~ x - 5.5,
    TRUE    ~ 6 + (x - 6) / 12
  )
}

cif <- cif %>%
  mutate(time_plot = compress_time(time))

risk <- risk %>%
  mutate(time_plot = compress_time(time))

# ---- Plot theme -------------------------------------------------------------

theme_fig <- theme_bw(
  base_size = 11,
  base_family = fontname
) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.text = element_text(colour = "black"),
    legend.title = element_blank(),
    plot.title = element_text(face = "bold")
  )

# ---- CIF plot ---------------------------------------------------------------

p <- ggplot(
  cif,
  aes(x = time_plot, y = cif, colour = grp)
) +

  geom_step(linewidth = 0.8) +

  # Manually draw the horizontal x-axis
  annotate(
    "segment",
    x = c(0, 6.5),
    xend = c(6, compress_time(15)),
    y = -0.003,
    yend = -0.003,
    colour = "black",
    linewidth = 0.5
  ) +

  # Two diagonal lines indicating the axis break
  annotate(
    "segment",
    x = c(6.05, 6.30),
    xend = c(6.20, 6.45),
    y = -0.0045,
    yend = -0.0015,
    colour = "black",
    linewidth = 0.6
  ) +

  scale_x_continuous(
    breaks = compress_time(ticks),
    labels = ticks,
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    breaks = seq(0, 0.10, by = 0.02),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +

  coord_cartesian(
    xlim = c(0, compress_time(15)),
    ylim = c(-0.003, 0.10),
    clip = "off"
  ) +

  scale_colour_manual(
    values = grp_colours,
    drop = FALSE
  ) +

  labs(
    x = "Months",
    y = "Cumulative incidence of major bleeding"
  ) +

  theme_fig +

  theme(
    axis.line.x = element_blank(),
    axis.line.y = element_line(
      colour = "black",
      linewidth = 0.5
    ),
    axis.ticks = element_line(colour = "black"),

    legend.position = c(0.15, 0.90),
    legend.background = element_rect(
      fill = "white",
      colour = "black",
      linewidth = 0.4
    ),

    plot.margin = margin(
      t = 5.5,
      r = 15,
      b = 5.5,
      l = 30
    )
  )

# ---- Number-at-risk table ---------------------------------------------------

risk_plot <- ggplot(
  risk,
  aes(
    x = time_plot,
    y = factor(grp, levels = rev(levels(df$grp))),
    label = n
  )
) +

  geom_text(
    size = 3.5,
    family = fontname,
    colour = "black"
  ) +

  scale_x_continuous(
    breaks = compress_time(ticks),
    labels = ticks,
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_discrete(
    expand = expansion(add = c(0.1, 0.1))
  ) +

  coord_cartesian(
    xlim = c(0, compress_time(15)),
    clip = "off"
  ) +

  labs(
    x = NULL,
    y = NULL,
    title = "Number at risk"
  ) +

  theme_fig +

  theme(
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),

    axis.text.y = element_text(
      colour = "black",
      size = 10,
      margin = margin(r = 10)
    ),

    plot.title = element_text(
      size = 10,
      face = "bold",
      hjust = 0,
      margin = margin(l = -40, b = 5)
    ),

    plot.title.position = "plot",

    plot.margin = margin(
      t = 0,
      r = 15,
      b = 5,
      l = 30
    )
  )

# ---- Combine plots ----------------------------------------------------------

p_final <- p / risk_plot +
  plot_layout(heights = c(5, 0.35))

print(p_final)

# ---- Gray's test ------------------------------------------------------------

cif_test <- cuminc(
  ftime = df$time,
  fstatus = df$status,
  group = df$grp,
  cencode = 0
)

cif_test$Tests

# ---- CIF estimates (%) ------------------------------------------------------

timepoints(
  cif_test,
  times = ticks
)$est * 100

# ---- Save figure ------------------------------------------------------------

ggsave(
  file.path(res, "CIF_Major_bleeding.png"),
  p_final,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)































p <- ggplot(
  cif,
  aes(x = time, y = cif, colour = grp)
) +
  geom_step(linewidth = 0.8) +
  scale_x_continuous(
    limits = c(0, 15),
    breaks = c(0:6, 12:15),
    expand = expansion(mult = c(0.01, 0.02)),
    oob = scales::oob_keep
  ) +
  scale_y_continuous(
    limits = c(0, 0.10),
    breaks = seq(0, 0.10, by = 0.02),
    labels = scales::label_percent(accuracy = 1),
    oob = scales::oob_keep
  ) +
  scale_x_break(
    c(6, 12),
    scales = "fixed",
    space = 0.15
  ) +
  scale_colour_manual(values = grp_colours) +
  labs(
    x = "Months",
    y = "Cumulative incidence of major bleeding"
  ) +
  theme_fig +
  theme(
    legend.position = "none",
    axis.text.x.top = element_blank(),
    axis.ticks.x.top = element_blank(),
    plot.margin = margin(5.5, 5.5, 5.5, 30)
  )

print(p)




install.packages("ggbreak")
library(ggbreak)


ticks <- c(0:6, 12:15)

p <- p +
  scale_x_break(
    c(6, 12),
    scales = "fixed",
    space = 0.15
  )

risk_plot <- risk_plot +
  scale_x_break(
    c(6, 12),
    scales = "fixed",
    space = 0.15
  )




# ---- Number-at-risk table ---------------------------------------------------

risk_plot <- ggplot(
  risk,
  aes(
    x = time,
    y = factor(grp, levels = rev(levels(df$grp))),
    label = n
  )
) +
  geom_text(
    size = 3.5,
    family = fontname,
    colour = "black"
  ) +
  scale_x_continuous(
    breaks = ticks,
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  scale_y_discrete(
    expand = expansion(add = c(0.15, 0.15))
  ) +
  coord_cartesian(
    xlim = c(0, 4),
    clip = "off"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "Number at risk"
  ) +
  theme_fig +
  theme(
    panel.border = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(
      colour = "black",
      size = 10
    ),
    plot.title = element_text(
      size = 10,
      face = "bold",
      hjust = 0,
      margin = margin(b = 2)
    ),
    plot.title.position = "plot",
    plot.margin = margin(t = 0, r = 5.5, b = 0, l = 5.5)
  )

# ---- Combine plots ----------------------------------------------------------

p <- p / risk_plot +
  plot_layout(heights = c(5, 0.6)) &
  theme(legend.position = "none")

print(p)


























library(dplyr)
library(cmprsk)
library(ggplot2)
library(patchwork)
library(scales)

# ---- Load data --------------------------------------------------------------

load(file.path(res, "adsl.RData"))

FAS <- adsl %>%
  filter(excl == 0) %>%
  mutate(
    Major_bleedingcomprisk = case_when(
      Major_bleeding == 1 & INDATUM_Major_bleeding <= cens ~ 1L,
      !is.na(deathdt) & deathdt <= cens ~ 2L,
      TRUE ~ 0L
    ),
    Major_bleedingcompriskmonths = Major_bleedingmonths
  )

# ---- Prepare data -----------------------------------------------------------

df <- FAS %>%
  mutate(
    grp = factor(treatment, levels = c("LMWH", "DOAC")),
    time = Major_bleedingcompriskmonths,
    status = Major_bleedingcomprisk
  ) %>%
  filter(
    !is.na(time),
    !is.na(status),
    !is.na(grp)
  )

grp_colours <- c(
  LMWH = "#5c6bc3",
  DOAC = "#930a21"
)

fontname <- "Arial"

ticks <- 0:4

# ---- Cumulative incidence ---------------------------------------------------

cif_curve <- function(d) {

  fit <- cuminc(
    ftime = d$time,
    fstatus = d$status,
    cencode = 0
  )

  est <- fit[["1 1"]]

  if (is.null(est)) {
    return(
      data.frame(
        time = c(0, max(d$time)),
        cif = c(0, 0)
      )
    )
  }

  data.frame(
    time = est$time,
    cif = est$est
  )
}

cif <- df %>%
  group_by(grp) %>%
  group_modify(~ cif_curve(.x)) %>%
  ungroup()

# ---- Number at risk ---------------------------------------------------------

risk <- do.call(
  rbind,
  lapply(
    split(df, df$grp, drop = TRUE),
    function(d) {
      data.frame(
        grp = d$grp[1],
        time = ticks,
        n = sapply(ticks, function(t) sum(d$time >= t))
      )
    }
  )
)

# ---- Plot theme -------------------------------------------------------------

theme_fig <- theme_bw(
  base_size = 11,
  base_family = fontname
) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      face = "bold",
      hjust = 0.5,
      size = 12
    ),
    plot.caption = element_text(hjust = 0, size = 8),
    strip.background = element_rect(fill = "grey90"),
    legend.position = "bottom",
    legend.title = element_blank(),
    axis.text = element_text(colour = "black")
  )

# ---- CIF plot ---------------------------------------------------------------

p <- ggplot(
  cif,
  aes(x = time, y = cif, colour = grp)
) +
  geom_step(linewidth = 0.8) +
  scale_x_continuous(
    breaks = ticks,
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  scale_y_continuous(
    breaks = seq(0, 0.10, by = 0.02),
    labels = label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(
    xlim = c(0, 4),
    ylim = c(0, 0.10)
  ) +
  scale_colour_manual(
    values = grp_colours,
    drop = FALSE
  ) +
  labs(
    x = "Months",
    y = "Cumulative incidence of major bleeding"
  ) +
  theme_fig +
  theme(
    legend.position = "none"
  )

# ---- Number-at-risk table ---------------------------------------------------

risk_plot <- ggplot(
  risk,
  aes(
    x = time,
    y = factor(grp, levels = rev(levels(df$grp))),
    label = n,
    colour = grp
  )
) +
  geom_text(
    size = 3,
    family = fontname
  ) +
  scale_x_continuous(
    breaks = ticks,
    expand = expansion(mult = c(0.01, 0.02))
  ) +
  coord_cartesian(
    xlim = c(0, 4),
    clip = "off"
  ) +
  scale_colour_manual(
    values = grp_colours,
    guide = "none"
  ) +
  labs(
    x = NULL,
    y = NULL,
    subtitle = "Number at risk"
  ) +
  theme_fig +
  theme(
    panel.border = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    plot.subtitle = element_text(
      size = 9,
      face = "bold"
    )
  )

# ---- Combine plots ----------------------------------------------------------

p <- p / risk_plot +
  plot_layout(heights = c(5, 1)) &
  theme(legend.position = "none")

print(p)

# ---- Gray's test ------------------------------------------------------------

cif_test <- cuminc(
  ftime = df$time,
  fstatus = df$status,
  group = df$grp,
  cencode = 0
)

cif_test$Tests

# P-value for major bleeding
cif_test$Tests["1", "pv"]

# ---- CIF estimates at 1, 2, 3 and 4 months -----------------------------------

timepoints(
  cif_test,
  times = 1:4
)$est * 100

# ---- Display number at risk -------------------------------------------------

risk

# ---- Save figure ------------------------------------------------------------

ggsave(
  file.path(res, "CIF_Major_bleeding.png"),
  p,
  width = 8,
  height = 6,
  units = "in",
  dpi = 300,
  bg = "white"
)




library(dplyr)
library(cmprsk)

load(file.path(res, "adsl.RData"))

FAS <- adsl %>%
  filter(excl == 0) %>%
  mutate(
    Major_bleedingcomprisk = case_when(
      Major_bleeding == 1 & INDATUM_Major_bleeding <= cens ~ 1L,
      !is.na(deathdt) & deathdt <= cens ~ 2L,
      TRUE ~ 0L
    ),
    Major_bleedingcompriskmonths = Major_bleedingmonths,
    treatment = factor(treatment, levels = c("LMWH", "DOAC"))
  )

# Estimate cumulative incidence
cif <- cuminc(
  ftime = FAS$Major_bleedingcompriskmonths,
  fstatus = FAS$Major_bleedingcomprisk,
  group = FAS$treatment,
  cencode = 0
)

# Extract major bleeding curves
cif_bleeding <- cif[grep(" 1$", names(cif))]

# Colours
cols <- c("#5c6bc3", "#930a21")

# Time points for number at risk
times <- 0:4

# Calculate number at risk
at_risk <- FAS %>%
  group_by(treatment) %>%
  summarise(
    across(
      Major_bleedingcompriskmonths,
      list(
        m0 = ~sum(.x >= 0, na.rm = TRUE),
        m1 = ~sum(.x >= 1, na.rm = TRUE),
        m2 = ~sum(.x >= 2, na.rm = TRUE),
        m3 = ~sum(.x >= 3, na.rm = TRUE),
        m4 = ~sum(.x >= 4, na.rm = TRUE)
      ),
      .names = "{.fn}"
    ),
    .groups = "drop"
  )

# Plot
par(mar = c(8, 4.5, 2, 1))

plot(
  cif_bleeding,
  xlim = c(0, 4),
  ylim = c(0, 0.10),
  xlab = "",
  ylab = "Cumulative incidence of major bleeding",
  col = cols,
  lty = 1,
  lwd = 2,
  xaxt = "n",
  yaxt = "n",
  xaxs = "i",
  yaxs = "i",
  curvlab = c("LMWH", "DOAC"),
  bty = "l"
)

# Axes
axis(1, at = times)

axis(
  2,
  at = seq(0, 0.10, 0.02),
  labels = paste0(seq(0, 10, 2), "%"),
  las = 1
)

mtext("Months", side = 1, line = 2)

# Number at risk
mtext(
  "Number at risk",
  side = 1, line = 3.5,
  adj = 0, font = 2
)

for (i in seq_len(nrow(at_risk))) {

  mtext(
    as.character(at_risk$treatment[i]),
    side = 1,
    line = 3.5 + i,
    at = -0.25,
    adj = 1,
    col = cols[i],
    cex = 0.85
  )

  mtext(
    as.character(unlist(at_risk[i, -1])),
    side = 1,
    line = 3.5 + i,
    at = times,
    col = cols[i],
    cex = 0.85
  )
}

# Display number at risk
at_risk

# Gray's test
cif$Tests

# P-value for major bleeding
cif$Tests["1", "pv"]

# Cumulative incidence (%) at 1, 2, 3 and 4 months
timepoints(cif_bleeding, times = 1:4)$est * 100


















prophylactic_prior_VTE <-
  LMWH %>%
  mutate(treatment = "LMWH") %>%
  select(LopNr, treatment, EDATUM, prophylactic) %>%
  inner_join(
    FAS %>%
      filter(VTE == 1) %>%
      select(LopNr, INDATUM_VTE, baseline, VTE, cens),
    by = "LopNr"
  ) %>%
  filter(
    EDATUM > baseline,
    prophylactic == 1,
    EDATUM < INDATUM_VTE
  )



prophylactic_prior_Atrial_fibrillation <-
  LMWH %>%
  mutate(treatment = "LMWH") %>%
  select(LopNr, treatment, EDATUM, prophylactic) %>%
  inner_join(
    FAS %>%
      filter(Atrial_fibrillation == 1) %>%
      select(LopNr, INDATUM_Atrial_fibrillation,
             baseline, Atrial_fibrillation, cens),
    by = "LopNr"
  ) %>%
  filter(
    EDATUM > baseline,
    prophylactic == 1,
    EDATUM < INDATUM_Atrial_fibrillation
  )

prophylactic_prior_death <-
  LMWH %>%
  mutate(treatment = "LMWH") %>%
  select(LopNr, treatment, EDATUM, prophylactic) %>%
  inner_join(
    FAS %>%
      filter(death == 1) %>%
      select(LopNr, deathdt, baseline, death, cens),
    by = "LopNr"
  ) %>%
  filter(
    EDATUM > baseline,
    prophylactic == 1,
    EDATUM < deathdt
  )

















prophylactic_prior <-
  DOAC %>%
  mutate(treatment = "DOAC") %>%
  select(LopNr, treatment, EDATUM, prophylactic) %>%
  inner_join(
    FAS %>%
      filter(Major_bleeding == 1) %>%
      select(LopNr, INDATUM_Major_bleeding),
    by = "LopNr"
  ) %>%
  filter(
    prophylactic == 1,
    EDATUM < INDATUM_Major_bleeding
  )







library(dplyr)
library(lubridate)

prophylactic_prior <- bind_rows(
  DOAC %>% mutate(treatment = "DOAC"),
  LMWH %>% mutate(treatment = "LMWH")
) %>%
  select(LopNr, treatment, EDATUM, prophylactic) %>%
  inner_join(
    FAS %>% select(LopNr, treatment, baseline),
    by = c("LopNr", "treatment")
  ) %>%
  filter(
    prophylactic == 1,
    EDATUM >= baseline %m-% months(3),
    EDATUM < baseline
  ) %>%
  distinct(LopNr, treatment) %>%
  mutate(prophylactic_prior = 1L)

FAS_dosage <- FAS %>%
  left_join(
    prophylactic_prior,
    by = c("LopNr", "treatment")
  ) %>%
  mutate(
    prophylactic_prior = coalesce(prophylactic_prior, 0L)
  )

dosage_summary <- FAS_dosage %>%
  group_by(treatment) %>%
  summarise(
    N = n(),

    Prophylactic_prior = event_fmt(
      sum(prophylactic_prior == 1), N
    ),

    No_prophylactic_prior = event_fmt(
      sum(prophylactic_prior == 0), N
    ),

    .groups = "drop"
  )

dosage_summary







switch_dat <- FAS %>%
  filter(cens == switch, cens2 > cens) %>%
  mutate(
    subsequent_death = as.integer(
      !is.na(deathdt) &
        deathdt > cens & deathdt <= cens2
    ),

    subsequent_bleeding = as.integer(
      !is.na(INDATUM_Major_bleeding) &
        INDATUM_Major_bleeding > cens &
        INDATUM_Major_bleeding <= cens2
    ),

    subsequent_VTE = as.integer(
      !is.na(INDATUM_VTE) &
        INDATUM_VTE > cens &
        INDATUM_VTE <= cens2
    ),

    subsequent_arterial_thrombosis = as.integer(
      !is.na(INDATUM_Arterial_thrombosis) &
        INDATUM_Arterial_thrombosis > cens &
        INDATUM_Arterial_thrombosis <= cens2
    )
  )

switch_summary <- switch_dat %>%
  group_by(treatment) %>%
  summarise(
    N = n(),

    Death = event_fmt(sum(subsequent_death), N),

    Bleeding = event_fmt(sum(subsequent_bleeding), N),

    VTE = event_fmt(sum(subsequent_VTE), N),

    Arterial_thrombosis = event_fmt(
      sum(subsequent_arterial_thrombosis), N
    ),

    .groups = "drop"
  )

switch_summary








treatment_periods_AC <- function(data) {

  data %>%
    filter(!is.na(EDATUM), !is.na(days_supply), days_supply > 0) %>%
    mutate(prophylactic = coalesce(prophylactic, 0)) %>%
    arrange(LopNr, EDATUM) %>%
    group_by(LopNr) %>%
    mutate(
      previous_end = as.Date(lag(cummax(as.numeric(supply_end))), origin = "1970-01-01"),
      new_episode = if_else(
        is.na(previous_end) | EDATUM > previous_end + 35,
        1L, 0L
      ),
      episode = cumsum(new_episode)
    ) %>%
    group_by(LopNr, episode) %>%
    filter(cummax(prophylactic == 0) == 1) %>%
    mutate(
      START_AC = min(EDATUM),
      END_AC = max(supply_end)
    ) %>%
    ungroup()
}








# Add switching date
Pop <- Pop %>%
  left_join(
    Pop %>%
      select(LopNr, baseline, treatment) %>%
      inner_join(AC %>% select(LopNr, EDATUM_AC, treatment_AC = treatment, START_AC2 = START_AC, END_AC2 = END_AC, ATC, styrknum), by = "LopNr") %>%
      filter(EDATUM_AC > baseline, treatment_AC != treatment) %>%
      filter(!(ATC == "B01AB04" & styrknum == 5000) | is.na(ATC) | is.na(styrknum)) %>%
      group_by(LopNr) %>%
      slice_min(EDATUM_AC, n=1, with_ties=FALSE) %>%
      ungroup() %>%
      transmute(LopNr, switch=EDATUM_AC, START_AC2, END_AC2),
    by = "LopNr"
  )





check_switchback <- Pop %>%
  filter(!is.na(switch)) %>%
  select(LopNr, treatment, switch, START_AC2, END_AC2) %>%
  inner_join(
    AC %>% select(LopNr, EDATUM_AC, treatment_AC = treatment),
    by = "LopNr"
  ) %>%
  filter(EDATUM_AC > switch, treatment_AC == treatment) %>%
  arrange(LopNr, EDATUM_AC)





switch_dat <- adsl6 %>%
  filter(cens == switch, cens2 > cens) %>%
  mutate(
    subsequent_death = as.integer(
      !is.na(deathdt) & deathdt > cens & deathdt <= cens2
    ),

    subsequent_bleeding = as.integer(
      !is.na(Major_bleeding_date) &
        Major_bleeding_date > cens &
        Major_bleeding_date <= cens2
    )
  )
switch_summary <- switch_dat %>%
  group_by(group) %>%
  summarise(
    N = n(),

    Death_n = sum(subsequent_death),
    Death_pct = 100 * Death_n / N,

    Bleeding_n = sum(subsequent_bleeding),
    Bleeding_pct = 100 * Bleeding_n / N,

    .groups = "drop"
  )



library(survival)
library(emmeans)
library(dplyr)

# Age group
fit_age <- coxph(
  Surv(deathmths, death) ~ treatment * age_group_factor,
  data = FAS
)

# Sex
fit_sex <- coxph(
  Surv(deathmths, death) ~ treatment * sex,
  data = FAS
)

# ATC TKI
fit_TKI <- coxph(
  Surv(deathmths, death) ~ treatment * ATC_TKI,
  data = FAS
)

# Acute lymphoblastic leukemia
fit_ALL <- coxph(
  Surv(deathmths, death) ~ treatment * bl_ALL,
  data = FAS
)

# Breast cancer
fit_Breast <- coxph(
  Surv(deathmths, death) ~ treatment * bl_Breast_cancer,
  data = FAS
)

# Chronic myeloid leukemia
fit_CML <- coxph(
  Surv(deathmths, death) ~ treatment * bl_CML,
  data = FAS
)

# Gastrointestinal stromal tumor
fit_GIST <- coxph(
  Surv(deathmths, death) ~ treatment * bl_GIST,
  data = FAS
)

# Kidney cancer
fit_Kidney <- coxph(
  Surv(deathmths, death) ~ treatment * bl_Kidney_cancer,
  data = FAS
)

# Lung cancer
fit_Lung <- coxph(
  Surv(deathmths, death) ~ treatment * bl_Lung_cancer,
  data = FAS
)

# Pancreatic neuroendocrine tumor
fit_pNET <- coxph(
  Surv(deathmths, death) ~ treatment * bl_pNET,
  data = FAS
)

# Thyroid cancer
fit_Thyroid <- coxph(
  Surv(deathmths, death) ~ treatment * bl_Thyroid_cancer,
  data = FAS
)












































library(survival)

# Major bleeding ----------------------------------------------------------

cox_bleeding <- coxph(
  Surv(Major_bleedingmths, Major_bleeding) ~ treatment,
  data = FAS
)

cox_bleeding_adj <- coxph(
  Surv(Major_bleedingmths, Major_bleeding) ~ treatment + age + sex,
  data = FAS
)

summary(cox_bleeding)
summary(cox_bleeding_adj)


# Death -------------------------------------------------------------------

cox_death <- coxph(
  Surv(deathmths, death) ~ treatment,
  data = FAS
)

cox_death_adj <- coxph(
  Surv(deathmths, death) ~ treatment + age + sex,
  data = FAS
)

summary(cox_death)
summary(cox_death_adj)


# VTE ---------------------------------------------------------------------

cox_VTE <- coxph(
  Surv(VTEmths, VTE) ~ treatment,
  data = FAS
)

cox_VTE_adj <- coxph(
  Surv(VTEmths, VTE) ~ treatment + age + sex,
  data = FAS
)

summary(cox_VTE)
summary(cox_VTE_adj)


# Arterial thrombosis -----------------------------------------------------

cox_arterial <- coxph(
  Surv(Arterial_thrombosismths, Arterial_thrombosis) ~ treatment,
  data = FAS
)

cox_arterial_adj <- coxph(
  Surv(Arterial_thrombosismths, Arterial_thrombosis) ~ treatment + age + sex,
  data = FAS
)

summary(cox_arterial)
summary(cox_arterial_adj)






look <- adsl %>%
  select(LopNr, baseline, EDATUM_AC, EDATUM_TKI, INDATUM_VTE, treatment) %>%
  inner_join(
    open_dataset(file.path(der, "EVENTS_Major_bleeding.parquet")) %>%
      collect(),
    by = "LopNr"
  )



# Grouping variables
group_vars <- c(subgroup, group)

# Descriptive statistics
desc <- data %>%
  filter(if_all(all_of(c(group_vars, outcome, time)), ~ !is.na(.))) %>%
  group_by(across(all_of(group_vars)), .drop = FALSE) %>%
  summarise(
    N = sum(!is.na(.data[[outcome]])),
    events = sum(.data[[outcome]], na.rm = TRUE),
    median_FU = median(.data[[time]], na.rm = TRUE),
    Q1 = quantile(.data[[time]], 0.25, na.rm = TRUE),
    Q3 = quantile(.data[[time]], 0.75, na.rm = TRUE),
    PY = sum(.data[[time]], na.rm = TRUE),
    IR = ifelse(PY > 0, 100 * events / PY, NA_real_),
    IR_lower = ifelse(PY > 0,
                      100 * qchisq(0.025, 2 * events) / (2 * PY),
                      NA_real_),
    IR_upper = ifelse(PY > 0,
                      100 * qchisq(0.975, 2 * (events + 1)) / (2 * PY),
                      NA_real_),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ tidyr::replace_na(., 0)))





seekViewport("axis")

grid.text(
  "Hazard ratio (95% CI)",
  x = unit(0.5, "npc"),
  y = unit(1, "npc") + unit(2, "mm"),
  gp = gpar(fontface = "bold", fontsize = 9)
)

upViewport(0)
grid.text(
  "Hazard ratio (95% CI)",
  x = unit(0.85, "npc"),
  y = unit(0.98, "npc"),
  gp = gpar(fontface = "bold", fontsize = 9)
)






) %>%
  fp_add_header(
    level    = "Subgroup",
    group    = "Exposure",
    events   = "n/N (%) events",
    PY       = "Follow-up time",
    IR       = "IR",
    HR       = "HR (95% CI)",
    pval_int = expression(bold("Interaction p-value"))
  ) %>%
  fp_decorate_graph(
    top = grid::textGrob(
      "Hazard ratio (95% CI)",
      gp = gpar(fontface = "bold", fontsize = 9)
    )
  )

p



txt_gp = fpTxtGp(
  xlab  = gpar(fontface = "bold", fontsize = 14),
  ticks = gpar(fontface = "bold", fontsize = 11),
  label = gpar(fontsize = 9),

  summary = c(
    rep(list(gpar(fontface = "bold", fontsize = 9)), 6),
    list(gpar(fontface = "plain", fontsize = 9))
  ),

  title = gpar(fontsize = 11)
)




# Insert subgroup headings
forest_data <- T3 %>%
  mutate(subgroup = factor(subgroup, levels = unique(subgroup))) %>%
  group_by(subgroup) %>%
  group_modify(~ bind_rows(
    tibble(
      level = as.character(.y$subgroup),
      header = TRUE,
      pval_int = as.character(last(.x$pval_int))
    ),
    .x %>% mutate(
      header = FALSE,
      pval_int = ""
    )
  )) %>%
  ungroup() %>%
  mutate(
    level = ifelse(
      !header & group == "DOAC", "", level
    )
  )





) %>%
  fp_add_header(
    level    = c("Subgroup"),
    group    = c("Exposure"),
    events   = c("n/N (%) events"),
    PY       = c("Follow-up time"),
    IR       = c("IR"),
    HR       = c("HR (95% CI)"),
    pval_int = c("P for interaction")
  )





hrzl_lines = list(
  "3"  = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "8"  = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),

  # TKI
  "13" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "17" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "21" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "25" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),

  # Cancer subgroups
  "30" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "35" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "40" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "45" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "50" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "55" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "60" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "65" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF")
),





p <- forestplot(
  labeltext = as.matrix(
    forest_data[, c("level", "group", "events",
                    "PY", "IR", "HR", "pval_int")]
  ),

  align = rep("l", 7),

  mean  = cbind(forest_data$mean),
  lower = cbind(forest_data$lower),
  upper = cbind(forest_data$upper),

  is.summary = forest_data$header,

  zero = 1,
  ci.vertices = TRUE,
  ci.vertices.height = 0.1,
  boxsize = 0.15,

  mar = unit(c(3, 8, 8, 8), "mm"),
  xlab = "Hazard ratio (HR)",
  colgap = unit(4, "mm"),
  graphwidth = unit(45, "mm"),
  rowgap = unit(1, "mm"),

  graph.pos = 7,

  xlog = TRUE,
  clip = c(0.1, 10),
  xticks = c(0.1, 0.25, 0.5, 1, 2, 4, 10),

  col = fpColors(
    box = "black",
    lines = "black",
    zero = "grey50"
  )
) %>%
  fp_set_zebra_style(
    "#EFEFEF",
    "#EFEFEF",
    "#FFFFFF",
    "#FFFFFF",
    ignore_subheaders = TRUE
  )

print(p)





hrzl_lines = list(
  "3"  = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "8"  = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "13" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "18" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "23" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "28" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "33" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "38" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "43" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "48" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "52" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "56" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "60" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF"),
  "65" = gpar(lwd = 40, lineend = "butt", columns = 1:8, col = "#EFEFEF")
),




library(dplyr)
library(forestplot)
library(grid)

T3 <- result %>%
  filter(outcome == "Major Bleeding")

# Insert subgroup headings
forest_data <- T3 %>%
  group_by(subgroup) %>%
  group_modify(~ bind_rows(
    tibble(level = .y$subgroup, header = TRUE),
    .x %>% mutate(header = FALSE)
  )) %>%
  ungroup() %>%
  mutate(
    level = ifelse(
      !header & group == "DOAC", "", level
    )
  )

p <- forestplot(
  labeltext = as.matrix(
    forest_data[, c("level", "group", "events", 
                    "PY", "IR", "HR", "pval_int")]
  ),

  align = rep("l", 7),

  mean = cbind(forest_data$mean),
  lower = cbind(forest_data$lower),
  upper = cbind(forest_data$upper),

  is.summary = forest_data$header,

  zero = 1,
  ci.vertices = TRUE,
  ci.vertices.height = 0.1,
  boxsize = 0.15,

  mar = unit(c(3, 8, 8, 8), "mm"),
  xlab = "Hazard ratio (HR)",
  colgap = unit(4, "mm"),
  graphwidth = unit(45, "mm"),
  rowgap = unit(1, "mm"),

  graph.pos = 7,

  xlog = TRUE,
  clip = c(0.1, 10),
  xticks = c(0.1, 0.25, 0.5, 1, 2, 4, 10),

  hrzl_lines = list(
    "3"  = gpar(lwd = 40, lineend = "butt", 
                columns = 1:8, col = "#EFEFEF"),
    "8"  = gpar(lwd = 40, lineend = "butt", 
                columns = 1:8, col = "#EFEFEF"),
    "13" = gpar(lwd = 40, lineend = "butt", 
                columns = 1:8, col = "#EFEFEF")
  ),

  col = fpColors(
    box = "black",
    lines = "black",
    zero = "grey50"
  )
)

print(p)





################################################################
################################################################
#### Figure 2. Forest plot                                  ####
################################################################
################################################################

T3 <- read_sas(paste0(projroot, "Data/Results/t3_1.sas7bdat")) %>%
  mutate(
    group = paste0("   ", str_to_sentence(group)),
    evn = str_replace_all(evn, "&n", " ")
  )

header_rows <- tibble(
  s = c(0.5, 1.5, 2.5),
  group = c("Hypertension", "Diabetes", "Dyslipidemia"),
  Interaction = c(0.31, 0.05, 0.001)
)

forest_data <- bind_rows(header_rows, T3) %>% 
  arrange(s)


p <- forestplot(
  x = forest_data[, c("group", "evn", "stat", "AER", "RR")],
  labeltext = as.matrix(forest_data[, c("group", "evn", "stat", "AER", "RR")]),
  align = rep("l", 6),
  mean = cbind(forest_data$RRest),
  lower = cbind(forest_data$RRlower),
  upper = cbind(forest_data$RRupper),
  zero = 1,
  ci.vertices = TRUE,
  ci.vertices.height = 0.1,
  boxsize = 0.15,
  mar = unit(c(3, 8, 8, 8), "mm"),
  xlab = "Risk ratio (RR)",
  colgap = unit(4, "mm"),
  graphwidth = unit(45, "mm"),
  rowgap = unit(1, "mm"),
  clip = c(1, 3),
  xticks = c(1.0, 2.0, 3.0),

  hrzl_lines = list(
    "3"  = gpar(lwd = 40, lineend = "butt", columns = 1:6, col = "#EFEFEF"),
    "4"  = gpar(lwd = 50, lineend = "butt", columns = 1:6, col = "#EFEFEF"),
    "9"  = gpar(lwd = 42, lineend = "butt", columns = 1:6, col = "#EFEFEF"),
    "10" = gpar(lwd = 45, lineend = "butt", columns = 1:6, col = "#EFEFEF")
  ),

  col = fpColors(box = "black", lines = "black"),

  txt_gp = fpTxtGp(
    xlab = gpar(fontface = "bold", fontsize = 14),
    ticks = gpar(fontface = "bold", fontsize = 11),
    label = gpar(fontsize = 9),
    title = gpar(fontsize = 11, lineheight = 0.1)
  )

) %>%
  fp_add_header(
    group = c("Exposure"),
    evn = c("n/N (%) events"),
    stat = c("n/PY Rates"),
    AER = c("AER (95% CI)"),
    RR = c("RR (95% CI)")
  )

p


png(
  file.path(
    projroot,
    "Output/",
    paste0("Figure_03_01_", format(Sys.Date(), "%Y-%m-%d"), ".png", sep = "")
  ),
  width = 7.5,
  height = 3.5,
  units = "in",
  res = 300
)

p

dev.off()





























theme(
  legend.position = "bottom",
  panel.grid.minor = element_blank(),
  axis.text.y = element_blank(),
  axis.ticks.y = element_blank(),
  axis.title.y = element_blank(),
  axis.text.x = element_text(
    angle = 45,
    hjust = 1
  )
)

# ---- 4. Plot all patients --------------------------------------------------

ids <- sort(unique(FAS$LopNr))

p1 <- plot_timeline(ids)

# ---- 5. Save figure --------------------------------------------------------

ggsave(
  file.path(dataroot, "Output/Timeline_01.png"),
  plot = p1,
  width = 14,
  height = 80,
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)



library(dplyr)
library(tidyr)
library(ggplot2)

# ---- 1. Load data -----------------------------------------------------------

load(file.path(res, "adsl.RData"))

FAS <- adsl %>%
  filter(FAS == 1)

# ---- 2. Prepare events ------------------------------------------------------

events <- FAS %>%
  select(
    LopNr,
    INDATUM_VTE,
    START_TKI,
    END_TKI,
    START_AC,
    deathdt
  ) %>%
  pivot_longer(
    cols = -LopNr,
    names_to = "event",
    values_to = "date"
  ) %>%
  filter(!is.na(date))

# ---- 3. Define plotting function --------------------------------------------

plot_timeline <- function(ids) {

  ggplot(
    FAS %>% filter(LopNr %in% ids),
    aes(y = factor(LopNr))
  ) +
    geom_segment(
      aes(
        x = START_TKI,
        xend = END_TKI,
        yend = factor(LopNr)
      ),
      linewidth = 3,
      colour = "grey70"
    ) +
    geom_point(
      data = events %>% filter(LopNr %in% ids),
      aes(x = date, colour = event, shape = event),
      size = 3
    ) +
    scale_colour_manual(
      values = c(
        INDATUM_VTE = "orange",
        START_TKI   = "darkgreen",
        END_TKI     = "darkgreen",
        START_AC    = "blue",
        deathdt     = "red"
      ),
      breaks = c(
        "INDATUM_VTE", "START_TKI", "END_TKI",
        "START_AC", "deathdt"
      )
    ) +
    scale_shape_manual(
      values = c(
        INDATUM_VTE = 17,
        START_TKI   = 16,
        END_TKI     = 15,
        START_AC    = 18,
        deathdt     = 4
      ),
      breaks = c(
        "INDATUM_VTE", "START_TKI", "END_TKI",
        "START_AC", "deathdt"
      )
    ) +
    scale_x_date(
      date_breaks = "6 months",
      date_labels = "%Y-%m",
      limits = range(events$date, na.rm = TRUE)
    ) +
    labs(
      x = "Date",
      y = "LopNr",
      colour = "Event",
      shape = "Event"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(
        angle = 45,
        hjust = 1
      )
    )
}

# ---- 4. Split patients ------------------------------------------------------

ids <- sort(unique(FAS$LopNr))

p1 <- plot_timeline(ids[1:150])
p2 <- plot_timeline(ids[151:313])

# ---- 5. Save figures --------------------------------------------------------

ggsave(
  paste0(
    "/safe/data/APNC/SCARLET Riskfactors/Output/Timeline_01_",
    format(Sys.Date(), "%Y-%m-%d"),
    ".png"
  ),
  plot = p1,
  width = 14,
  height = 40,
  dpi = 600,
  bg = "white"
)

ggsave(
  paste0(
    "/safe/data/APNC/SCARLET Riskfactors/Output/Timeline_02_",
    format(Sys.Date(), "%Y-%m-%d"),
    ".png"
  ),
  plot = p2,
  width = 14,
  height = 45,
  dpi = 600,
  bg = "white"
)






library(dplyr)
library(tidyr)
library(ggplot2)

load(file.path(res, "adsl.RData"))

FAS <- adsl %>% filter(FAS == 1)

events <- FAS %>%
  select(LopNr, INDATUM_VTE, START_TKI, END_TKI, START_AC, deathdt) %>%
  pivot_longer(
    cols = -LopNr,
    names_to = "event",
    values_to = "date"
  ) %>%
  filter(!is.na(date))

ggplot(FAS, aes(y = factor(LopNr))) +
  geom_segment(
    aes(x = START_TKI, xend = END_TKI,
        yend = factor(LopNr)),
    linewidth = 3,
    colour = "grey70"
  ) +
  geom_point(
    data = events,
    aes(x = date, colour = event, shape = event),
    size = 3
  ) +
  scale_colour_manual(
    values = c(
      INDATUM_VTE = "orange",
      START_TKI   = "darkgreen",
      END_TKI     = "darkgreen",
      START_AC    = "blue",
      deathdt     = "red"
    )
  ) +
  scale_shape_manual(
    values = c(
      INDATUM_VTE = 17,
      START_TKI   = 16,
      END_TKI     = 15,
      START_AC    = 18,
      deathdt     = 4
    )
  ) +
  scale_x_date(date_breaks = "6 months",
               date_labels = "%Y-%m") +
  labs(
    x = "Date",
    y = "LopNr",
    colour = "Event",
    shape = "Event"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )




# HR over age
hr_df <- hazard_ratio(times)

png(
    file.path(projroot, "Output",
              paste0("Figure_HR_over_time_CVDageyrs_04_02_",
                     rdat8, ".png")),
    width = 1600, height = 1200, res = 300
)

par(mar = c(4.8, 4.1, 4, 1))

plot(
    NA,
    xlim = c(15, 70),
    ylim = c(0.25, 16),
    log = "y",
    yaxs = "i",
    xlab = "",
    ylab = "Hazard ratio",
    main = "Cases vs Controls (Cardiovascular disease)",
    axes = FALSE
)

mtext("Age (years)", side = 1, line = 1.2)

matshade(
    hr_df$time,
    cbind(hr_df$HR, hr_df$lower, hr_df$upper),
    lwd = 2,
    col = "#396742",
    alpha = 0.20
)

axis(side = 2,
     at = c(0.25, 0.5, 1, 2, 4, 8, 16),
     las = 1)

axis(side = 1,
     at = seq(15, 70, by = 5),
     line = -1.25)

abline(h = 1, lty = 2)

grid.text(
    paste0(
        "*Time interaction was modeled using a natural cubic spline ",
        "basis with 2 degrees of freedom,\n",
        "defined by knots at ",
        paste(round(k, 1), collapse = ", "),
        " years."
    ),
    x = unit(0.05, "npc"),
    y = unit(0.05, "npc"),
    just = "left",
    gp = gpar(fontsize = 8, lineheight = 1)
)

dev.off()







# Konstantinus method (MACE <-> age, Male)
adsl <- adsl %>%
    mutate(groups = if_else(group == "controls", 0, 1))

adslmale <- adsl %>%
    filter(Kon == 1)

# Prediction grid
times_male <- seq(min(adslmale$MACE_age_yrs),
                  max(adslmale$MACE_age_yrs),
                  length.out = 100)

# Define fixed knots based on event times
spline_df <- 2

knot_times_male <- adslmale$MACE_age_yrs[adslmale$MACE == 1]

k_male <- quantile(knot_times_male,
                   probs = seq(0, 1, length.out = spline_df + 1))

k_inner_male <- k_male[-c(1, length(k_male))]
k_bound_male <- k_male[c(1, length(k_male))]

# Cox model with time-varying group effect
fit_spline_model_male <- coxph(
    Surv(time = MACE_age_yrs, event = MACE) ~
        relevel(factor(groups), ref = "0") + tt(groups),
    data = adslmale,
    tt = function(x, time, ...) {
        ns(time, knots = k_inner_male,
           Boundary.knots = k_bound_male) * x
    }
)

# Extract coefficients and variance-covariance matrix
b_male <- coef(fit_spline_model_male)
V_male <- vcov(fit_spline_model_male)

# Function to calculate HR and 95% CI
hazard_ratio_male <- function(t) {

    X <- cbind(1, ns(t, knots = k_inner_male,
                     Boundary.knots = k_bound_male))

    logHR <- as.numeric(X %*% b_male)

    SE_LOGHR <- sqrt(rowSums((X %*% V_male) * X))

    data.frame(
        time  = t,
        HR    = exp(logHR),
        lower = exp(logHR - qnorm(0.975) * SE_LOGHR),
        upper = exp(logHR + qnorm(0.975) * SE_LOGHR),
        sex   = "Male"
    )
}

# HR over age
hr_df_male <- hazard_ratio_male(times_male)




# Konstantinus method (MACE <-> age, Female)
adslfemale <- adsl %>%
    filter(Kon == 2)

# Prediction grid
times_female <- seq(min(adslfemale$MACE_age_yrs),
                    max(adslfemale$MACE_age_yrs),
                    length.out = 100)

# Define fixed knots based on event times
spline_df <- 2

knot_times_female <- adslfemale$MACE_age_yrs[adslfemale$MACE == 1]

k_female <- quantile(knot_times_female,
                     probs = seq(0, 1, length.out = spline_df + 1))

k_inner_female <- k_female[-c(1, length(k_female))]
k_bound_female <- k_female[c(1, length(k_female))]

# Cox model with time-varying group effect
fit_spline_model_female <- coxph(
    Surv(time = MACE_age_yrs, event = MACE) ~
        relevel(factor(groups), ref = "0") + tt(groups),
    data = adslfemale,
    tt = function(x, time, ...) {
        ns(time, knots = k_inner_female,
           Boundary.knots = k_bound_female) * x
    }
)

# Extract coefficients and variance-covariance matrix
b_female <- coef(fit_spline_model_female)
V_female <- vcov(fit_spline_model_female)

# Function to calculate HR and 95% CI
hazard_ratio_female <- function(t) {

    X <- cbind(1, ns(t, knots = k_inner_female,
                     Boundary.knots = k_bound_female))

    logHR <- as.numeric(X %*% b_female)

    SE_LOGHR <- sqrt(rowSums((X %*% V_female) * X))

    data.frame(
        time  = t,
        HR    = exp(logHR),
        lower = exp(logHR - qnorm(0.975) * SE_LOGHR),
        upper = exp(logHR + qnorm(0.975) * SE_LOGHR),
        sex   = "Female"
    )
}

# HR over age
hr_df_female <- hazard_ratio_female(times_female)

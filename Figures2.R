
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

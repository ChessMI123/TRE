# Konstantinus method (MACE <-> follow-up time, Male)
adsl <- adsl %>%
    mutate(groups = if_else(group == "controls", 0, 1))

adslmale <- adsl %>%
    filter(Kon == 1)

# Prediction grid
times_male <- seq(min(adslmale$MACEyrs),
                  max(adslmale$MACEyrs),
                  length.out = 100)

# Define fixed knots based on event times
spline_df <- 2

knot_times_male <- adslmale$MACEyrs[adslmale$MACE == 1]

k_male <- quantile(knot_times_male,
                   probs = seq(0, 1, length.out = spline_df + 1))

k_inner_male <- k_male[-c(1, length(k_male))]
k_bound_male <- k_male[c(1, length(k_male))]

# Cox model with time-varying group effect
fit_spline_model_male <- coxph(
    Surv(time = MACEyrs, event = MACE) ~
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

# HR over follow-up time
hr_df_male <- hazard_ratio_male(times_male)






# Konstantinus method (MACE <-> follow-up time, Female)
adslfemale <- adsl %>%
    filter(Kon == 2)

# Prediction grid
times_female <- seq(min(adslfemale$MACEyrs),
                    max(adslfemale$MACEyrs),
                    length.out = 100)

# Define fixed knots based on event times
spline_df <- 2

knot_times_female <- adslfemale$MACEyrs[adslfemale$MACE == 1]

k_female <- quantile(knot_times_female,
                     probs = seq(0, 1, length.out = spline_df + 1))

k_inner_female <- k_female[-c(1, length(k_female))]
k_bound_female <- k_female[c(1, length(k_female))]

# Cox model with time-varying group effect
fit_spline_model_female <- coxph(
    Surv(time = MACEyrs, event = MACE) ~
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

# HR over follow-up time
hr_df_female <- hazard_ratio_female(times_female)

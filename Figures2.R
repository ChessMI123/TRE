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

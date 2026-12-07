# ============================================================
# MANUSCRIPT AIM 3: childhood threat and DunedinPACNI
# Interaction GAMM (threat x time) = reported model and Figure 3
# (Figure1_Threat_DunedinPACNI.* in the output folder).
# The additive (no-interaction) model and figure are also produced.
# Model statistics are printed to the console (coef_table with 95% CIs,
# interaction_table); they are the source of the workbook "Aim 3" sheet.
# 
# Requires 00_setup_and_preprocessing.R in the same session.
# Section labels below say "Aim 2" / "Figure 1" (original numbering).
# ============================================================

# ============================================================
# AIM 2: DUNEDINPACNI - pacni
# ============================================================


# ============================================================
# COMPLETE-CASE DATA
# ============================================================

PACNI_data <- IMAGEN_CTQ %>% dplyr::select(pacni, Threat, Deprivation, age_months, LEQ, sex, SES, mode_c_pds, EstimatedTotalIntraCranialVol, subID, scan_site) %>% tidyr::drop_na()

PACNI_data$subID <- factor(PACNI_data$subID)
PACNI_data$scan_site <- factor(PACNI_data$scan_site)


# ============================================================
# MODEL 1
# NO CTQ x TIME INTERACTION
# ============================================================

# ============================================================
# MODEL 1: CTQ x TIME INTERACTIONS
# ============================================================

PACNI_GAMM <- gamm4(
  pacni ~
    Threat +
    Deprivation +
    s(age_months, bs = "cr", k = 4) +
    s(age_months, by = Threat, bs = "cr", k = 4, pc = 0) +
    s(age_months, by = Deprivation, bs = "cr", k = 4, pc = 0) +
    sex +
    SES +
    mode_c_pds,
  random = ~(1 + age_months | subID) + (1 | scan_site),
  data = PACNI_data,
  REML = FALSE
)

summary(PACNI_GAMM$gam)

# Main effects
coef_table <- as.data.frame(
  summary(PACNI_GAMM$gam)$p.table
)

coef_table$CI_low <- coef_table$Estimate -
  1.96 * coef_table$`Std. Error`

coef_table$CI_high <- coef_table$Estimate +
  1.96 * coef_table$`Std. Error`

coef_table

# Nonlinear age effects and interactions
interaction_table <- as.data.frame(
  summary(PACNI_GAMM$gam)$s.table
)

interaction_table
# ============================================================
# FIGURE 1
# CHILDHOOD THREAT / DEPRIVATION AND DUNEDINPACNI
#
# Figure derived directly from FINAL INTERACTION GAMM
#
# Shows:
#   - Predicted standardized DunedinPACNI across time
#   - -1 SD vs +1 SD Threat / Deprivation
#   - 95% confidence intervals
#   - Predicted values at median timing of each MRI wave
#   - Times New Roman throughout
#
# COLORS:
#   -1 SD = RED  (#F8766D)
#   +1 SD = BLUE (#00BFC4)
#
# No beta / p-values displayed in figure
# ============================================================


# ============================================================
# PACKAGES
# ============================================================

library(gamm4)
library(mgcv)
library(lme4)
library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)


# ============================================================
# OUTPUT DIRECTORY
# ============================================================

FIGURE_DIR <- paste0(
  "/Users/michaelconnaughton/Desktop/Active_Projects/",
  "IMAGEN_PACNI_AHBA/Figures"
)

dir.create(
  FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# EXACT PACNI ANALYTIC SAMPLE
#
# Assumes IMAGEN_CTQ has already been:
#   - cleaned
#   - MRI QC exclusions applied
#   - Threat / Deprivation standardized
#   - PACNI and continuous covariates standardized
#   - PACNI values > 3 SD removed
# ============================================================

PACNI_data <- IMAGEN_CTQ %>%
  dplyr::select(
    timepoint,
    pacni,
    Threat,
    Deprivation,
    age_months,
    LEQ,
    sex,
    SES,
    mode_c_pds,
    EstimatedTotalIntraCranialVol,
    subID,
    scan_site
  ) %>%
  tidyr::drop_na()


PACNI_data$subID <- factor(
  PACNI_data$subID
)

PACNI_data$scan_site <- factor(
  PACNI_data$scan_site
)

PACNI_data$sex <- factor(
  PACNI_data$sex,
  levels = c(
    "female",
    "male"
  )
)

contrasts(
  PACNI_data$sex
) <- c(
  -0.5,
  0.5
)


# ============================================================
# SAMPLE CHECK
# ============================================================

cat(
  "\nParticipants:",
  dplyr::n_distinct(
    PACNI_data$subID
  ),
  "\n"
)

cat(
  "Observations:",
  nrow(
    PACNI_data
  ),
  "\n"
)

cat(
  "\nObservations by MRI wave:\n"
)

print(
  table(
    PACNI_data$timepoint
  )
)


# ============================================================
# FINAL INTERACTION GAMM
# Deprivation remains in the model as an adjustment variable.
# Only Threat is displayed in Figure 1.
#
# k = 4
#
# Tests:
#   Threat
#   Deprivation
#   nonlinear time
#   Threat x time
#   Deprivation x time
# ============================================================

PACNI_GAMM <- gamm4(
  
  pacni ~
    Threat +
    Deprivation +
    
    s(
      age_months,
      bs = "cr",
      k = 4
    ) +
    
    s(
      age_months,
      by = Threat,
      bs = "cr",
      k = 4,
      pc = 0
    ) +
    
    s(
      age_months,
      by = Deprivation,
      bs = "cr",
      k = 4,
      pc = 0
    ) +
    sex +
    SES +
    mode_c_pds,
  
  random =
    ~(1 + age_months | subID) +
    (1 | scan_site),
  
  data =
    PACNI_data,
  
  REML =
    FALSE
)


# ============================================================
# MODEL SUMMARY
# ============================================================

cat(
  "\n======================================\n",
  "FINAL PACNI GAMM\n",
  "======================================\n"
)

print(
  summary(
    PACNI_GAMM$gam
  )
)


# ============================================================
# MEDIAN TIMING OF EACH MRI WAVE
# ============================================================

wave_times <- PACNI_data %>%
  dplyr::group_by(
    timepoint
  ) %>%
  dplyr::summarise(
    
    age_months =
      median(
        age_months,
        na.rm = TRUE
      ),
    
    n =
      dplyr::n(),
    
    .groups =
      "drop"
  )


cat(
  "\n======================================\n",
  "MRI WAVE TIMINGS\n",
  "======================================\n"
)

print(
  wave_times
)


# ============================================================
# PREDICTION FUNCTION
#
# Threat contrast only (-1 SD vs +1 SD):
#
#   -1 = 1 SD below mean
#   +1 = 1 SD above mean
#
# Deprivation is held at its mean (0) in all plotted predictions.
# Continuous standardized covariates are held at 0.
#
# Predictions are averaged equally across female and male.
#
# IMPORTANT:
# Predictions come directly from PACNI_GAMM, therefore
# incorporating the adversity-by-time smooth interactions.
# ============================================================

make_pacni_predictions <- function(
    exposure,
    times
) {
  
  output <- list()
  
  counter <- 1
  
  
  for (
    exposure_value in c(
      -1,
      1
    )
  ) {
    
    for (
      time_value in times
    ) {
      
      
      # --------------------------------------------------------
      # NEW DATA
      # --------------------------------------------------------
      
      newdata <- data.frame(
        
        Threat =
          ifelse(
            exposure == "Threat",
            exposure_value,
            0
          ),
        
        Deprivation =
          ifelse(
            exposure == "Deprivation",
            exposure_value,
            0
          ),
        
        age_months =
          time_value,
        
        sex =
          factor(
            c(
              "female",
              "male"
            ),
            levels =
              levels(
                PACNI_data$sex
              )
          ),
        
        SES =
          0,
        
        mode_c_pds =
          0
      )
      
      
      contrasts(
        newdata$sex
      ) <- c(
        -0.5,
        0.5
      )
      
      
      # --------------------------------------------------------
      # GAM DESIGN MATRIX
      # --------------------------------------------------------
      
      X <- predict(
        PACNI_GAMM$gam,
        newdata = newdata,
        type = "lpmatrix"
      )
      
      
      # --------------------------------------------------------
      # AVERAGE ACROSS SEX
      # --------------------------------------------------------
      
      X_mean <- matrix(
        colMeans(
          X
        ),
        nrow = 1
      )
      
      
      # --------------------------------------------------------
      # PREDICTED DUNEDINPACNI
      # --------------------------------------------------------
      
      fit <- as.numeric(
        
        X_mean %*%
          
          coef(
            PACNI_GAMM$gam
          )
      )
      
      
      # --------------------------------------------------------
      # STANDARD ERROR
      # --------------------------------------------------------
      
      V <- PACNI_GAMM$gam$Vp
      
      
      SE <- sqrt(
        
        as.numeric(
          
          X_mean %*%
            
            V %*%
            
            t(
              X_mean
            )
        )
      )
      
      
      # --------------------------------------------------------
      # STORE
      # --------------------------------------------------------
      
      output[[counter]] <- data.frame(
        
        Exposure =
          exposure,
        
        Level =
          ifelse(
            exposure_value == -1,
            "-1 SD",
            "+1 SD"
          ),
        
        age_months =
          time_value,
        
        time_years =
          time_value / 12,
        
        fit =
          fit,
        
        SE =
          SE,
        
        lower =
          fit -
          1.96 * SE,
        
        upper =
          fit +
          1.96 * SE
      )
      
      
      counter <-
        counter + 1
    }
  }
  
  
  dplyr::bind_rows(
    output
  )
}


# ============================================================
# CONTINUOUS TIME GRID
# ============================================================

time_grid <- seq(
  
  min(
    PACNI_data$age_months,
    na.rm = TRUE
  ),
  
  max(
    PACNI_data$age_months,
    na.rm = TRUE
  ),
  
  length.out =
    250
)


# ============================================================
# CONTINUOUS PREDICTED TRAJECTORIES
# ============================================================

PACNI_predictions <- make_pacni_predictions(
  exposure = "Threat",
  times = time_grid
)


# ============================================================
# PREDICTIONS AT MEDIAN MRI WAVE TIMINGS
# ============================================================

PACNI_wave_predictions <- make_pacni_predictions(
  exposure = "Threat",
  times = wave_times$age_months
)


# ============================================================
# FACTOR ORDER
# ============================================================

# Threat-only Figure 1: no Exposure facet needed.


PACNI_predictions$Level <- factor(
  PACNI_predictions$Level,
  levels = c(
    "-1 SD",
    "+1 SD"
  )
)


PACNI_wave_predictions$Level <- factor(
  PACNI_wave_predictions$Level,
  levels = c(
    "-1 SD",
    "+1 SD"
  )
)


# ============================================================
# COLORS
#
# -1 SD = BLUE / CYAN
# +1 SD = RED
# ============================================================

PACNI_COLORS <- c(
  "-1 SD" = "#00BFC4",
  "+1 SD" = "#F8766D"
)


# ============================================================
# FIGURE 1
# ============================================================

PACNI_figure <- ggplot(
  
  PACNI_predictions,
  
  aes(
    x = time_years,
    y = fit,
    colour = Level,
    fill = Level
  )
  
) +
  
  
  # ----------------------------------------------------------
# 95% CONFIDENCE INTERVALS
# ----------------------------------------------------------

geom_ribbon(
  
  aes(
    ymin = lower,
    ymax = upper
  ),
  
  alpha = 0.08,
  
  colour = NA
  
) +
  
  
  # ----------------------------------------------------------
# MODEL-PREDICTED TRAJECTORIES
# ----------------------------------------------------------

geom_line(
  
  linewidth = 1.3
  
) +
  
  
  # ----------------------------------------------------------
# PREDICTIONS AT MEDIAN MRI WAVE TIMINGS
# ----------------------------------------------------------

geom_point(
  
  data =
    PACNI_wave_predictions,
  
  aes(
    x = time_years,
    y = fit,
    colour = Level
  ),
  
  inherit.aes =
    FALSE,
  
  size =
    2.8
  
) +
  
  
  # ----------------------------------------------------------
# PANELS
# ----------------------------------------------------------

# Single Threat panel; no Deprivation facet.



# ----------------------------------------------------------
# COLORS
# ----------------------------------------------------------

scale_colour_manual(
  
  values =
    PACNI_COLORS,
  
  breaks = c(
    "-1 SD",
    "+1 SD"
  )
  
) +
  
  
  scale_fill_manual(
    
    values =
      PACNI_COLORS,
    
    breaks = c(
      "-1 SD",
      "+1 SD"
    )
    
  ) +
  
  
  # ----------------------------------------------------------
# AXES / LEGEND
# ----------------------------------------------------------

labs(
  x =
    "Time from baseline (years)",
  
  y =
    "DunedinPACNI (standardized)",
  
  colour =
    NULL,
  
  fill =
    NULL
  
) +
  
  
  # ----------------------------------------------------------
# TIMES NEW ROMAN
# ----------------------------------------------------------

theme_classic(
  
  base_size =
    13,
  
  base_family =
    "Times New Roman"
  
) +
  
  
  theme(
    
    text =
      element_text(
        family =
          "Times New Roman"
      ),
    
    legend.position =
      "top",
    
    legend.text =
      element_text(
        family =
          "Times New Roman",
        size =
          12
      ),
    
    legend.key.width =
      grid::unit(
        1.1,
        "cm"
      ),
    
    strip.background =
      element_blank(),
    
    strip.text =
      element_text(
        family =
          "Times New Roman",
        face =
          "bold",
        size =
          14,
        margin =
          margin(
            b = 8
          )
      ),
    
    axis.title =
      element_text(
        family =
          "Times New Roman",
        face =
          "bold",
        size =
          13
      ),
    
    axis.text =
      element_text(
        family =
          "Times New Roman",
        size =
          11
      ),
    
    axis.line =
      element_line(
        linewidth =
          0.7
      ),
    
    axis.ticks =
      element_line(
        linewidth =
          0.6
      ),
    
    panel.spacing =
      grid::unit(
        1.4,
        "lines"
      ),
    
    plot.margin =
      margin(
        t = 10,
        r = 10,
        b = 10,
        l = 10
      )
  )


# ============================================================
# DISPLAY
# ============================================================

print(
  PACNI_figure
)


# ============================================================
# SAVE PNG
# ============================================================

ggsave(
  
  filename =
    file.path(
      FIGURE_DIR,
      "Figure1_Threat_DunedinPACNI.png"
    ),
  
  plot =
    PACNI_figure,
  
  width =
    8.5,
  
  height =
    4.8,
  
  units =
    "in",
  
  dpi =
    600,
  
  bg =
    "white"
)


# ============================================================
# SAVE TIFF
# ============================================================

ggsave(
  
  filename =
    file.path(
      FIGURE_DIR,
      "Figure1_Threat_DunedinPACNI.tiff"
    ),
  
  plot =
    PACNI_figure,
  
  width =
    8.5,
  
  height =
    4.8,
  
  units =
    "in",
  
  dpi =
    600,
  
  compression =
    "lzw",
  
  bg =
    "white"
)


# ============================================================
# SAVE PDF
# ============================================================

ggsave(
  
  filename =
    file.path(
      FIGURE_DIR,
      "Figure1_Threat_DunedinPACNI.pdf"
    ),
  
  plot =
    PACNI_figure,
  
  width =
    8.5,
  
  height =
    4.8,
  
  units =
    "in",
  
  device =
    cairo_pdf,
  
  bg =
    "white"
)


# ============================================================
# SAVE FIGURE DATA
# ============================================================

write.csv(
  
  PACNI_predictions,
  
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Predicted_Trajectories.csv"
  ),
  
  row.names =
    FALSE
)


write.csv(
  
  PACNI_wave_predictions,
  
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Wave_Predictions.csv"
  ),
  
  row.names =
    FALSE
)


write.csv(
  
  wave_times,
  
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Wave_Timings.csv"
  ),
  
  row.names =
    FALSE
)


# ============================================================
# FINISHED
# ============================================================

# ============================================================
# FIGURE 1: THREAT AND DUNEDINPACNI
# NO THREAT x TIME OR DEPRIVATION x TIME INTERACTIONS
# ============================================================


# ============================================================
# ADDITIVE GAMM
# Identical analytic sample, covariates and random effects
# ============================================================

PACNI_GAMM_nointeraction <- gamm4(

  pacni ~
    Threat +
    Deprivation +
    s(age_months, bs = "cr", k = 4) +
    sex +
    SES +
    mode_c_pds,

  random = ~(1 + age_months | subID) + (1 | scan_site),

  data = PACNI_data,

  REML = FALSE
)

summary(PACNI_GAMM_nointeraction$gam)


# ============================================================
# REUSE ORIGINAL PREDICTION FUNCTION
# Substitute only the fitted model within a separate environment
# ============================================================

make_pacni_predictions_nointeraction <- make_pacni_predictions

environment(make_pacni_predictions_nointeraction) <- 
  new.env(parent = environment(make_pacni_predictions))

environment(make_pacni_predictions_nointeraction)$PACNI_GAMM <-
  PACNI_GAMM_nointeraction


# ============================================================
# CONTINUOUS PREDICTED TRAJECTORIES
# ============================================================

PACNI_predictions_nointeraction <-
  make_pacni_predictions_nointeraction(
    exposure = "Threat",
    times = time_grid
  )


# ============================================================
# PREDICTIONS AT MEDIAN MRI WAVE TIMINGS
# ============================================================

PACNI_wave_predictions_nointeraction <-
  make_pacni_predictions_nointeraction(
    exposure = "Threat",
    times = wave_times$age_months
  )


# ============================================================
# FACTOR ORDER
# ============================================================

PACNI_predictions_nointeraction$Level <- factor(
  PACNI_predictions_nointeraction$Level,
  levels = c("-1 SD", "+1 SD")
)

PACNI_wave_predictions_nointeraction$Level <- factor(
  PACNI_wave_predictions_nointeraction$Level,
  levels = c("-1 SD", "+1 SD")
)


# ============================================================
# FIGURE
# Identical formatting to original interaction figure
# ============================================================

PACNI_figure_nointeraction <- ggplot(

  PACNI_predictions_nointeraction,

  aes(
    x = time_years,
    y = fit,
    colour = Level,
    fill = Level
  )

) +

  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.08,
    colour = NA
  ) +

  geom_line(
    linewidth = 1.3
  ) +

  geom_point(
    data = PACNI_wave_predictions_nointeraction,
    aes(
      x = time_years,
      y = fit,
      colour = Level
    ),
    inherit.aes = FALSE,
    size = 2.8
  ) +

  scale_colour_manual(
    values = PACNI_COLORS,
    breaks = c("-1 SD", "+1 SD")
  ) +

  scale_fill_manual(
    values = PACNI_COLORS,
    breaks = c("-1 SD", "+1 SD")
  ) +

  labs(
    x = "Time from baseline (years)",
    y = "DunedinPACNI (standardized)",
    colour = NULL,
    fill = NULL
  ) +

  PACNI_figure$theme


# ============================================================
# DISPLAY
# ============================================================

print(PACNI_figure_nointeraction)


# ============================================================
# SAVE PNG
# ============================================================

ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Figure1_Threat_DunedinPACNI_nointeraction.png"
  ),
  plot = PACNI_figure_nointeraction,
  width = 8.5,
  height = 4.8,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# SAVE TIFF
# ============================================================

ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Figure1_Threat_DunedinPACNI_nointeraction.tiff"
  ),
  plot = PACNI_figure_nointeraction,
  width = 8.5,
  height = 4.8,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# ============================================================
# SAVE PDF
# ============================================================

ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Figure1_Threat_DunedinPACNI_nointeraction.pdf"
  ),
  plot = PACNI_figure_nointeraction,
  width = 8.5,
  height = 4.8,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# ============================================================
# SAVE FIGURE DATA
# ============================================================

write.csv(
  PACNI_predictions_nointeraction,
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Predicted_Trajectories_nointeraction.csv"
  ),
  row.names = FALSE
)

write.csv(
  PACNI_wave_predictions_nointeraction,
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Wave_Predictions_nointeraction.csv"
  ),
  row.names = FALSE
)

write.csv(
  wave_times,
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Wave_Timings_nointeraction.csv"
  ),
  row.names = FALSE
)


# ============================================================
# FINISHED
# ============================================================

cat(
  "\n======================================\n",
  "FIGURE 1 COMPLETE\n",
  "======================================\n"
)

cat(
  "\nColor mapping:\n",
  "-1 SD = #00BFC4 (blue/cyan)\n",
  "+1 SD = #F8766D (red)\n"
)

cat(
  "\nSaved to:\n",
  FIGURE_DIR,
  "\n"
)

# ============================================================
# FIGURE 1: THREAT AND DUNEDINPACNI
# NO THREAT x TIME OR DEPRIVATION x TIME INTERACTIONS
# ============================================================


# ============================================================
# ADDITIVE GAMM
# Identical analytic sample, covariates and random effects
# ============================================================

PACNI_GAMM_nointeraction <- gamm4(
  
  pacni ~
    Threat +
    Deprivation +
    s(age_months, bs = "cr", k = 4) +
    sex +
    SES +
    mode_c_pds,
  
  random = ~(1 + age_months | subID) + (1 | scan_site),
  
  data = PACNI_data,
  
  REML = FALSE
)

summary(PACNI_GAMM_nointeraction$gam)


# ============================================================
# REUSE ORIGINAL PREDICTION FUNCTION
# Substitute only the fitted model within a separate environment
# ============================================================

make_pacni_predictions_nointeraction <- make_pacni_predictions

environment(make_pacni_predictions_nointeraction) <- 
  new.env(parent = environment(make_pacni_predictions))

environment(make_pacni_predictions_nointeraction)$PACNI_GAMM <-
  PACNI_GAMM_nointeraction


# ============================================================
# CONTINUOUS PREDICTED TRAJECTORIES
# ============================================================

PACNI_predictions_nointeraction <-
  make_pacni_predictions_nointeraction(
    exposure = "Threat",
    times = time_grid
  )


# ============================================================
# PREDICTIONS AT MEDIAN MRI WAVE TIMINGS
# ============================================================

PACNI_wave_predictions_nointeraction <-
  make_pacni_predictions_nointeraction(
    exposure = "Threat",
    times = wave_times$age_months
  )


# ============================================================
# FACTOR ORDER
# ============================================================

PACNI_predictions_nointeraction$Level <- factor(
  PACNI_predictions_nointeraction$Level,
  levels = c("-1 SD", "+1 SD")
)

PACNI_wave_predictions_nointeraction$Level <- factor(
  PACNI_wave_predictions_nointeraction$Level,
  levels = c("-1 SD", "+1 SD")
)


# ============================================================
# FIGURE
# Identical formatting to original interaction figure
# ============================================================

PACNI_figure_nointeraction <- ggplot(
  
  PACNI_predictions_nointeraction,
  
  aes(
    x = time_years,
    y = fit,
    colour = Level,
    fill = Level
  )
  
) +
  
  geom_ribbon(
    aes(
      ymin = lower,
      ymax = upper
    ),
    alpha = 0.08,
    colour = NA
  ) +
  
  geom_line(
    linewidth = 1.3
  ) +
  
  geom_point(
    data = PACNI_wave_predictions_nointeraction,
    aes(
      x = time_years,
      y = fit,
      colour = Level
    ),
    inherit.aes = FALSE,
    size = 2.8
  ) +
  
  scale_colour_manual(
    values = PACNI_COLORS,
    breaks = c("-1 SD", "+1 SD")
  ) +
  
  scale_fill_manual(
    values = PACNI_COLORS,
    breaks = c("-1 SD", "+1 SD")
  ) +
  
  labs(
    x = "Time from baseline (years)",
    y = "DunedinPACNI (standardized)",
    colour = NULL,
    fill = NULL
  ) +
  
  PACNI_figure$theme


# ============================================================
# DISPLAY
# ============================================================

print(PACNI_figure_nointeraction)


# ============================================================
# SAVE PNG
# ============================================================

ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Figure1_Threat_DunedinPACNI_nointeraction.png"
  ),
  plot = PACNI_figure_nointeraction,
  width = 6,
  height = 5,
  units = "in",
  dpi = 600,
  bg = "white"
)


# ============================================================
# SAVE TIFF
# ============================================================

ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Figure1_Threat_DunedinPACNI_nointeraction.tiff"
  ),
  plot = PACNI_figure_nointeraction,
  width = 6,
  height = 5,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# ============================================================
# SAVE PDF
# ============================================================

ggsave(
  filename = file.path(
    FIGURE_DIR,
    "Figure1_Threat_DunedinPACNI_nointeraction.pdf"
  ),
  plot = PACNI_figure_nointeraction,
  width = 8.5,
  height = 4.8,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# ============================================================
# SAVE FIGURE DATA
# ============================================================

write.csv(
  PACNI_predictions_nointeraction,
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Predicted_Trajectories_nointeraction.csv"
  ),
  row.names = FALSE
)

write.csv(
  PACNI_wave_predictions_nointeraction,
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Wave_Predictions_nointeraction.csv"
  ),
  row.names = FALSE
)

write.csv(
  wave_times,
  file.path(
    FIGURE_DIR,
    "Figure1_PACNI_Threat_Wave_Timings_nointeraction.csv"
  ),
  row.names = FALSE
)


# ============================================================
# FINISHED
# ============================================================

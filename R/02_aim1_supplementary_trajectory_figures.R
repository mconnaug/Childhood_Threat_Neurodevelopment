# ============================================================
# MANUSCRIPT AIM 1: supplementary regional trajectory figures
# (-1 SD vs +1 SD threat, additive model, all 83 regions)
# 
# Requires 00 and 01 in the same session (01 standardises volumes
# and removes values beyond 3 SD; this script does not repeat that).
# ============================================================

# ============================================================
# AIM 2 SUPPLEMENTARY FIGURES
# MAIN-EFFECT MODELS ONLY
#
# NO Threat x Time interaction
# NO Deprivation x Time interaction
#
# IMPORTANT:
# - Uses the existing Aim 2 main-effect model unchanged.
# - Does NOT re-standardize regional volumes.
# - Does NOT repeat the >3 SD exclusion.
# - Run AFTER your existing Aim 2 preprocessing has created
#   the analysis-ready IMAGEN_CTQ object.
#
# COLORS:
# Threat:
#   -1 SD = BLUE
#   +1 SD = RED
#
# Deprivation:
#   -1 SD = RED
#   +1 SD = BLUE
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

library(gamm4)
library(mgcv)
library(lme4)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(grid)


# ============================================================
# FONT
# ============================================================

FONT_FAMILY <- "Times New Roman"


# ============================================================
# 2. CHECK THAT PREPROCESSED DATA EXIST
# ============================================================

if (!exists("IMAGEN_CTQ")) {
  
  stop(
    paste0(
      "IMAGEN_CTQ was not found. ",
      "Run the existing Aim 2 preprocessing first, ",
      "then run this script in the same R session."
    )
  )
}


# ============================================================
# 3. OUTPUT DIRECTORIES
# ============================================================

OUTPUT_DIR <-
  "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA/Aim2_GAMM_results"

FIGURE_DIR <- file.path(
  OUTPUT_DIR,
  "Supplementary_Main_Effect_Figures"
)

INDIVIDUAL_DIR <- file.path(
  FIGURE_DIR,
  "Individual_ROIs"
)

PAGE_DIR <- file.path(
  FIGURE_DIR,
  "MultiPanel_Pages"
)

dir.create(
  INDIVIDUAL_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  PAGE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 4. 68 DESIKAN-KILLIANY CORTICAL VOLUMES
# ============================================================

DVlist <- c(
  
  # LEFT HEMISPHERE
  
  "lh_bankssts_volume",
  "lh_caudalanteriorcingulate_volume",
  "lh_caudalmiddlefrontal_volume",
  "lh_cuneus_volume",
  "lh_entorhinal_volume",
  "lh_fusiform_volume",
  "lh_inferiorparietal_volume",
  "lh_inferiortemporal_volume",
  "lh_isthmuscingulate_volume",
  "lh_lateraloccipital_volume",
  "lh_lateralorbitofrontal_volume",
  "lh_lingual_volume",
  "lh_medialorbitofrontal_volume",
  "lh_middletemporal_volume",
  "lh_parahippocampal_volume",
  "lh_paracentral_volume",
  "lh_parsopercularis_volume",
  "lh_parsorbitalis_volume",
  "lh_parstriangularis_volume",
  "lh_pericalcarine_volume",
  "lh_postcentral_volume",
  "lh_posteriorcingulate_volume",
  "lh_precentral_volume",
  "lh_precuneus_volume",
  "lh_rostralanteriorcingulate_volume",
  "lh_rostralmiddlefrontal_volume",
  "lh_superiorfrontal_volume",
  "lh_superiorparietal_volume",
  "lh_superiortemporal_volume",
  "lh_supramarginal_volume",
  "lh_frontalpole_volume",
  "lh_temporalpole_volume",
  "lh_transversetemporal_volume",
  "lh_insula_volume",
  
  
  # RIGHT HEMISPHERE
  
  "rh_bankssts_volume",
  "rh_caudalanteriorcingulate_volume",
  "rh_caudalmiddlefrontal_volume",
  "rh_cuneus_volume",
  "rh_entorhinal_volume",
  "rh_fusiform_volume",
  "rh_inferiorparietal_volume",
  "rh_inferiortemporal_volume",
  "rh_isthmuscingulate_volume",
  "rh_lateraloccipital_volume",
  "rh_lateralorbitofrontal_volume",
  "rh_lingual_volume",
  "rh_medialorbitofrontal_volume",
  "rh_middletemporal_volume",
  "rh_parahippocampal_volume",
  "rh_paracentral_volume",
  "rh_parsopercularis_volume",
  "rh_parsorbitalis_volume",
  "rh_parstriangularis_volume",
  "rh_pericalcarine_volume",
  "rh_postcentral_volume",
  "rh_posteriorcingulate_volume",
  "rh_precentral_volume",
  "rh_precuneus_volume",
  "rh_rostralanteriorcingulate_volume",
  "rh_rostralmiddlefrontal_volume",
  "rh_superiorfrontal_volume",
  "rh_superiorparietal_volume",
  "rh_superiortemporal_volume",
  "rh_supramarginal_volume",
  "rh_frontalpole_volume",
  "rh_temporalpole_volume",
  "rh_transversetemporal_volume",
  "rh_insula_volume"
)


# ============================================================
# 5. SUBCORTICAL REGIONS + BRAINSTEM
# ============================================================

subcortical_DVlist <- c(
  
  "Left_Thalamus_Proper",
  "Right_Thalamus_Proper",
  
  "Left_Caudate",
  "Right_Caudate",
  
  "Left_Putamen",
  "Right_Putamen",
  
  "Left_Pallidum",
  "Right_Pallidum",
  
  "Left_Hippocampus",
  "Right_Hippocampus",
  
  "Left_Amygdala",
  "Right_Amygdala",
  
  "Left_Accumbens_area",
  "Right_Accumbens_area",
  
  "Brain_Stem"
)


# ============================================================
# 6. ALL 83 REGIONS
# ============================================================

DVlist_all <- c(
  DVlist,
  subcortical_DVlist
)

if (length(DVlist_all) != 83) {
  stop("Expected exactly 83 regions.")
}


missing_regions <- setdiff(
  DVlist_all,
  names(IMAGEN_CTQ)
)

if (length(missing_regions) > 0) {
  
  print(missing_regions)
  
  stop(
    "One or more regional variables are missing from IMAGEN_CTQ."
  )
}


cat(
  "\nTotal regions:",
  length(DVlist_all),
  "\n"
)


# ============================================================
# 7. CHECK REQUIRED MODEL VARIABLES
# ============================================================

required_variables <- c(
  "Threat",
  "Deprivation",
  "age_months",
  "sex",
  "SES",
  "mode_c_pds",
  "EstimatedTotalIntraCranialVol",
  "subID",
  "scan_site"
)

missing_required <- setdiff(
  required_variables,
  names(IMAGEN_CTQ)
)

if (length(missing_required) > 0) {
  
  print(missing_required)
  
  stop(
    "Required Aim 2 model variables are missing."
  )
}


# ============================================================
# 8. COLORS
# ============================================================

# Threat:
# -1 SD = BLUE
# +1 SD = RED

THREAT_COLORS <- c(
  "-1 SD" = "#00BFC4",
  "+1 SD" = "#F8766D"
)


# Deprivation:
# -1 SD = RED
# +1 SD = BLUE

DEPRIVATION_COLORS <- c(
  "-1 SD" = "#F8766D",
  "+1 SD" = "#00BFC4"
)


# ============================================================
# 9. MRI WAVE TIMES
#
# age_months = months from baseline
# ============================================================

if ("timepoint" %in% names(IMAGEN_CTQ)) {
  
  wave_times <- IMAGEN_CTQ %>%
    filter(
      !is.na(timepoint),
      !is.na(age_months)
    ) %>%
    group_by(timepoint) %>%
    summarise(
      age_months = median(
        age_months,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(age_months)
  
} else {
  
  wave_times <- IMAGEN_CTQ %>%
    filter(
      !is.na(age_months)
    ) %>%
    mutate(
      inferred_wave = case_when(
        age_months < 30 ~ "T1",
        age_months < 80 ~ "T2",
        TRUE ~ "T3"
      )
    ) %>%
    group_by(inferred_wave) %>%
    summarise(
      age_months = median(
        age_months,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    arrange(age_months)
}


cat(
  "\nMRI wave locations:\n"
)

print(
  wave_times
)


# ============================================================
# 10. PRETTY REGION LABEL FUNCTION
# ============================================================

pretty_region_label <- function(region) {
  
  label <- region
  
  label <- gsub(
    "_volume$",
    "",
    label
  )
  
  label <- gsub(
    "^lh_",
    "Left ",
    label
  )
  
  label <- gsub(
    "^rh_",
    "Right ",
    label
  )
  
  label <- gsub(
    "_",
    " ",
    label
  )
  
  
  replacements <- c(
    
    "bankssts" =
      "Banks of Superior Temporal Sulcus",
    
    "caudalanteriorcingulate" =
      "Caudal Anterior Cingulate",
    
    "caudalmiddlefrontal" =
      "Caudal Middle Frontal",
    
    "cuneus" =
      "Cuneus",
    
    "entorhinal" =
      "Entorhinal",
    
    "fusiform" =
      "Fusiform",
    
    "inferiorparietal" =
      "Inferior Parietal",
    
    "inferiortemporal" =
      "Inferior Temporal",
    
    "isthmuscingulate" =
      "Isthmus Cingulate",
    
    "lateraloccipital" =
      "Lateral Occipital",
    
    "lateralorbitofrontal" =
      "Lateral Orbitofrontal",
    
    "lingual" =
      "Lingual",
    
    "medialorbitofrontal" =
      "Medial Orbitofrontal",
    
    "middletemporal" =
      "Middle Temporal",
    
    "parahippocampal" =
      "Parahippocampal",
    
    "paracentral" =
      "Paracentral",
    
    "parsopercularis" =
      "Pars Opercularis",
    
    "parsorbitalis" =
      "Pars Orbitalis",
    
    "parstriangularis" =
      "Pars Triangularis",
    
    "pericalcarine" =
      "Pericalcarine",
    
    "postcentral" =
      "Postcentral",
    
    "posteriorcingulate" =
      "Posterior Cingulate",
    
    "precentral" =
      "Precentral",
    
    "precuneus" =
      "Precuneus",
    
    "rostralanteriorcingulate" =
      "Rostral Anterior Cingulate",
    
    "rostralmiddlefrontal" =
      "Rostral Middle Frontal",
    
    "superiorfrontal" =
      "Superior Frontal",
    
    "superiorparietal" =
      "Superior Parietal",
    
    "superiortemporal" =
      "Superior Temporal",
    
    "supramarginal" =
      "Supramarginal",
    
    "frontalpole" =
      "Frontal Pole",
    
    "temporalpole" =
      "Temporal Pole",
    
    "transversetemporal" =
      "Transverse Temporal",
    
    "insula" =
      "Insula"
  )
  
  
  for (old in names(replacements)) {
    
    label <- gsub(
      old,
      replacements[[old]],
      label,
      ignore.case = TRUE
    )
  }
  
  
  label <- gsub(
    "Left Thalamus Proper",
    "Left Thalamus",
    label,
    fixed = TRUE
  )
  
  label <- gsub(
    "Right Thalamus Proper",
    "Right Thalamus",
    label,
    fixed = TRUE
  )
  
  label <- gsub(
    "Accumbens area",
    "Nucleus Accumbens",
    label,
    ignore.case = TRUE
  )
  
  label <- gsub(
    "Brain Stem",
    "Brainstem",
    label,
    ignore.case = TRUE
  )
  
  
  return(label)
}


# ============================================================
# 11. PREDICTION FUNCTION
#
# Covariates held at:
# SES = 0
# Pubertal status = 0
# eTIV = 0
#
# Sex centred at zero by averaging predictions from
# the two sex levels.
# ============================================================

make_predictions <- function(
    model_gam,
    model_data,
    exposure,
    exposure_value,
    age_values
) {
  
  
  sex_levels <- levels(
    model_data$sex
  )
  
  
  if (length(sex_levels) != 2) {
    
    stop(
      "Sex must contain exactly two factor levels."
    )
  }
  
  
  n_pred <- length(
    age_values
  )
  
  
  make_newdata <- function(sex_level) {
    
    newdata <- data.frame(
      
      Threat =
        if (exposure == "Threat") {
          
          rep(
            exposure_value,
            n_pred
          )
          
        } else {
          
          rep(
            0,
            n_pred
          )
        },
      
      
      Deprivation =
        if (exposure == "Deprivation") {
          
          rep(
            exposure_value,
            n_pred
          )
          
        } else {
          
          rep(
            0,
            n_pred
          )
        },
      
      
      age_months =
        age_values,
      
      sex =
        factor(
          rep(
            sex_level,
            n_pred
          ),
          levels = sex_levels
        ),
      
      SES =
        rep(
          0,
          n_pred
        ),
      
      mode_c_pds =
        rep(
          0,
          n_pred
        ),
      
      EstimatedTotalIntraCranialVol =
        rep(
          0,
          n_pred
        )
    )
    
    
    contrasts(
      newdata$sex
    ) <- contrasts(
      model_data$sex
    )
    
    
    return(
      newdata
    )
  }
  
  
  nd_sex1 <- make_newdata(
    sex_levels[1]
  )
  
  nd_sex2 <- make_newdata(
    sex_levels[2]
  )
  
  
  X1 <- predict(
    model_gam,
    newdata = nd_sex1,
    type = "lpmatrix"
  )
  
  
  X2 <- predict(
    model_gam,
    newdata = nd_sex2,
    type = "lpmatrix"
  )
  
  
  # Average sex-specific prediction matrices
  # so sex is centred at zero
  
  X <- (
    X1 +
      X2
  ) / 2
  
  
  beta_hat <- coef(
    model_gam
  )
  
  
  V <- model_gam$Vp
  
  
  fit <- as.numeric(
    X %*% beta_hat
  )
  
  
  se <- sqrt(
    rowSums(
      (X %*% V) * X
    )
  )
  
  
  output <- data.frame(
    
    age_months =
      age_values,
    
    time_years =
      age_values / 12,
    
    fit =
      fit,
    
    SE =
      se,
    
    lower =
      fit - 1.96 * se,
    
    upper =
      fit + 1.96 * se,
    
    Exposure =
      exposure,
    
    Level =
      ifelse(
        exposure_value == -1,
        "-1 SD",
        "+1 SD"
      )
  )
  
  
  return(
    output
  )
}


# ============================================================
# 12. FUNCTION FOR ONE REGION
# ============================================================

make_roi_main_effect_figure <- function(region) {
  
  
  cat(
    "\nProcessing:",
    region,
    "\n"
  )
  
  
  # ----------------------------------------------------------
  # Regional complete-case dataset
  # ----------------------------------------------------------
  
  model_data <- IMAGEN_CTQ %>%
    
    select(
      all_of(region),
      Threat,
      Deprivation,
      age_months,
      sex,
      SES,
      mode_c_pds,
      EstimatedTotalIntraCranialVol,
      subID,
      scan_site
    ) %>%
    
    rename(
      volume =
        all_of(region)
    ) %>%
    
    drop_na()
  
  
  if (nrow(model_data) == 0) {
    
    warning(
      paste(
        "No complete observations for",
        region
      )
    )
    
    return(NULL)
  }
  
  
  model_data$subID <- factor(
    model_data$subID
  )
  
  
  model_data$scan_site <- factor(
    model_data$scan_site
  )
  
  
  model_data$sex <- droplevels(
    factor(
      model_data$sex
    )
  )
  
  
  if (nlevels(model_data$sex) != 2) {
    
    warning(
      paste(
        "Skipping",
        region,
        "- sex does not have exactly two levels."
      )
    )
    
    return(NULL)
  }
  
  
  # Same Aim 2 sex contrast
  
  contrasts(
    model_data$sex
  ) <- c(
    -0.5,
    0.5
  )
  
  
  # ==========================================================
  # EXACT AIM 2 MAIN-EFFECT MODEL
  #
  # DO NOT CHANGE
  # ==========================================================
  
  model_simple <- gamm4(
    
    volume ~
      Threat +
      Deprivation +
      s(
        age_months,
        bs = "cr",
        k = 4
      ) +
      sex +
      SES +
      mode_c_pds +
      EstimatedTotalIntraCranialVol,
    
    random =
      ~(1 + age_months | subID) +
      (1 | scan_site),
    
    data =
      model_data,
    
    REML =
      FALSE
  )
  
  
  # ==========================================================
  # CONTINUOUS TIME GRID
  # ==========================================================
  
  prediction_time <- seq(
    
    min(
      model_data$age_months,
      na.rm = TRUE
    ),
    
    max(
      model_data$age_months,
      na.rm = TRUE
    ),
    
    length.out =
      250
  )
  
  
  # ==========================================================
  # THREAT PREDICTIONS
  #
  # Deprivation fixed at mean = 0
  # ==========================================================
  
  threat_pred <- bind_rows(
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Threat",
      exposure_value =
        -1,
      age_values =
        prediction_time
    ),
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Threat",
      exposure_value =
        1,
      age_values =
        prediction_time
    )
  )
  
  
  # ==========================================================
  # DEPRIVATION PREDICTIONS
  #
  # Threat fixed at mean = 0
  # ==========================================================
  
  deprivation_pred <- bind_rows(
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Deprivation",
      exposure_value =
        -1,
      age_values =
        prediction_time
    ),
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Deprivation",
      exposure_value =
        1,
      age_values =
        prediction_time
    )
  )
  
  
  # ==========================================================
  # MRI WAVE POINTS
  # ==========================================================
  
  wave_age_values <-
    wave_times$age_months
  
  
  threat_wave <- bind_rows(
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Threat",
      exposure_value =
        -1,
      age_values =
        wave_age_values
    ),
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Threat",
      exposure_value =
        1,
      age_values =
        wave_age_values
    )
  )
  
  
  deprivation_wave <- bind_rows(
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Deprivation",
      exposure_value =
        -1,
      age_values =
        wave_age_values
    ),
    
    make_predictions(
      model_gam =
        model_simple$gam,
      model_data =
        model_data,
      exposure =
        "Deprivation",
      exposure_value =
        1,
      age_values =
        wave_age_values
    )
  )
  
  
  # ==========================================================
  # FACTOR ORDERING
  # ==========================================================
  
  threat_pred$Level <- factor(
    threat_pred$Level,
    levels = c(
      "-1 SD",
      "+1 SD"
    )
  )
  
  
  threat_wave$Level <- factor(
    threat_wave$Level,
    levels = c(
      "-1 SD",
      "+1 SD"
    )
  )
  
  
  deprivation_pred$Level <- factor(
    deprivation_pred$Level,
    levels = c(
      "-1 SD",
      "+1 SD"
    )
  )
  
  
  deprivation_wave$Level <- factor(
    deprivation_wave$Level,
    levels = c(
      "-1 SD",
      "+1 SD"
    )
  )
  
  
  # ==========================================================
  # Y AXIS FOR THREAT PANEL
  # ==========================================================
  
  y_min <- min(
    threat_pred$lower,
    na.rm = TRUE
  )
  
  
  y_max <- max(
    threat_pred$upper,
    na.rm = TRUE
  )
  
  
  y_padding <- 0.05 * (
    y_max -
      y_min
  )
  
  
  if (
    !is.finite(y_padding) ||
    y_padding == 0
  ) {
    
    y_padding <- 0.05
  }
  
  
  y_limits <- c(
    y_min - y_padding,
    y_max + y_padding
  )
  
  
  # ==========================================================
  # THREAT FIGURE
  #
  # -1 SD = BLUE
  # +1 SD = RED
  # ==========================================================
  
  p_threat <- ggplot(
    
    threat_pred,
    
    aes(
      x =
        time_years,
      y =
        fit,
      colour =
        Level,
      fill =
        Level
    )
    
  ) +
    
    geom_ribbon(
      
      aes(
        ymin =
          lower,
        ymax =
          upper
      ),
      
      alpha =
        0.13,
      
      colour =
        NA
    ) +
    
    geom_line(
      linewidth =
        0.9
    ) +
    
    geom_point(
      
      data =
        threat_wave,
      
      aes(
        x =
          time_years,
        y =
          fit,
        colour =
          Level
      ),
      
      inherit.aes =
        FALSE,
      
      size =
        1.8
    ) +
    
    scale_colour_manual(
      values =
        THREAT_COLORS,
      breaks =
        c(
          "-1 SD",
          "+1 SD"
        )
    ) +
    
    scale_fill_manual(
      values =
        THREAT_COLORS,
      breaks =
        c(
          "-1 SD",
          "+1 SD"
        )
    ) +
    
    coord_cartesian(
      ylim =
        y_limits
    ) +
    
    labs(
      title =
        "Threat",
      x =
        "Time from baseline (years)",
      y =
        "Standardized regional volume",
      colour =
        NULL,
      fill =
        NULL
    ) +
    
    theme_classic(
      base_size =
        11,
      base_family =
        FONT_FAMILY
    ) +
    
    theme(
      
      plot.title =
        element_text(
          family =
            FONT_FAMILY,
          hjust =
            0.5,
          face =
            "bold"
        ),
      
      legend.position =
        "top",
      
      legend.key.width =
        unit(
          1.2,
          "cm"
        ),
      
      axis.title =
        element_text(
          family =
            FONT_FAMILY,
          face =
            "bold"
        ),
      
      axis.text =
        element_text(
          family =
            FONT_FAMILY
        ),
      
      legend.text =
        element_text(
          family =
            FONT_FAMILY
        )
    )
  
  
  # ==========================================================
  # DEPRIVATION FIGURE
  #
  # -1 SD = RED
  # +1 SD = BLUE
  # ==========================================================
  
  p_deprivation <- ggplot(
    
    deprivation_pred,
    
    aes(
      x =
        time_years,
      y =
        fit,
      colour =
        Level,
      fill =
        Level
    )
    
  ) +
    
    geom_ribbon(
      
      aes(
        ymin =
          lower,
        ymax =
          upper
      ),
      
      alpha =
        0.13,
      
      colour =
        NA
    ) +
    
    geom_line(
      linewidth =
        0.9
    ) +
    
    geom_point(
      
      data =
        deprivation_wave,
      
      aes(
        x =
          time_years,
        y =
          fit,
        colour =
          Level
      ),
      
      inherit.aes =
        FALSE,
      
      size =
        1.8
    ) +
    
    scale_colour_manual(
      values =
        DEPRIVATION_COLORS,
      breaks =
        c(
          "-1 SD",
          "+1 SD"
        )
    ) +
    
    scale_fill_manual(
      values =
        DEPRIVATION_COLORS,
      breaks =
        c(
          "-1 SD",
          "+1 SD"
        )
    ) +
    
    coord_cartesian(
      ylim =
        y_limits
    ) +
    
    labs(
      title =
        "Deprivation",
      x =
        "Time from baseline (years)",
      y =
        NULL,
      colour =
        NULL,
      fill =
        NULL
    ) +
    
    theme_classic(
      base_size =
        11,
      base_family =
        FONT_FAMILY
    ) +
    
    theme(
      
      plot.title =
        element_text(
          family =
            FONT_FAMILY,
          hjust =
            0.5,
          face =
            "bold"
        ),
      
      legend.position =
        "top",
      
      legend.key.width =
        unit(
          1.2,
          "cm"
        ),
      
      axis.title =
        element_text(
          family =
            FONT_FAMILY,
          face =
            "bold"
        ),
      
      axis.text =
        element_text(
          family =
            FONT_FAMILY
        ),
      
      legend.text =
        element_text(
          family =
            FONT_FAMILY
        )
    )
  
  
  # ==========================================================
  # THREAT-ONLY FIGURE
  # ==========================================================
  
  combined_plot <- (
    p_threat
  ) +
    
    plot_annotation(
      
      title =
        pretty_region_label(
          region
        ),
      
      theme =
        theme(
          
          text =
            element_text(
              family =
                FONT_FAMILY
            ),
          
          plot.title =
            element_text(
              family =
                FONT_FAMILY,
              hjust =
                0.5,
              face =
                "bold",
              size =
                12
            )
        )
    )
  
  
  # ==========================================================
  # SAVE INDIVIDUAL ROI
  # ==========================================================
  
  safe_region <- gsub(
    "[^A-Za-z0-9_]+",
    "_",
    region
  )
  
  
  png_file <- file.path(
    
    INDIVIDUAL_DIR,
    
    paste0(
      safe_region,
      "_MainEffects.png"
    )
  )
  
  
  pdf_file <- file.path(
    
    INDIVIDUAL_DIR,
    
    paste0(
      safe_region,
      "_MainEffects.pdf"
    )
  )
  
  
  ggsave(
    filename =
      png_file,
    plot =
      combined_plot,
    width =
      9,
    height =
      4.6,
    units =
      "in",
    dpi =
      600,
    bg =
      "white"
  )
  
  
  ggsave(
    filename =
      pdf_file,
    plot =
      combined_plot,
    device =
      cairo_pdf,
    width =
      9,
    height =
      4.6,
    units =
      "in",
    bg =
      "white"
  )
  
  
  return(
    combined_plot
  )
}


# ============================================================
# 13. GENERATE ALL 83 REGIONAL FIGURES
# ============================================================

roi_plot_list <- list()


for (region in DVlist_all) {
  
  
  this_plot <- tryCatch(
    
    make_roi_main_effect_figure(
      region
    ),
    
    error = function(e) {
      
      warning(
        paste0(
          "Figure failed for ",
          region,
          ": ",
          conditionMessage(e)
        )
      )
      
      return(NULL)
    }
  )
  
  
  if (!is.null(this_plot)) {
    
    roi_plot_list[[region]] <-
      this_plot
  }
}


cat(
  "\nSuccessfully generated:",
  length(roi_plot_list),
  "of",
  length(DVlist_all),
  "ROI figures.\n"
)


# ============================================================
# 14. MULTI-PANEL SUPPLEMENTARY PAGES
#
# 4 ROIs PER PAGE
# ============================================================

plots_per_page <- 4


n_plots <- length(
  roi_plot_list
)


n_pages <- ceiling(
  n_plots /
    plots_per_page
)


plot_names <- names(
  roi_plot_list
)


for (page_i in seq_len(n_pages)) {
  
  
  start_i <- (
    page_i - 1
  ) * plots_per_page + 1
  
  
  end_i <- min(
    page_i * plots_per_page,
    n_plots
  )
  
  
  page_names <- plot_names[
    start_i:end_i
  ]
  
  
  page_plots <- roi_plot_list[
    page_names
  ]
  
  
  page_plot <- wrap_plots(
    page_plots,
    ncol = 1
  )
  
  
  ggsave(
    
    filename =
      file.path(
        PAGE_DIR,
        sprintf(
          "Aim2_MainEffects_Page_%02d.png",
          page_i
        )
      ),
    
    plot =
      page_plot,
    
    width =
      9,
    
    height =
      16,
    
    units =
      "in",
    
    dpi =
      600,
    
    bg =
      "white"
  )
}


# ============================================================
# 15. ONE MULTI-PAGE PDF WITH ALL REGIONS
#
# cairo_pdf used to preserve Times New Roman
# ============================================================

all_regions_pdf <- file.path(
  FIGURE_DIR,
  "Aim2_MainEffects_All83_Regions.pdf"
)


cairo_pdf(
  all_regions_pdf,
  width = 9,
  height = 16,
  onefile = TRUE,
  family = FONT_FAMILY
)


for (page_i in seq_len(n_pages)) {
  
  
  start_i <- (
    page_i - 1
  ) * plots_per_page + 1
  
  
  end_i <- min(
    page_i * plots_per_page,
    n_plots
  )
  
  
  page_names <- plot_names[
    start_i:end_i
  ]
  
  
  page_plots <- roi_plot_list[
    page_names
  ]
  
  
  page_plot <- wrap_plots(
    page_plots,
    ncol = 1
  )
  
  
  print(
    page_plot
  )
}


dev.off()


# ============================================================
# 16. FINISHED
# ============================================================

cat(
  "\n============================================\n",
  "AIM 2 MAIN-EFFECT FIGURES COMPLETE\n",
  "============================================\n"
)


cat(
  "\nFont:\n",
  "Times New Roman\n"
)


cat(
  "\nIndividual figures saved to:\n",
  INDIVIDUAL_DIR,
  "\n"
)


cat(
  "\nMulti-panel pages saved to:\n",
  PAGE_DIR,
  "\n"
)


cat(
  "\nCombined all-regions PDF saved to:\n",
  all_regions_pdf,
  "\n"
)

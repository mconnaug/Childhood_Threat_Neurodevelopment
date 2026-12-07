# ============================================================
# MANUSCRIPT AIM 1: regional neuroanatomical associations of threat
# 83 regional volumes (68 DK cortical, 14 subcortical, brainstem)
# 
# Main effects and covariates: additive model (model_simple)
# Threat x time tests: interaction model (model_complex)
# BH-FDR separately across 83 main-effect and 83 interaction tests
# 
# Requires 00_setup_and_preprocessing.R in the same session.
# Section labels below say "Aim 2" (the original analysis numbering).
# Output: Aim2_GAMM_results/Aim2_All83_CTQ_Table_Source.csv is the
# source of the "Aim 1" sheet in the supplementary workbook.
# ============================================================

# ============================================================
# 1. 68 DESIKAN-KILLIANY CORTICAL VOLUMES
# ============================================================

DVlist <- c(
  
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
# 2. 14 SUBCORTICAL REGIONS + BRAINSTEM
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
# 10. ALL 83 REGIONS
# ============================================================

DVlist_all <- c(
  DVlist,
  subcortical_DVlist
)


cat(
  "\nCortical regions:",
  length(
    DVlist
  ),
  "\n"
)


cat(
  "Total regions:",
  length(
    DVlist_all
  ),
  "\n"
)


if (
  length(
    DVlist_all
  ) != 83
) {
  
  stop(
    "Expected exactly 83 regions."
  )
}


# ============================================================
# 11. CHECK VARIABLES EXIST
# ============================================================

missing_regions <- setdiff(
  DVlist_all,
  names(
    IMAGEN_CTQ
  )
)


if (
  length(
    missing_regions
  ) > 0
) {
  
  print(
    missing_regions
  )
  
  stop(
    "Regional variables are missing."
  )
}


# ============================================================
# 12. STANDARDIZE REGIONAL VOLUMES
# ============================================================

for (
  dv in DVlist_all
) {
  
  IMAGEN_CTQ[[dv]] <- as.numeric(
    scale(
      IMAGEN_CTQ[[dv]]
    )
  )
  
}


# ============================================================
# 13. REMOVE REGIONAL VALUES > 3 SD
# ============================================================

for (
  dv in DVlist_all
) {
  
  region_mean <- mean(
    IMAGEN_CTQ[[dv]],
    na.rm = TRUE
  )
  
  
  region_sd <- sd(
    IMAGEN_CTQ[[dv]],
    na.rm = TRUE
  )
  
  
  IMAGEN_CTQ[[dv]][
    
    IMAGEN_CTQ[[dv]] <
      region_mean -
      3 * region_sd |
      
      IMAGEN_CTQ[[dv]] >
      region_mean +
      3 * region_sd
    
  ] <- NA
  
}


# ============================================================
# 14. DEFINE COMMON TRAJECTORY PERIOD
#
# age_months = months since baseline
#
# Start = baseline (0 months)
# End   = median timing of T3
#
# Using the SAME interval for every region means the signed
# trajectory maps are directly comparable across regions.
# ============================================================

TRAJECTORY_START <- 0


TRAJECTORY_END <- median(
  IMAGEN_CTQ$age_months[
    IMAGEN_CTQ$timepoint == 3
  ],
  na.rm = TRUE
)


cat(
  "\nTrajectory interval:",
  TRAJECTORY_START,
  "to",
  round(
    TRAJECTORY_END,
    2
  ),
  "months\n"
)


# ============================================================
# 15. FUNCTION:
# EXTRACT SIGNED TRAJECTORY CHANGE
#
# This calculates how much the association between a 1-SD
# increase in Threat / Deprivation changes between baseline
# and typical T3.
#
# Positive:
#   adversity association becomes more positive over age
#
# Negative:
#   adversity association becomes more negative over age
# ============================================================

get_trajectory_change <- function(
    model,
    model_data,
    exposure,
    start_age,
    end_age
) {
  
  
  sex_level <- levels(
    model_data$sex
  )[1]
  
  
  newdata <- data.frame(
    
    age_months = c(
      start_age,
      end_age
    ),
    
    Threat = c(
      0,
      0
    ),
    
    Deprivation = c(
      0,
      0
    ),
    
    sex = factor(
      rep(
        sex_level,
        2
      ),
      levels = levels(
        model_data$sex
      )
    ),
    
    SES = c(
      0,
      0
    ),
    
    mode_c_pds = c(
      0,
      0
    ),
    
    EstimatedTotalIntraCranialVol = c(
      0,
      0
    )
    
  )
  
  
  # 1-SD increase in exposure
  
  newdata[[exposure]] <- 1
  
  
  term_predictions <- predict(
    model$gam,
    newdata = newdata,
    type = "terms"
  )
  
  
  smooth_name <- paste0(
    "s(age_months):",
    exposure
  )
  
  
  if (
    !(smooth_name %in%
      colnames(
        term_predictions
      ))
  ) {
    
    stop(
      paste(
        "Could not find trajectory term:",
        smooth_name
      )
    )
  }
  
  
  trajectory_effect <- term_predictions[
    ,
    smooth_name
  ]
  
  
  trajectory_change <-
    trajectory_effect[2] -
    trajectory_effect[1]
  
  
  return(
    as.numeric(
      trajectory_change
    )
  )
}


# ============================================================
# 16. INITIALISE RESULTS
# ============================================================

results <- data.frame()


# ============================================================
# 17. RUN SIMPLE + TRAJECTORY GAMM FOR EACH REGION
# ============================================================

for (
  dv in DVlist_all
) {
  
  
  cat(
    "\n======================================\n"
  )
  
  cat(
    "Running:",
    dv,
    "\n"
  )
  
  cat(
    "======================================\n"
  )
  
  
  # ----------------------------------------------------------
  # COMPLETE-CASE DATA
  # ----------------------------------------------------------
  
  model_data <- IMAGEN_CTQ %>%
    dplyr::select(
      all_of(
        dv
      ),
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
    tidyr::drop_na()
  
  
  names(
    model_data
  )[1] <- "volume"
  
  
  model_data$subID <- factor(
    model_data$subID
  )
  
  
  model_data$scan_site <- factor(
    model_data$scan_site
  )
  
  
  # ----------------------------------------------------------
  # MODEL 1
  #
  # Constant Threat / Deprivation association across age
  # ----------------------------------------------------------
  
  model_simple <- gamm4(volume ~ Threat + Deprivation + s(age_months, bs = "cr", k = 4) + sex + SES + mode_c_pds + EstimatedTotalIntraCranialVol, random = ~(1 + age_months | subID) + (1 | scan_site), data = model_data, REML = FALSE)
  
  
  # ----------------------------------------------------------
  # MODEL 2
  #
  # Threat and Deprivation allowed to alter developmental
  # trajectories
  # ----------------------------------------------------------
  
  model_complex <- gamm4(volume ~ Threat + Deprivation + s(age_months, bs = "cr", k = 4) + s(age_months, by = Threat, bs = "cr", k = 4, pc = 0) + s(age_months, by = Deprivation, bs = "cr", k = 4, pc = 0) + sex + SES + mode_c_pds + EstimatedTotalIntraCranialVol, random = ~(1 + age_months | subID) + (1 | scan_site), data = model_data, REML = FALSE)
  
  
  # ----------------------------------------------------------
  # SUMMARIES
  # ----------------------------------------------------------
  
  simple_summary <- summary(
    model_simple$gam
  )
  
  
  complex_summary <- summary(
    model_complex$gam
  )
  
  
  # ----------------------------------------------------------
  # AIC
  # ----------------------------------------------------------
  
  AIC_simple <- AIC(
    model_simple$mer
  )
  
  
  AIC_complex <- AIC(
    model_complex$mer
  )
  
  
  delta_AIC <-
    AIC_complex -
    AIC_simple
  
  
  preferred_model <- ifelse(
    AIC_complex <
      AIC_simple,
    "complex",
    "simple"
  )
  
  
  # ----------------------------------------------------------
  # SIMPLE-MODEL THREAT EFFECT
  # ----------------------------------------------------------
  
  threat_simple <- simple_summary$p.table[
    "Threat",
  ]
  
  
  # ----------------------------------------------------------
  # SIMPLE-MODEL DEPRIVATION EFFECT
  # ----------------------------------------------------------
  
  deprivation_simple <- simple_summary$p.table[
    "Deprivation",
  ]
  
  
  # ----------------------------------------------------------
  # SIMPLE-MODEL INTERCEPT + COVARIATES
  #
  # TABLE EXTRACTION ONLY — DOES NOT ALTER THE MODEL
  # ----------------------------------------------------------
  
  intercept_simple <- simple_summary$p.table[
    "(Intercept)",
  ]
  
  
  sex_simple <- simple_summary$p.table[
    "sex1",
  ]
  
  
  SES_simple <- simple_summary$p.table[
    "SES",
  ]
  
  
  puberty_simple <- simple_summary$p.table[
    "mode_c_pds",
  ]
  
  
  eTIV_simple <- simple_summary$p.table[
    "EstimatedTotalIntraCranialVol",
  ]
  
  
  # ----------------------------------------------------------
  # COMPLEX-MODEL BASELINE THREAT EFFECT
  # ----------------------------------------------------------
  
  threat_complex <- complex_summary$p.table[
    "Threat",
  ]
  
  
  # ----------------------------------------------------------
  # COMPLEX-MODEL BASELINE DEPRIVATION EFFECT
  # ----------------------------------------------------------
  
  deprivation_complex <- complex_summary$p.table[
    "Deprivation",
  ]
  
  
  # ----------------------------------------------------------
  # TRAJECTORY SMOOTH TABLE
  # ----------------------------------------------------------
  
  smooth_table <- complex_summary$s.table
  
  
  threat_trajectory <- smooth_table[
    "s(age_months):Threat",
  ]
  
  
  deprivation_trajectory <- smooth_table[
    "s(age_months):Deprivation",
  ]
  
  
  age_trajectory <- smooth_table[
    "s(age_months)",
  ]
  
  
  # ----------------------------------------------------------
  # SIGNED TRAJECTORY MAP
  #
  # Change in 1-SD exposure effect from baseline to T3
  # ----------------------------------------------------------
  
  trajectory_change_threat <-
    get_trajectory_change(
      model = model_complex,
      model_data = model_data,
      exposure = "Threat",
      start_age = TRAJECTORY_START,
      end_age = TRAJECTORY_END
    )
  
  
  trajectory_change_deprivation <-
    get_trajectory_change(
      model = model_complex,
      model_data = model_data,
      exposure = "Deprivation",
      start_age = TRAJECTORY_START,
      end_age = TRAJECTORY_END
    )
  
  
  # ----------------------------------------------------------
  # RANDOM-EFFECT SINGULARITY CHECKS
  # ----------------------------------------------------------
  
  singular_simple <- lme4::isSingular(
    model_simple$mer,
    tol = 1e-4
  )
  
  
  singular_complex <- lme4::isSingular(
    model_complex$mer,
    tol = 1e-4
  )
  
  
  # ----------------------------------------------------------
  # SAVE REGION
  # ----------------------------------------------------------
  
  results <- rbind(
    
    results,
    
    data.frame(
      
      region = dv,
      
      n_observations =
        nrow(
          model_data
        ),
      
      n_participants =
        length(
          unique(
            model_data$subID
          )
        ),
      
      
      # ======================================================
      # MODEL FIT
      # ======================================================
      
      AIC_simple =
        AIC_simple,
      
      AIC_complex =
        AIC_complex,
      
      delta_AIC =
        delta_AIC,
      
      preferred_model =
        preferred_model,
      
      singular_simple =
        singular_simple,
      
      singular_complex =
        singular_complex,
      
      
      # ======================================================
      # SIMPLE MODEL: INTERCEPT
      # ======================================================
      
      beta_intercept_simple =
        intercept_simple[
          "Estimate"
        ],
      
      SE_intercept_simple =
        intercept_simple[
          "Std. Error"
        ],
      
      t_intercept_simple =
        intercept_simple[
          "t value"
        ],
      
      p_intercept_simple =
        intercept_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # SIMPLE MODEL: THREAT
      # ======================================================
      
      beta_threat_simple =
        threat_simple[
          "Estimate"
        ],
      
      SE_threat_simple =
        threat_simple[
          "Std. Error"
        ],
      
      t_threat_simple =
        threat_simple[
          "t value"
        ],
      
      p_threat_simple =
        threat_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # SIMPLE MODEL: DEPRIVATION
      # ======================================================
      
      beta_deprivation_simple =
        deprivation_simple[
          "Estimate"
        ],
      
      SE_deprivation_simple =
        deprivation_simple[
          "Std. Error"
        ],
      
      t_deprivation_simple =
        deprivation_simple[
          "t value"
        ],
      
      p_deprivation_simple =
        deprivation_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # SIMPLE MODEL: SEX
      # ======================================================
      
      beta_sex_simple =
        sex_simple[
          "Estimate"
        ],
      
      SE_sex_simple =
        sex_simple[
          "Std. Error"
        ],
      
      t_sex_simple =
        sex_simple[
          "t value"
        ],
      
      p_sex_simple =
        sex_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # SIMPLE MODEL: SES
      # ======================================================
      
      beta_SES_simple =
        SES_simple[
          "Estimate"
        ],
      
      SE_SES_simple =
        SES_simple[
          "Std. Error"
        ],
      
      t_SES_simple =
        SES_simple[
          "t value"
        ],
      
      p_SES_simple =
        SES_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # SIMPLE MODEL: PUBERTAL STATUS
      # ======================================================
      
      beta_puberty_simple =
        puberty_simple[
          "Estimate"
        ],
      
      SE_puberty_simple =
        puberty_simple[
          "Std. Error"
        ],
      
      t_puberty_simple =
        puberty_simple[
          "t value"
        ],
      
      p_puberty_simple =
        puberty_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # SIMPLE MODEL: eTIV
      # ======================================================
      
      beta_eTIV_simple =
        eTIV_simple[
          "Estimate"
        ],
      
      SE_eTIV_simple =
        eTIV_simple[
          "Std. Error"
        ],
      
      t_eTIV_simple =
        eTIV_simple[
          "t value"
        ],
      
      p_eTIV_simple =
        eTIV_simple[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # COMPLEX MODEL:
      # BASELINE-ANCHORED THREAT
      # ======================================================
      
      beta_threat_baseline =
        threat_complex[
          "Estimate"
        ],
      
      SE_threat_baseline =
        threat_complex[
          "Std. Error"
        ],
      
      t_threat_baseline =
        threat_complex[
          "t value"
        ],
      
      p_threat_baseline =
        threat_complex[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # COMPLEX MODEL:
      # BASELINE-ANCHORED DEPRIVATION
      # ======================================================
      
      beta_deprivation_baseline =
        deprivation_complex[
          "Estimate"
        ],
      
      SE_deprivation_baseline =
        deprivation_complex[
          "Std. Error"
        ],
      
      t_deprivation_baseline =
        deprivation_complex[
          "t value"
        ],
      
      p_deprivation_baseline =
        deprivation_complex[
          "Pr(>|t|)"
        ],
      
      
      # ======================================================
      # AGE TRAJECTORY
      # ======================================================
      
      edf_age =
        age_trajectory[
          "edf"
        ],
      
      Ref_df_age =
        age_trajectory[
          "Ref.df"
        ],
      
      F_age =
        age_trajectory[
          "F"
        ],
      
      p_age =
        age_trajectory[
          "p-value"
        ],
      
      
      # ======================================================
      # THREAT x AGE TRAJECTORY
      # ======================================================
      
      edf_threat_trajectory =
        threat_trajectory[
          "edf"
        ],
      
      Ref_df_threat_trajectory =
        threat_trajectory[
          "Ref.df"
        ],
      
      F_threat_trajectory =
        threat_trajectory[
          "F"
        ],
      
      p_threat_trajectory =
        threat_trajectory[
          "p-value"
        ],
      
      trajectory_change_threat =
        trajectory_change_threat,
      
      
      # ======================================================
      # DEPRIVATION x AGE TRAJECTORY
      # ======================================================
      
      edf_deprivation_trajectory =
        deprivation_trajectory[
          "edf"
        ],
      
      Ref_df_deprivation_trajectory =
        deprivation_trajectory[
          "Ref.df"
        ],
      
      F_deprivation_trajectory =
        deprivation_trajectory[
          "F"
        ],
      
      p_deprivation_trajectory =
        deprivation_trajectory[
          "p-value"
        ],
      
      trajectory_change_deprivation =
        trajectory_change_deprivation
      
    )
    
  )
  
}


# ============================================================
# 18. CHECK ALL 83 MODELS COMPLETED
# ============================================================

if (
  nrow(
    results
  ) != 83
) {
  
  stop(
    "Expected exactly 83 regional results."
  )
}


cat(
  "\nAll 83 regional models completed.\n"
)


# ============================================================
# 19. REGION TYPE
# ============================================================

results <- results %>%
  dplyr::mutate(
    
    structure =
      case_when(
        
        grepl(
          "^lh_|^rh_",
          region
        ) ~ "cortex",
        
        region ==
          "Brain.Stem" ~
          "brainstem",
        
        TRUE ~
          "subcortex"
        
      )
    
  )


# ============================================================
# 20. FDR CORRECTION
#
# Separate hypothesis families:
#
# 83 Threat main effects
# 83 Deprivation main effects
# 83 Threat x age trajectory effects
# 83 Deprivation x age trajectory effects
# ============================================================

results$p_FDR_threat_main <- p.adjust(
  results$p_threat_simple,
  method = "fdr"
)


results$p_FDR_deprivation_main <- p.adjust(
  results$p_deprivation_simple,
  method = "fdr"
)


results$p_FDR_threat_trajectory <- p.adjust(
  results$p_threat_trajectory,
  method = "fdr"
)


results$p_FDR_deprivation_trajectory <- p.adjust(
  results$p_deprivation_trajectory,
  method = "fdr"
)


# ============================================================
# 21. OUTPUT DIRECTORY
# ============================================================

OUTPUT_DIR <-
  "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA/Aim2_GAMM_results"


dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 22. SAVE COMPLETE 83-REGION RESULTS
# ============================================================

write.csv(
  results,
  file.path(
    OUTPUT_DIR,
    "Aim2_All83_CTQ_DevelopmentalTrajectory_GAMM.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 22B. SAVE TABLE-SOURCE FILE
#
# Uses the EXACT EXISTING AIM 2 METRICS:
#   - Main effects + covariates from model_simple
#   - Developmental trajectory tests from model_complex
#   - Existing FDR corrections unchanged
#
# This block does NOT refit or alter any model.
# ============================================================

Aim2_table_source <- results %>%
  dplyr::select(
    
    region,
    structure,
    
    beta_intercept_simple,
    SE_intercept_simple,
    t_intercept_simple,
    p_intercept_simple,
    
    beta_threat_simple,
    SE_threat_simple,
    t_threat_simple,
    p_threat_simple,
    p_FDR_threat_main,
    
    beta_deprivation_simple,
    SE_deprivation_simple,
    t_deprivation_simple,
    p_deprivation_simple,
    p_FDR_deprivation_main,
    
    beta_sex_simple,
    SE_sex_simple,
    t_sex_simple,
    p_sex_simple,
    
    beta_SES_simple,
    SE_SES_simple,
    t_SES_simple,
    p_SES_simple,
    
    beta_puberty_simple,
    SE_puberty_simple,
    t_puberty_simple,
    p_puberty_simple,
    
    beta_eTIV_simple,
    SE_eTIV_simple,
    t_eTIV_simple,
    p_eTIV_simple,
    
    edf_age,
    Ref_df_age,
    F_age,
    p_age,
    
    edf_threat_trajectory,
    Ref_df_threat_trajectory,
    F_threat_trajectory,
    p_threat_trajectory,
    p_FDR_threat_trajectory,
    
    edf_deprivation_trajectory,
    Ref_df_deprivation_trajectory,
    F_deprivation_trajectory,
    p_deprivation_trajectory,
    p_FDR_deprivation_trajectory,
    
    n_observations,
    n_participants
  )


write.csv(
  Aim2_table_source,
  file.path(
    OUTPUT_DIR,
    "Aim2_All83_CTQ_Table_Source.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 23. SAVE THREAT TRAJECTORY MAP
#
# THIS IS AN AIM 3 INPUT
# ============================================================

Threat_trajectory_map <- results %>%
  dplyr::select(
    
    region,
    structure,
    
    F_threat_trajectory,
    p_threat_trajectory,
    p_FDR_threat_trajectory,
    
    trajectory_change_threat,
    
    AIC_simple,
    AIC_complex,
    delta_AIC,
    preferred_model,
    
    n_observations,
    n_participants
    
  )


write.csv(
  Threat_trajectory_map,
  file.path(
    OUTPUT_DIR,
    "Aim2_83Region_Threat_Trajectory_Map.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 24. SAVE DEPRIVATION TRAJECTORY MAP
#
# THIS IS AN AIM 3 INPUT
# ============================================================

Deprivation_trajectory_map <- results %>%
  dplyr::select(
    
    region,
    structure,
    
    F_deprivation_trajectory,
    p_deprivation_trajectory,
    p_FDR_deprivation_trajectory,
    
    trajectory_change_deprivation,
    
    AIC_simple,
    AIC_complex,
    delta_AIC,
    preferred_model,
    
    n_observations,
    n_participants
    
  )


write.csv(
  Deprivation_trajectory_map,
  file.path(
    OUTPUT_DIR,
    "Aim2_83Region_Deprivation_Trajectory_Map.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 25. SIGNIFICANT THREAT TRAJECTORIES
# ============================================================

significant_threat_trajectory <- results %>%
  
  dplyr::filter(
    p_FDR_threat_trajectory <
      0.05
  ) %>%
  
  dplyr::arrange(
    p_FDR_threat_trajectory
  )


write.csv(
  significant_threat_trajectory,
  file.path(
    OUTPUT_DIR,
    "Aim2_FDR_Significant_Threat_Trajectories.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 26. SIGNIFICANT DEPRIVATION TRAJECTORIES
# ============================================================

significant_deprivation_trajectory <- results %>%
  
  dplyr::filter(
    p_FDR_deprivation_trajectory <
      0.05
  ) %>%
  
  dplyr::arrange(
    p_FDR_deprivation_trajectory
  )


write.csv(
  significant_deprivation_trajectory,
  file.path(
    OUTPUT_DIR,
    "Aim2_FDR_Significant_Deprivation_Trajectories.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 27. PRINT THREAT TRAJECTORY RESULTS
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "FDR-SIGNIFICANT THREAT x AGE REGIONS\n"
)

cat(
  "======================================\n"
)


print(
  
  significant_threat_trajectory %>%
    
    dplyr::select(
      
      region,
      
      F_threat_trajectory,
      
      p_threat_trajectory,
      
      p_FDR_threat_trajectory,
      
      trajectory_change_threat,
      
      preferred_model
      
    )
  
)


# ============================================================
# 28. PRINT DEPRIVATION TRAJECTORY RESULTS
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "FDR-SIGNIFICANT DEPRIVATION x AGE REGIONS\n"
)

cat(
  "======================================\n"
)


print(
  
  significant_deprivation_trajectory %>%
    
    dplyr::select(
      
      region,
      
      F_deprivation_trajectory,
      
      p_deprivation_trajectory,
      
      p_FDR_deprivation_trajectory,
      
      trajectory_change_deprivation,
      
      preferred_model
      
    )
  
)


# ============================================================
# 29. TOP 10 THREAT TRAJECTORY EFFECTS
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "TOP 10 THREAT x AGE EFFECTS\n"
)

cat(
  "======================================\n"
)


print(
  
  results %>%
    
    dplyr::arrange(
      p_threat_trajectory
    ) %>%
    
    dplyr::select(
      
      region,
      
      F_threat_trajectory,
      
      p_threat_trajectory,
      
      p_FDR_threat_trajectory,
      
      trajectory_change_threat,
      
      delta_AIC
      
    ) %>%
    
    head(
      10
    )
  
)


# ============================================================
# 30. TOP 10 DEPRIVATION TRAJECTORY EFFECTS
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "TOP 10 DEPRIVATION x AGE EFFECTS\n"
)

cat(
  "======================================\n"
)


print(
  
  results %>%
    
    dplyr::arrange(
      p_deprivation_trajectory
    ) %>%
    
    dplyr::select(
      
      region,
      
      F_deprivation_trajectory,
      
      p_deprivation_trajectory,
      
      p_FDR_deprivation_trajectory,
      
      trajectory_change_deprivation,
      
      delta_AIC
      
    ) %>%
    
    head(
      10
    )
  
)


# ============================================================
# 31. CHECK SINGULAR MODELS
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "SINGULAR MODEL CHECK\n"
)

cat(
  "======================================\n"
)


cat(
  "Simple models singular:",
  sum(
    results$singular_simple
  ),
  "\n"
)


cat(
  "Complex models singular:",
  sum(
    results$singular_complex
  ),
  "\n"
)


# ============================================================
# 32. MODEL SELECTION SUMMARY
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "MODEL SELECTION\n"
)

cat(
  "======================================\n"
)


print(
  table(
    results$preferred_model
  )
)


# ============================================================
# 33. FINAL SUMMARY
# ============================================================

cat(
  "\n======================================\n"
)

cat(
  "AIM 2 COMPLETE\n"
)

cat(
  "======================================\n"
)


cat(
  "\nRegions analysed:",
  nrow(
    results
  ),
  "\n"
)


cat(
  "FDR-significant Threat x age regions:",
  nrow(
    significant_threat_trajectory
  ),
  "\n"
)


cat(
  "FDR-significant Deprivation x age regions:",
  nrow(
    significant_deprivation_trajectory
  ),
  "\n"
)


cat(
  "\nMain results file:\n"
)


cat(
  file.path(
    OUTPUT_DIR,
    "Aim2_All83_CTQ_DevelopmentalTrajectory_GAMM.csv"
  ),
  "\n"
)


cat(
  "\nThreat trajectory map:\n"
)


cat(
  file.path(
    OUTPUT_DIR,
    "Aim2_83Region_Threat_Trajectory_Map.csv"
  ),
  "\n"
)


cat(
  "\nDeprivation trajectory map:\n"
)


cat(
  file.path(
    OUTPUT_DIR,
    "Aim2_83Region_Deprivation_Trajectory_Map.csv"
  ),
  "\n"
)

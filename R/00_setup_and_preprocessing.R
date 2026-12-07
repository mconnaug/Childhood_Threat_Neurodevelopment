# ============================================================
# Childhood Threat and the Developing Brain
# STEP 00: load data, QC exclusions, participant-level standardisation
# 
# Run first. Creates the analysis-ready IMAGEN_CTQ object used by
# every later R script, which must run in the same R session
# (see run_all.R).
# 
# NOTE: in the code, "Deprivation" is the CTQ neglect composite
# (emotional + physical neglect), reported as "neglect" in the paper.
# age_months = months since the baseline (age-14) scan.
# ============================================================

library(gamm4)
library(mgcv)
library(lme4)
library(dplyr)
library(tidyr)


# ============================================================
# LOAD DATA
# ============================================================

IMAGEN_CTQ <- read.csv(
  "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA/IMAGEN_MASTER_CTQ.csv",
  na.strings = c(".", "NA", "N/A", ""),
  stringsAsFactors = FALSE
)

names(IMAGEN_CTQ) <- make.names(names(IMAGEN_CTQ))


# ============================================================
# FORMAT VARIABLES
# ============================================================

IMAGEN_CTQ$timepoint <- as.numeric(as.character(IMAGEN_CTQ$timepoint))
IMAGEN_CTQ$age_months <- as.numeric(IMAGEN_CTQ$age_months)
IMAGEN_CTQ$age_years <- as.numeric(IMAGEN_CTQ$age_years)

IMAGEN_CTQ$Threat <- as.numeric(IMAGEN_CTQ$Threat)
IMAGEN_CTQ$Deprivation <- as.numeric(IMAGEN_CTQ$Deprivation)

IMAGEN_CTQ$sebdtot <- as.numeric(IMAGEN_CTQ$sebdtot)
IMAGEN_CTQ$semotion <- as.numeric(IMAGEN_CTQ$semotion)
IMAGEN_CTQ$sconduct <- as.numeric(IMAGEN_CTQ$sconduct)
IMAGEN_CTQ$shyper <- as.numeric(IMAGEN_CTQ$shyper)
IMAGEN_CTQ$speer <- as.numeric(IMAGEN_CTQ$speer)
IMAGEN_CTQ$sprosoc <- as.numeric(IMAGEN_CTQ$sprosoc)

IMAGEN_CTQ$pacni <- as.numeric(IMAGEN_CTQ$pacni)

IMAGEN_CTQ$LEQ <- as.numeric(IMAGEN_CTQ$LEQ)
IMAGEN_CTQ$SES <- as.numeric(IMAGEN_CTQ$SES)
IMAGEN_CTQ$mode_c_pds <- as.numeric(IMAGEN_CTQ$mode_c_pds)

IMAGEN_CTQ$EstimatedTotalIntraCranialVol <- as.numeric(
  IMAGEN_CTQ$EstimatedTotalIntraCranialVol
)


# ============================================================
# REMOVE LOWEST-AGE ROW
# ============================================================

index_of_lowest_age <- which.min(IMAGEN_CTQ$age_years)

IMAGEN_CTQ <- IMAGEN_CTQ[-index_of_lowest_age, ]


# ============================================================
# REMOVE FAILED MRI QC
# ============================================================

qc_outliers <- c(
  "10400245_1", "12645188_1", "12953830_1", "20015942_1",
  "22888407_1", "26135259_1", "28852607_1", "29257136_1",
  "30276332_1", "30383377_1", "32506627_1", "35587656_1",
  "38976393_1", "41748802_1", "47975799_1", "54552397_1",
  "64999269_1", "82654000_1", "83308215_1", "90579038_1",
  "93239552_1", "95136410_1", "98720163_1", "99550415_1",
  "3328367_2", "20418061_2", "6272781_3", "22053782_2",
  "10646873_3", "61507009_2", "13361778_3", "68802565_2",
  "20015942_3", "68849025_2", "25193415_3", "30276332_2",
  "30276332_3", "87961112_2", "38916315_3", "35587656_2",
  "80627914_3", "75438006_2", "95958758_3", "97329782_2",
  "97555742_2", "3504454_2", "67766736_2", "73628015_2",
  "18632052_2", "69895644_2"
)

IMAGEN_CTQ <- IMAGEN_CTQ %>%
  dplyr::filter(!(ID %in% qc_outliers))


# ============================================================
# FACTORS
# ============================================================

IMAGEN_CTQ$sex <- factor(
  IMAGEN_CTQ$sex,
  levels = c(1, 2),
  labels = c("female", "male")
)

IMAGEN_CTQ$scan_site <- factor(
  IMAGEN_CTQ$scan_site,
  levels = c(1,2,3,4,5,6,7,8),
  labels = c(
    "London",
    "Northamptom",
    "Dublin",
    "Berlin",
    "Hamberg",
    "Mannheim",
    "Paris",
    "Dresden"
  )
)

IMAGEN_CTQ$subID <- factor(IMAGEN_CTQ$subID)

contrasts(IMAGEN_CTQ$sex) <- c(-0.5, 0.5)


# ============================================================
# STANDARDIZE TIME-INVARIANT CTQ AT PARTICIPANT LEVEL
#
# Threat and Deprivation are standardized once per person,
# then carried across all longitudinal observations.
# ============================================================

CTQ_subject <- IMAGEN_CTQ %>%
  dplyr::group_by(subID) %>%
  dplyr::summarise(
    Threat = if (all(is.na(Threat))) NA_real_ else first(Threat[!is.na(Threat)]),
    Deprivation = if (all(is.na(Deprivation))) NA_real_ else first(Deprivation[!is.na(Deprivation)]),
    .groups = "drop"
  )

CTQ_subject$Threat <- as.numeric(
  scale(CTQ_subject$Threat)
)

CTQ_subject$Deprivation <- as.numeric(
  scale(CTQ_subject$Deprivation)
)

IMAGEN_CTQ <- IMAGEN_CTQ %>%
  dplyr::select(-Threat, -Deprivation) %>%
  dplyr::left_join(
    CTQ_subject,
    by = "subID"
  )


# ============================================================
# STANDARDIZE OUTCOMES AND COVARIATES
#
# age_months is NOT standardized
# ============================================================

IMAGEN_CTQ$sebdtot <- as.numeric(scale(IMAGEN_CTQ$sebdtot))
IMAGEN_CTQ$semotion <- as.numeric(scale(IMAGEN_CTQ$semotion))
IMAGEN_CTQ$sconduct <- as.numeric(scale(IMAGEN_CTQ$sconduct))
IMAGEN_CTQ$shyper <- as.numeric(scale(IMAGEN_CTQ$shyper))
IMAGEN_CTQ$speer <- as.numeric(scale(IMAGEN_CTQ$speer))
IMAGEN_CTQ$sprosoc <- as.numeric(scale(IMAGEN_CTQ$sprosoc))

IMAGEN_CTQ$pacni <- as.numeric(scale(IMAGEN_CTQ$pacni))

IMAGEN_CTQ$LEQ <- as.numeric(scale(IMAGEN_CTQ$LEQ))
IMAGEN_CTQ$SES <- as.numeric(scale(IMAGEN_CTQ$SES))
IMAGEN_CTQ$mode_c_pds <- as.numeric(scale(IMAGEN_CTQ$mode_c_pds))

IMAGEN_CTQ$EstimatedTotalIntraCranialVol <- as.numeric(
  scale(IMAGEN_CTQ$EstimatedTotalIntraCranialVol)
)


# ============================================================
# REMOVE OUTCOME VALUES > 3 SD
# ============================================================

IMAGEN_CTQ$sebdtot[abs(IMAGEN_CTQ$sebdtot) > 3] <- NA
IMAGEN_CTQ$semotion[abs(IMAGEN_CTQ$semotion) > 3] <- NA
IMAGEN_CTQ$sconduct[abs(IMAGEN_CTQ$sconduct) > 3] <- NA
IMAGEN_CTQ$shyper[abs(IMAGEN_CTQ$shyper) > 3] <- NA
IMAGEN_CTQ$speer[abs(IMAGEN_CTQ$speer) > 3] <- NA
IMAGEN_CTQ$sprosoc[abs(IMAGEN_CTQ$sprosoc) > 3] <- NA

IMAGEN_CTQ$pacni[abs(IMAGEN_CTQ$pacni) > 3] <- NA

# ============================================================
# MANUSCRIPT AIM 1: Figure 1 cortical and subcortical brain maps
# Reads Aim2_All83_CTQ_Table_Source.csv written by 01;
# only FDR-significant threat effects are coloured.
# ============================================================

# ============================================================
# AIM 2 BRAIN FIGURES
# THREAT MAIN-EFFECT FIGURES
#
# RED  = INCREASED VOLUME  (positive beta)
# BLUE = DECREASED VOLUME  (negative beta)
#
# FONT = TIMES NEW ROMAN THROUGHOUT
#
# Cortical atlas: Desikan-Killiany (dk)
# Subcortical atlas: aseg
#
# Betas loaded from the FINAL 83-region Aim 2 CSV.
# Only BH-FDR-significant (p_FDR < .05) effects are coloured.
# This avoids hard-coded, stale effect sizes.
# ============================================================


# ============================================================
# 1. PACKAGES
# ============================================================

library(ggplot2)
library(ggseg)
library(tibble)
library(dplyr)
library(patchwork)


# ============================================================
# 2. OUTPUT DIRECTORY
# ============================================================

FIGURE_DIR <-
  "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA/Figures"

dir.create(
  FIGURE_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 3. GLOBAL FONT
# ============================================================

FONT_FAMILY <- "Times New Roman"


# ============================================================
# 4. COMMON COLOR SCALE
#
# BLUE  = negative beta = decreased volume
# WHITE = beta = 0
# RED   = positive beta = increased volume
# ============================================================

BETA_LIMIT <- 0.10

BETA_BREAKS <- c(
  -0.10,
  -0.05,
  0.00,
  0.05,
  0.10
)


# ============================================================
# 5–8. THREAT AND DEPRIVATION DATA, READ DIRECTLY FROM AIM 2
# ============================================================

BASE_DIR <- "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA"
AIM2_SOURCE_FILE <- file.path(
  BASE_DIR, "Aim2_GAMM_results", "Aim2_All83_CTQ_Table_Source.csv"
)
if (!file.exists(AIM2_SOURCE_FILE)) {
  stop(paste("Missing source CSV:", AIM2_SOURCE_FILE))
}

aim2_source <- read.csv(AIM2_SOURCE_FILE, stringsAsFactors = FALSE)

required <- c(
  "region", "structure", "beta_threat_simple", "p_FDR_threat_main",
  "beta_deprivation_simple", "p_FDR_deprivation_main"
)
missing <- setdiff(required, names(aim2_source))
if (length(missing)) stop(paste("Missing columns:", paste(missing, collapse=", ")))
if (nrow(aim2_source) != 83L || anyDuplicated(aim2_source$region)) {
  stop("Expected exactly 83 unique Aim 2 regions.")
}

# Official ggseg Desikan–Killiany region spellings.
dk_labels <- c(
  "bankssts", "caudal anterior cingulate", "caudal middle frontal",
  "cuneus", "entorhinal", "fusiform", "inferior parietal",
  "inferior temporal", "isthmus cingulate", "lateral occipital",
  "lateral orbitofrontal", "lingual", "medial orbitofrontal",
  "middle temporal", "parahippocampal", "paracentral",
  "pars opercularis", "pars orbitalis", "pars triangularis",
  "pericalcarine", "postcentral", "posterior cingulate",
  "precentral", "precuneus", "rostral anterior cingulate",
  "rostral middle frontal", "superior frontal", "superior parietal",
  "superior temporal", "supramarginal", "frontal pole",
  "temporal pole", "transverse temporal", "insula"
)
normalize_label <- function(x) gsub("[^a-z0-9]", "", tolower(x))
dk_lookup <- setNames(dk_labels, normalize_label(dk_labels))

get_significant_regions <- function(phenotype, structure) {
  beta_col <- paste0("beta_", phenotype, "_simple")
  fdr_col <- paste0("p_FDR_", phenotype, "_main")
  keep <- !is.na(aim2_source[[fdr_col]]) &
    aim2_source[[fdr_col]] < .05 &
    aim2_source$structure == structure
  dat <- aim2_source[keep, , drop = FALSE]
  
  if (structure == "cortex") {
    # E.g. lh_posteriorcingulate_volume -> posterior cingulate, left
    if (any(!grepl("^(lh|rh)_", dat$region))) {
      stop("Unexpected cortical region ID.")
    }
    atlas_key <- sub("_volume$", "", sub("^(lh|rh)_", "", dat$region))
    labels <- unname(dk_lookup[normalize_label(atlas_key)])
    if (anyNA(labels)) {
      stop(paste("Unmapped cortical region(s):",
                 paste(dat$region[is.na(labels)], collapse = ", ")))
    }
    return(tibble::tibble(
      region = labels,
      hemi = ifelse(startsWith(dat$region, "lh_"), "left", "right"),
      beta = dat[[beta_col]]
    ))
  }
  
  # aseg: exclude brainstem (not part of the mapped aseg figure here).
  dat <- dat[dat$region != "Brain_Stem", , drop = FALSE]
  if (any(!grepl("^(Left|Right)_", dat$region))) {
    stop("Unexpected subcortical region ID.")
  }
  tibble::tibble(
    region = tolower(gsub("_", " ", sub("^(Left|Right)_", "", dat$region))),
    hemi = tolower(sub("_.*$", "", dat$region)),
    beta = dat[[beta_col]]
  )
}

Threat_cortical <- get_significant_regions("threat", "cortex")
Threat_subcortical <- get_significant_regions("threat", "subcortex")
Deprivation_cortical <- get_significant_regions("deprivation", "cortex")
Deprivation_subcortical <- get_significant_regions("deprivation", "subcortex")

brainstem_row <- aim2_source[aim2_source$region == "Brain_Stem", , drop = FALSE]
if (nrow(brainstem_row) != 1L) stop("Brain_Stem must appear exactly once.")
Threat_brainstem_beta <- brainstem_row$beta_threat_simple
Deprivation_brainstem_beta <- brainstem_row$beta_deprivation_simple

cat("Corrected Aim 2 plotted regions:\n",
    "Threat cortical:", nrow(Threat_cortical), "\n",
    "Threat subcortical:", nrow(Threat_subcortical), "\n",
    "Deprivation cortical:", nrow(Deprivation_cortical), "\n",
    "Deprivation subcortical:", nrow(Deprivation_subcortical), "\n")


# ============================================================
# 9. COMMON BRAIN FIGURE THEME
#
# TIMES NEW ROMAN THROUGHOUT
# ============================================================

brain_theme <- theme_void(
  base_family = FONT_FAMILY
) +
  
  theme(
    
    text = element_text(
      family = FONT_FAMILY
    ),
    
    plot.title = element_text(
      family = FONT_FAMILY,
      size = 16,
      face = "bold",
      hjust = 0.5
    ),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      family = FONT_FAMILY,
      size = 11
    ),
    
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 10
    )
  )


# ============================================================
# 10. THREAT CORTICAL FIGURE
# ============================================================

p_threat_cortical <- ggplot(
  Threat_cortical
) +
  
  geom_brain(
    atlas = dk,
    mapping = aes(
      fill = beta
    )
  ) +
  
  scale_fill_gradient2(
    
    low = "#2166AC",       # BLUE = decreased volume
    
    mid = "white",
    
    high = "#B2182B",      # RED = increased volume
    
    midpoint = 0,
    
    limits = c(
      -BETA_LIMIT,
      BETA_LIMIT
    ),
    
    breaks = BETA_BREAKS,
    
    name = expression(beta),
    
    na.value = "grey90"
  ) +
  
  labs(
    title = "Threat"
  ) +
  
  brain_theme


print(
  p_threat_cortical
)


# ============================================================
# 11. DEPRIVATION CORTICAL FIGURE
# ============================================================

p_deprivation_cortical <- ggplot(
  Deprivation_cortical
) +
  
  geom_brain(
    atlas = dk,
    mapping = aes(
      fill = beta
    )
  ) +
  
  scale_fill_gradient2(
    
    low = "#2166AC",       # BLUE = decreased volume
    
    mid = "white",
    
    high = "#B2182B",      # RED = increased volume
    
    midpoint = 0,
    
    limits = c(
      -BETA_LIMIT,
      BETA_LIMIT
    ),
    
    breaks = BETA_BREAKS,
    
    name = expression(beta),
    
    na.value = "grey90"
  ) +
  
  labs(
    title = "Deprivation"
  ) +
  
  brain_theme



# ============================================================
# 12. THREAT SUBCORTICAL FIGURE
# ============================================================

p_threat_subcortical <- ggplot(
  Threat_subcortical
) +
  
  geom_brain(
    atlas = aseg,
    mapping = aes(
      fill = beta
    )
  ) +
  
  scale_fill_gradient2(
    
    low = "#2166AC",       # BLUE = decreased volume
    
    mid = "white",
    
    high = "#B2182B",      # RED = increased volume
    
    midpoint = 0,
    
    limits = c(
      -BETA_LIMIT,
      BETA_LIMIT
    ),
    
    breaks = BETA_BREAKS,
    
    name = expression(beta),
    
    na.value = "grey90"
  ) +
  
  labs(
    title = "Threat"
  ) +
  
  brain_theme


print(
  p_threat_subcortical
)


# ============================================================
# 13. DEPRIVATION SUBCORTICAL FIGURE
# ============================================================

p_deprivation_subcortical <- ggplot(
  Deprivation_subcortical
) +
  
  geom_brain(
    atlas = aseg,
    mapping = aes(
      fill = beta
    )
  ) +
  
  scale_fill_gradient2(
    
    low = "#2166AC",       # BLUE = decreased volume
    
    mid = "white",
    
    high = "#B2182B",      # RED = increased volume
    
    midpoint = 0,
    
    limits = c(
      -BETA_LIMIT,
      BETA_LIMIT
    ),
    
    breaks = BETA_BREAKS,
    
    name = expression(beta),
    
    na.value = "grey90"
  ) +
  
  labs(
    title = "Deprivation"
  ) +
  
  brain_theme



# ============================================================
# 14. COMBINED CORTICAL FIGURE
#
# THREAT ONLY
# ============================================================

combined_cortical <- (
  
  p_threat_cortical
  
) +
  
  plot_annotation(
    
    title =
      "Cortical Associations of Childhood Threat",
    
    theme = theme(
      
      text = element_text(
        family = FONT_FAMILY
      ),
      
      plot.title = element_text(
        family = FONT_FAMILY,
        size = 16,
        face = "bold",
        hjust = 0.5
      )
    )
  )


print(
  combined_cortical
)


# ============================================================
# 15. COMBINED SUBCORTICAL FIGURE
#
# THREAT ONLY
# ============================================================

combined_subcortical <- (
  
  p_threat_subcortical
  
) +
  
  plot_annotation(
    
    title =
      "Subcortical Associations of Childhood Threat",
    
    theme = theme(
      
      text = element_text(
        family = FONT_FAMILY
      ),
      
      plot.title = element_text(
        family = FONT_FAMILY,
        size = 16,
        face = "bold",
        hjust = 0.5
      )
    )
  )


print(
  combined_subcortical
)


# ============================================================
# 16. COMBINED CORTICAL + SUBCORTICAL FIGURE
#
# TOP ROW
#   Threat cortical | Threat subcortical
#
# THREAT ONLY
# ============================================================

combined_all <- (
  
  p_threat_cortical |
    p_threat_subcortical
  
) +
  
  plot_annotation(
    
    title =
      "Regional Neuroanatomical Associations of Childhood Threat",
    
    theme = theme(
      
      text = element_text(
        family = FONT_FAMILY
      ),
      
      plot.title = element_text(
        family = FONT_FAMILY,
        size = 16,
        face = "bold",
        hjust = 0.5
      )
    )
  )


print(
  combined_all
)


# ============================================================
# 17. SAVE INDIVIDUAL CORTICAL FIGURES
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Cortical_MainEffects.png"
  ),
  
  plot = p_threat_cortical,
  
  width = 9,
  
  height = 5,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white"
)




# ============================================================
# 18. SAVE INDIVIDUAL SUBCORTICAL FIGURES
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Subcortical_MainEffects.png"
  ),
  
  plot = p_threat_subcortical,
  
  width = 9,
  
  height = 5,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white"
)




# ============================================================
# 19. SAVE COMBINED CORTICAL FIGURE
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Deprivation_Cortical_MainEffects.png"
  ),
  
  plot = combined_cortical,
  
  width = 10,
  
  height = 8,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white"
)


# ============================================================
# 20. SAVE COMBINED SUBCORTICAL FIGURE
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Deprivation_Subcortical_MainEffects.png"
  ),
  
  plot = combined_subcortical,
  
  width = 10,
  
  height = 8,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white"
)


# ============================================================
# 21. SAVE COMPLETE FIGURE
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Deprivation_Brain_MainEffects.png"
  ),
  
  plot = combined_all,
  
  width = 13,
  
  height = 10,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white"
)


# ============================================================
# 22. PDF - THREAT CORTICAL
#
# cairo_pdf helps preserve Times New Roman in the PDF.
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Cortical_MainEffects.pdf"
  ),
  
  plot = p_threat_cortical,
  
  width = 9,
  
  height = 5,
  
  units = "in",
  
  device = cairo_pdf,
  
  bg = "white"
)


# ============================================================
# 23. PDF - DEPRIVATION CORTICAL
# ============================================================



# ============================================================
# 24. PDF - THREAT SUBCORTICAL
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Subcortical_MainEffects.pdf"
  ),
  
  plot = p_threat_subcortical,
  
  width = 9,
  
  height = 5,
  
  units = "in",
  
  device = cairo_pdf,
  
  bg = "white"
)


# ============================================================
# 25. PDF - DEPRIVATION SUBCORTICAL
# ============================================================



# ============================================================
# 26. PDF - COMBINED CORTICAL
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Deprivation_Cortical_MainEffects.pdf"
  ),
  
  plot = combined_cortical,
  
  width = 10,
  
  height = 8,
  
  units = "in",
  
  device = cairo_pdf,
  
  bg = "white"
)


# ============================================================
# 27. PDF - COMBINED SUBCORTICAL
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Deprivation_Subcortical_MainEffects.pdf"
  ),
  
  plot = combined_subcortical,
  
  width = 10,
  
  height = 8,
  
  units = "in",
  
  device = cairo_pdf,
  
  bg = "white"
)


# ============================================================
# 28. PDF - COMPLETE FIGURE
# ============================================================

ggsave(
  
  filename = file.path(
    FIGURE_DIR,
    "Aim2_Threat_Deprivation_Brain_MainEffects.pdf"
  ),
  
  plot = combined_all,
  
  width = 13,
  
  height = 10,
  
  units = "in",
  
  device = cairo_pdf,
  
  bg = "white"
)


# ============================================================
# 29. SAVE BRAINSTEM VALUES
#
# Brainstem is not necessarily displayed in the aseg map,
# so keep its effects separately.
# ============================================================

brainstem_effects <- tibble(
  
  Exposure = c(
    "Threat",
    "Deprivation"
  ),
  
  Region = c(
    "Brainstem",
    "Brainstem"
  ),
  
  beta = c(
    Threat_brainstem_beta,
    Deprivation_brainstem_beta
  )
)


write.csv(
  
  brainstem_effects,
  
  file.path(
    FIGURE_DIR,
    "Aim2_Brainstem_MainEffects.csv"
  ),
  
  row.names = FALSE
)


# ============================================================
# 30. FINISHED
# ============================================================

cat(
  "\n============================================\n",
  "AIM 2 BRAIN FIGURES COMPLETE\n",
  "============================================\n"
)


cat(
  "\nColor direction:\n",
  "BLUE = decreased volume / negative beta\n",
  "RED  = increased volume / positive beta\n"
)


cat(
  "\nFont:\n",
  "Times New Roman\n"
)


cat(
  "\nFigures saved to:\n",
  FIGURE_DIR,
  "\n"
)

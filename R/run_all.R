# ============================================================
# Run the full R pipeline in one session, in order.
#
# Before running, replace the project path used in the scripts
# ("/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA")
# with your own project folder (see README).
#
# Run from the repository root:  Rscript R/run_all.R
# ============================================================

scripts <- c(
  "R/00_setup_and_preprocessing.R",               # data, QC, standardisation
  "R/01_aim1_regional_GAMMs.R",                   # Aim 1: 83 regional GAMMs
  "R/02_aim1_supplementary_trajectory_figures.R", # Aim 1: supplementary figures
  "R/03_aim1_brain_maps_figure1.R",               # Aim 1: Figure 1 brain maps
  "R/04_aim3_dunedinpacni.R"                      # Aim 3: DunedinPACNI, Figure 3
)

for (s in scripts) {
  cat("\n>>> Running", s, "\n")
  source(s, echo = FALSE)
}

cat("\nR pipeline complete. Next: run the Python scripts in python/ (Aim 2).\n")

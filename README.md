# Childhood Threat and the Developing Brain

Analysis code for:

> Connaughton M, et al. **Childhood Threat and the Developing Brain: Longitudinal Neuroanatomical Associations and Their Transcriptomic Architecture.** (Manuscript under review.)

The study uses 3,306 structural MRI scans from 1,302 IMAGEN participants, scanned at approximately ages 14, 19 and 23. It examines how childhood threat (CTQ emotional, physical and sexual abuse) relates to:

1. **Aim 1:** regional brain volumes across adolescence and early adulthood (generalized additive mixed models)
2. **Aim 2:** normative gene expression from the Allen Human Brain Atlas (PLS imaging transcriptomics and gene-set enrichment)
3. **Aim 3:** DunedinPACNI, an MRI-derived estimate of the multisystem physiological Pace of Aging

## Repository structure

```
R/
  install_packages.R                          R package installation
  run_all.R                                   runs 00 to 04 in one session
  00_setup_and_preprocessing.R                data, MRI QC exclusions, standardisation
  01_aim1_regional_GAMMs.R                    Aim 1: 83 regional GAMMs + FDR
  02_aim1_supplementary_trajectory_figures.R  Aim 1: supplementary trajectory plots
  03_aim1_brain_maps_figure1.R                Aim 1: Figure 1 brain maps
  04_aim3_dunedinpacni.R                      Aim 3: DunedinPACNI GAMM + Figure 3
python/
  01_AHBA_CTQ_pipeline.py                     Aim 2: abagen expression matrix (DK83)
  02_Aim3_CTQ_PLS1.py                         Aim 2: PLS1, Moran spatial nulls, bootstraps
  03_Aim3_Threat_Rank_Enrichment_no_gseapy.py Aim 2: GO / Reactome / CellMarker enrichment
  04_Aim3_Threat_Redundancy_and_Figures.py    Aim 2: redundancy reduction + summary plots
requirements.txt                              Python packages
```

### Naming notes

- **Aim numbers.** Section headers and output files inside the scripts use the original analysis numbering. The regional models are labelled "Aim 2" there and the gene expression steps "Aim 3". The file names and the table above use the manuscript's numbering.
- **"Deprivation" = neglect.** In the code, `Deprivation` is the CTQ neglect composite (emotional + physical neglect). It is included as a covariate and reported as "neglect" in the manuscript. `Threat` is the abuse composite (emotional + physical + sexual abuse).
- **Time variable.** `age_months` is months since the baseline (age-14) scan.

## Data

The IMAGEN data cannot be shared publicly. They are available from the IMAGEN consortium on reasonable request (https://imagen-project.org). The pipeline expects a single participant-by-visit file, `IMAGEN_MASTER_CTQ.csv`, with CTQ composites, covariates, FreeSurfer 5.3.0 regional volumes and DunedinPACNI scores. No data are included in this repository.

Allen Human Brain Atlas data are downloaded automatically by `abagen`. Gene-set libraries are downloaded from Enrichr.

## Requirements

- **R**: `gamm4`, `mgcv`, `lme4`, `dplyr`, `tidyr`, `tibble`, `ggplot2`, `patchwork`, `ggseg` (run `Rscript R/install_packages.R`)
- **Python 3**: `pip install -r requirements.txt` (BrainSpace pinned to 0.3.0)

## How to run

1. **Set your project folder.** The scripts use the absolute path `/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA`. Replace it with your own folder in all `.R` and `.py` files (a find-and-replace across the repository). Put `IMAGEN_MASTER_CTQ.csv` in that folder.
2. **R pipeline (Aims 1 and 3).** From the repository root:
   ```
   Rscript R/run_all.R
   ```
   The R scripts share one R session. `02` relies on the volumes standardised in `01`, so run them through `run_all.R` or in order in the same session.
3. **Python pipeline (Aim 2).** Run after the R pipeline, because step 01 reads the regional results from Aim 1:
   ```
   python3 python/01_AHBA_CTQ_pipeline.py
   python3 python/02_Aim3_CTQ_PLS1.py
   python3 python/03_Aim3_Threat_Rank_Enrichment_no_gseapy.py
   python3 python/04_Aim3_Threat_Redundancy_and_Figures.py
   ```
   Step 03 needs internet access to download the Enrichr libraries.

## Where the reported results come from

| Manuscript | Script | Output (inside the project folder) |
|---|---|---|
| Aim 1 regional threat effects, FDR, threat-by-age tests (workbook "Aim 1") | `R/01_aim1_regional_GAMMs.R` | `Aim2_GAMM_results/Aim2_All83_CTQ_Table_Source.csv` |
| Figure 1 | `R/03_aim1_brain_maps_figure1.R` | `Figures/Aim2_Threat_Cortical_MainEffects.*`, `Aim2_Threat_Subcortical_MainEffects.*` |
| Supplementary regional trajectory figures | `R/02_aim1_supplementary_trajectory_figures.R` | `Aim2_GAMM_results/Supplementary_Main_Effect_Figures/` |
| Aim 2 PLS1 result (workbook "Aim 2 Primary PLS", "Regional Scores", "Threat Genes") | `python/02_Aim3_CTQ_PLS1.py` | `Aim3_PLS_results/` |
| Aim 2 enrichment (workbook "Aim 2 Enrichment") | `python/03_…py` | `Aim3_Enrichment_results/Aim3_Threat_rank_enrichment_ALL.csv` |
| Aim 3 DunedinPACNI model (workbook "Aim 3") | `R/04_aim3_dunedinpacni.R` | printed to the console (`coef_table`, `interaction_table`) |
| Figure 3 | `R/04_aim3_dunedinpacni.R` | `Figures/Figure1_Threat_DunedinPACNI.*` |

### Key analysis settings

- GAMMs: `gamm4`, cubic regression spline for time (k = 4), random intercepts and time slopes per participant, random intercept for scan site, maximum likelihood.
- Main effects come from the additive model; threat-by-time is tested in a separate model with a threat-varying smooth.
- Benjamini–Hochberg FDR is applied separately across the 83 main-effect tests and the 83 interaction tests.
- PLS1 uses 81 regions (the right frontal and temporal poles have no AHBA samples) and 15,633 genes. Significance comes from 5,000 Moran spatial nulls, with Holm correction across the two original PLS tests. Gene weights come from 1,000 regional bootstraps. All random seeds are fixed in the scripts.

## Citation

If you use this code, please cite the paper above (citation details will be added on publication).

## Contact

Michael Connaughton, Department of Psychiatry, Royal College of Surgeons in Ireland. michaelconnaughton@rcsi.com

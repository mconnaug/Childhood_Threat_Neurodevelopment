# Install the R packages used by the pipeline.
pkgs <- c(
  "gamm4", "mgcv", "lme4",
  "dplyr", "tidyr", "tibble",
  "ggplot2", "patchwork", "ggseg"
)

missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing)

# grid ships with base R.

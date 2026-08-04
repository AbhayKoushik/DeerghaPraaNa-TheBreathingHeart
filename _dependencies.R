# R dependency declarations for renv.
#
# This file is not executed by the analysis. It exists because the production
# pipeline loads packages dynamically from R/packages.R, which static dependency
# scanners cannot reliably detect.

if (FALSE) {
  library(cmdstanr)
  library(brms)
  library(bayestestR)
  library(bayesplot)
  library(broom.mixed)
  library(diptest)
  library(fitdistrplus)
  library(ggdist)
  library(ggplot2)
  library(ggpubr)
  library(glue)
  library(goftest)
  library(gt)
  library(grid)
  library(gridExtra)
  library(lme4)
  library(lmerTest)
  library(logger)
  library(magick)
  library(moments)
  library(nortest)
  library(posterior)
  library(patchwork)
  library(purrr)
  library(effectsize)
  library(ggtext)
  library(ragg)
  library(rlang)
  library(RColorBrewer)
  library(readr)
  library(reshape2)
  library(sn)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(dplyr)
  library(forcats)

  # Used by the separate power-analysis workflow.
  library(pwr)
}

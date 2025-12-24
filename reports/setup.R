# Install required packages for the survival analysis project.
packages <- c("tidyverse", "survival", "ggsurvfit", "survminer")
to_install <- setdiff(packages, rownames(installed.packages()))

if (length(to_install) > 0) {
  install.packages(to_install)
}

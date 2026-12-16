# Installs the packages RNAi/qPCR Validator needs. Run once: source("install_dependencies.R")
required <- c("shiny", "bslib", "dplyr", "tidyr", "ggplot2", "DT", "openxlsx", "scales")
recommended <- c("ragg")             # reliable PNG/TIFF/JPEG export on every OS (no X11/XQuartz needed)
optional <- c("svglite", "multcomp")   # SVG export, Dunnett test
pkgs <- c(required, recommended, optional)
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  message("Installing: ", paste(missing, collapse = ", "))
  install.packages(missing, repos = "https://cloud.r-project.org")
} else {
  message("All packages are already installed.")
}
message("Start the app with: shiny::runApp()")

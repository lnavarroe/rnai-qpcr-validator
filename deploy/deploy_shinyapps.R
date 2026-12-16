# Deploy RNAi/qPCR Validator to shinyapps.io (or Posit Connect)
#
# One-time setup:
#   1. Create an account at https://www.shinyapps.io
#   2. Account > Tokens > Show > copy the rsconnect::setAccountInfo(...) command and run it in R.
#
# Then, from the repository root:  source("deploy/deploy_shinyapps.R")

if (!requireNamespace("rsconnect", quietly = TRUE)) install.packages("rsconnect")

rsconnect::deployApp(
  appDir   = ".",
  appFiles = c("app.R", "example-data/example_siRNA_qPCR.csv", "example-data/example_standard_curve.csv"),
  appName  = "rnai-qpcr-validator",
  appTitle = "RNAi/qPCR Validator",
  forceUpdate = TRUE
)

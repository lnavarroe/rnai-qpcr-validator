# Replace the placeholders in this repository with your details. Run once from the repository root:
#   Rscript tools/personalize.R  <github-username>  "<Given Names>"  "<Family Name>"  [email]  [orcid]  [institution]  [app-url]
# Example:
#   Rscript tools/personalize.R jdoe "Jane" "Doe" jane.doe@uni.edu 0000-0002-1825-0097 "University of Somewhere" \
#           https://jdoe.shinyapps.io/rnai-qpcr-validator/
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript tools/personalize.R <github-username> <given-names> <family-name> [email] [orcid] [institution]")
user <- args[1]; given <- args[2]; family <- args[3]
email <- if (length(args) >= 4) args[4] else "you@example.org"
orcid <- if (length(args) >= 5) args[5] else "0000-0000-0000-0000"
inst  <- if (length(args) >= 6) args[6] else "YOUR INSTITUTION"
app_url <- if (length(args) >= 7) sub("/?$", "/", args[7]) else "https://YOUR-SHINYAPPS-URL/"

subs <- c("YOUR-GITHUB-USERNAME" = user, "YOUR-GIVEN-NAMES" = given, "YOUR-FAMILY-NAME" = family,
          "YOUR NAME" = paste(given, family), "you@example.org" = email,
          "0000-0000-0000-0000" = orcid, "YOUR INSTITUTION" = inst, "https://YOUR-SHINYAPPS-URL/" = app_url)
files <- c("README.md", "LICENSE", "CITATION.cff", "DESCRIPTION", "RELEASE_GUIDE.md")
for (f in files[file.exists(files)]) {
  x <- readLines(f, warn = FALSE, encoding = "UTF-8")
  for (k in names(subs)) x <- gsub(k, subs[[k]], x, fixed = TRUE)
  writeLines(x, f, useBytes = TRUE)
  message("updated ", f)
}
left <- unlist(lapply(files[file.exists(files)], function(f) grep("YOUR-|YOUR NAME|YOUR INSTITUTION", readLines(f), value = TRUE)))
if (length(left)) message("Placeholders still present:\n", paste(left, collapse = "\n")) else message("All placeholders replaced.")

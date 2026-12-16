# Contributing

Thank you for helping improve RNAi/qPCR Validator.

## Reporting bugs
Open an issue using the **Bug report** template and include:
- what you did, what you expected and what happened (screenshots help);
- your R version (`R.version.string`) and package versions (`sessionInfo()`);
- a small, anonymised data file that reproduces the problem.

## Suggesting features
Use the **Feature request** template. For statistical changes, please cite the method or guideline you rely on.

## Pull requests
1. Fork the repository and create a branch: `git checkout -b fix/short-description`.
2. Keep the app in a single `app.R`; group new code with the related section (import, QC, quantification, statistics, plotting, export, UI, server).
3. Add or update tests in `tests/testthat/` for any change to calculations, import or plotting.
4. Run the tests locally: `Rscript -e 'testthat::test_dir("tests/testthat")'`.
5. Update `CHANGELOG.md` (section *Unreleased*) and, if behaviour changes, `README.md` / `docs/METHODS.md`.
6. Open the pull request; GitHub Actions runs the tests on Linux, macOS and Windows.

## Style
- Base R and tidyverse style, two-space indentation, `snake_case` names.
- Keep non-ASCII characters in R strings as `\uXXXX` escapes so the app runs in any locale.
- Never test linear fold changes; statistics belong on the log2 scale.

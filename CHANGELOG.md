# Changelog

All notable changes are documented here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
and the project uses [Semantic Versioning](https://semver.org/).

## [3.0.1] - 2026-12-15

### Fixed
- Figure export on macOS without XQuartz: PDF export failed and TIFF/JPEG export warned, because base R's
  Cairo/X11 devices cannot load there. PNG/TIFF/JPEG now use `ragg` (new recommended dependency) and PDF uses the
  first device that works on the machine (Cairo PDF, Quartz PDF, then base PDF).
- Export tests now fail on any warning and also cover the no-`ragg` fallback.

## [3.0.0] - 2026-12-15

First public release of **RNAi/qPCR Validator**, merging the earlier single-method apps
(v1: Livak 2^-ΔΔCt; v2: Pfaffl) into one tool.

### Added
- Unified quantification engine: Livak and efficiency-corrected Pfaffl with multiple reference genes (geometric mean).
- Technical-replicate averaging and QC (late Ct, high SD, undetermined wells, optional outlier-well removal).
- Paired designs (per-experiment calibration), Welch/Student/rank/Dunnett tests, multiple-comparison correction,
  confidence intervals, effect sizes, omnibus tests, assumption checks.
- Reference-gene stability (Ct shift, ANOVA, geNorm M) and knockdown verdicts.
- Standard-curve efficiency estimation.
- Plot editor with live, exact-size preview; bar/dot/box/violin; five y-axis scales; legends; export to PNG/TIFF/PDF/SVG/JPEG.
- Excel workbook, CSV, methods text and settings exports.
- Example dataset, test suite and continuous integration.

### Fixed (relative to the v1/v2 apps)
- Technical replicates were not averaged before ΔCt (Livak app broke with replicate wells).
- More than two treatments crashed the t-test and silently dropped groups from the plot.
- Reference genes were combined by arithmetic mean of fold changes (Pfaffl app); now geometric mean.
- Plot p-values were recomputed by a different test (and on linear values) than the results table.
- p-value labels were placed below the data when all values were negative (log2 knockdowns).
- Plot previews were stretched horizontally; figure exports were limited to 96 dpi.

# RNAi/qPCR Validator

[![tests](https://github.com/lnavarroe/rnai-qpcr-validator/actions/workflows/tests.yml/badge.svg)](https://github.com/lnavarroe/rnai-qpcr-validator/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![R >= 4.1](https://img.shields.io/badge/R-%E2%89%A5%204.1-276DC3)
[![Launch app](https://img.shields.io/badge/Launch-online%20app-1F5F8B?logo=rstudioide&logoColor=white)](https://lnavarro.shinyapps.io/RNAi-qPCR-Validator/)
[![DOI](https://zenodo.org/badge/github/1498426664.svg)](https://doi.org/10.5281/zenodo.25264529)

An interactive R/Shiny application for **validating RNA interference (siRNA, shRNA, dsRNA) knockdowns by RT-qPCR**.
Paste or upload raw Ct values and get quality-controlled relative quantification (Livak 2^−ΔΔCt or efficiency-corrected Pfaffl),
statistics computed on the correct (log2) scale, a knockdown verdict for every siRNA/target pair, editable
publication-ready figures, an Excel results workbook and a draft methods paragraph.

**▶ Use it online, no installation needed: [https://lnavarro.shinyapps.io/RNAi-qPCR-Validator/](https://lnavarro.shinyapps.io/RNAi-qPCR-Validator/)**

![Plot editor](docs/screenshots/plot.png)

---

## Contents

- [Features](#features)
- [Quick start](#quick-start)
- [Input format](#input-format)
- [Workflow](#workflow)
- [Methods](#methods)
- [Outputs](#outputs)
- [Testing](#testing)
- [Citing](#citing)
- [Contributing](#contributing)
- [License and disclaimer](#license-and-disclaimer)

## Features

**Data & quality control**
- Paste from Excel, or upload CSV / TSV / semicolon-separated / `.xlsx` files; column names are matched flexibly (e.g. `Ct`/`Cq`, `Treatment`/`Group`).
- `Undetermined` wells, decimal commas and blank cells are handled.
- Technical replicates averaged per biological sample; flags for late Ct values, high replicate SD and missing wells; optional removal of the most deviant well.
- Ct overview plot to spot reference genes that change with treatment.

**Quantification**
- **Livak** 2^−ΔΔCt (assumes 100 % efficiency).
- **Pfaffl** efficiency-corrected, generalised to several reference genes (geometric mean of reference quantities; Hellemans et al. 2007). With E = 2 for all genes it is identical to Livak (verified in the test suite).
- **Standard-curve tab** to estimate amplification efficiency (E = 10^(−1/slope)) from a dilution series and apply it with one click.
- Independent-group or **paired** designs (each experiment calibrated to its own control).

**Statistics** (always on log2 relative expression = −ΔΔCt)
- Welch's t-test (default), Student's t-test, Mann-Whitney / Wilcoxon signed-rank, Dunnett many-to-one (via `multcomp`), paired versions.
- Holm, Benjamini-Hochberg, Bonferroni or Hochberg correction within each gene or across all comparisons.
- Fold change and % knockdown with confidence intervals, Hedges' g, omnibus ANOVA / Welch ANOVA / Kruskal-Wallis, Shapiro-Wilk and Brown-Forsythe checks.
- Reference-gene stability: Ct shift between treatments, ANOVA and geNorm M.
- Per-comparison **verdict**: *Validated knockdown*, *Knockdown ≥ threshold, not significant*, *Significant, below threshold*, *Significant increase*, *No significant change*.

**Figures**
- Bar, mean ± error, box or violin plots with individual biological replicates.
- Y axis as log2 expression, fold change (linear or log2-spaced), % mRNA remaining, or ΔCt.
- Error bars: SEM, SD or 95 % CI (geometric, back-transformed from log2 by default).
- Significance brackets drawn from the same test as the results table.
- Palettes (Okabe-Ito colour-blind safe, JCO, NPG, Lancet, AAAS, NEJM, JAMA, viridis, greys, custom), themes, fonts, labels, legends, axis limits, guide lines.
- What-you-see-is-what-you-get preview at the exact export size; live updates; export to PNG, TIFF (LZW), PDF, SVG or JPEG at any size and dpi.

**Reporting**
- Excel workbook with parameters, methods text, statistics, group summaries, per-sample values, reference-gene and assumption tables, technical replicates, raw data and the figure.
- CSV exports, a draft methods paragraph with references, and a settings file (`.rds`) for reproducibility.

## Quick start

### Option 1 — use the online app

Open **[https://lnavarro.shinyapps.io/RNAi-qPCR-Validator/](https://lnavarro.shinyapps.io/RNAi-qPCR-Validator/)** in any modern browser. Nothing to install.
Uploaded data are used only during your session. For confidential data, or if the online app is busy,
run it on your own computer (options 2–4).

### Requirements for running locally

- R ≥ 4.1 (R ≥ 4.3 recommended)
- Required packages: `shiny`, `bslib`, `dplyr`, `tidyr`, `ggplot2`, `DT`, `openxlsx`
- Recommended: `ragg` (reliable PNG/TIFF/JPEG export on all systems, including macOS without XQuartz)
- Optional packages: `svglite` (SVG export), `multcomp` (Dunnett test)

```r
install.packages(c("shiny", "bslib", "dplyr", "tidyr", "ggplot2", "DT", "openxlsx",
                   "ragg", "svglite", "multcomp"))
```

or run `source("install_dependencies.R")` from the repository folder.

### Option 2 — run directly from GitHub (no download)

```r
shiny::runGitHub("rnai-qpcr-validator", "lnavarroe", ref = "main")
```

### Option 3 — clone and run locally

```bash
git clone https://github.com/lnavarroe/rnai-qpcr-validator.git
cd rnai-qpcr-validator
Rscript -e 'shiny::runApp(".", launch.browser = TRUE)'
```

or open `app.R` in RStudio / Positron and click **Run App**.

### Option 4 — Docker

```bash
docker build -t rnai-qpcr-validator .
docker run --rm -p 3838:3838 rnai-qpcr-validator
# open http://localhost:3838
```

### Try it

Click **Load example siRNA dataset** on the *Data* tab (or upload `example-data/example_siRNA_qPCR.csv`),
go to *Analysis* and press **Run analysis**, then edit the figure on the *Plot* tab.
`example-data/example_standard_curve.csv` demonstrates the *Standard curves* tab.

## Input format

Long ("tidy") format, **one row per well**. Column names are case-insensitive; spaces and symbols are ignored.

| Column | Required | Accepted names |
|---|---|---|
| Sample | yes | `sample`, `sample_name`, `sample_id`, `biological_replicate`, `bio_rep`, `replicate` |
| Treatment | yes | `treatment`, `group`, `condition`, `sirna`, `shrna`, `dsrna`, `construct` |
| Gene | yes | `gene`, `target`, `target_name`, `gene_name`, `detector`, `assay`, `primer` |
| Ct | yes | `ct`, `cq`, `c_t`, `cp`, `ct_value`, `cq_value`, `crt` |
| Batch | no | `batch`, `experiment`, `pair`, `block`, `independent_experiment` |

- A **Sample** is one biological replicate (one RNA preparation). Rows sharing Sample + Treatment + Gene are technical replicates.
- `Undetermined`, blanks or text in the Ct column are treated as missing.
- **Batch** identifies independent experiments, so each experiment can be calibrated to its own control (paired analysis).

```text
Sample      Treatment  Gene   Batch  Ct
siNT_R1     siNT       KIF11  Exp1   25.28
siNT_R1     siNT       KIF11  Exp1   25.25
siNT_R1     siNT       GAPDH  Exp1   17.02
siKIF11_R1  siKIF11    KIF11  Exp1   27.63
...
```

Standard-curve data (optional): columns `Gene`, `Quantity` (or `Dilution`), `Ct`.

## Workflow

| Tab | What you do |
|---|---|
| **1 · Data** | Load data, set QC thresholds, inspect technical replicates and the Ct overview. |
| **2 · Analysis** | Choose method, target and reference genes, control and treatments, efficiencies, design, test and correction. Results update automatically after the first run. |
| **3 · Plot** | Edit the figure with a live preview at the exact export size, then download. |
| **Standard curves** | Estimate primer efficiencies and send them to the Pfaffl analysis. |
| **Export** | Excel workbook, CSV files, methods text, settings. |
| **Help** | Input format, formulas and statistical guidance. |

| Data | Analysis |
|---|---|
| ![Data tab](docs/screenshots/data.png) | ![Analysis tab](docs/screenshots/analysis.png) |

## Methods

Full formulas, assumptions and verification notes are in [docs/METHODS.md](docs/METHODS.md). In brief:

- Technical replicates → mean Ct per sample and gene.
- **Livak:** ΔCt = Ct(target) − mean Ct(references); ΔΔCt = ΔCt − mean ΔCt(control); relative expression = 2^−ΔΔCt.
- **Pfaffl / efficiency-corrected:** log2 RQ = log2(E) × (mean control Ct − sample Ct) for every gene; log2 NRQ = log2 RQ(target) − mean log2 RQ(references).
- All tests use log2 relative expression; fold changes are geometric means with t-based confidence intervals; knockdown % = (1 − fold change) × 100.

## Outputs

| File | Contents |
|---|---|
| `rnai_qpcr_results_<date>.xlsx` | Summary & parameters, methods, Statistics, Group_summary, Per_sample, Reference_genes, Assumptions, Tech_replicates, Raw_data, Plot |
| `rnai_qpcr_statistics_<date>.csv` | One row per gene × treatment comparison |
| `rnai_qpcr_per_sample_<date>.csv` | ΔCt, ΔΔCt, log2 and linear relative expression per biological sample |
| `rnai_qpcr_group_summary_<date>.csv` | n, means, SD, SEM, CI per gene × treatment |
| `rnai_qpcr_methods_<date>.txt` | Draft methods paragraph with references |
| `rnai_qpcr_settings_<date>.rds` | Analysis, QC and plot settings |
| `rnai_qpcr_plot_<date>.<png/tiff/pdf/svg/jpeg>` | Figure |

## Testing

```r
install.packages("testthat")
testthat::test_dir("tests/testthat")
```

The suite checks the Livak and Pfaffl calculations against independent hand calculations, the statistics against
`t.test()`, efficiency estimation, data import edge cases, every plot type, and the Shiny server end to end.
Tests run automatically on Linux, macOS and Windows through GitHub Actions on every push and pull request.

## Citing

If you use RNAi/qPCR Validator in published work, please cite the software and the underlying methods:

> Navarro-Escalante, L. (2026). RNAi/qPCR Validator: an R/Shiny application for RT-qPCR validation of RNA interference knockdowns (Version v3.0.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25264530

This DOI always resolves to the latest version; the DOI of each specific release is listed on the
[Zenodo record]([https://doi.org/10.5281/zenodo.25264529]). You can also use the **"Cite this repository"** button on GitHub
(generated from [CITATION.cff](CITATION.cff)).

- Livak KJ, Schmittgen TD (2001). Analysis of relative gene expression data using real-time quantitative PCR and the 2^−ΔΔCT method. *Methods* 25:402–408.
- Pfaffl MW (2001). A new mathematical model for relative quantification in real-time RT-PCR. *Nucleic Acids Res* 29:e45.
- Hellemans J et al. (2007). qBase relative quantification framework and software for management and automated analysis of real-time quantitative PCR data. *Genome Biol* 8:R19.
- Vandesompele J et al. (2002). Accurate normalization of real-time quantitative RT-PCR data by geometric averaging of multiple internal control genes. *Genome Biol* 3:research0034.
- Bustin SA et al. (2009). The MIQE guidelines. *Clin Chem* 55:611–622.

## Contributing

Bug reports, feature requests and pull requests are welcome — see [CONTRIBUTING.md](CONTRIBUTING.md).
When reporting a problem, attach a small anonymised data file that reproduces it.

## License and disclaimer

Released under the [MIT License](LICENSE).

This software is provided for **research use only**. It is not a medical device and must not be used for
diagnostic purposes. Always review QC flags, reference-gene stability and replicate numbers before drawing conclusions.

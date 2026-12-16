# Methods and formulas

This document describes exactly what RNAi/qPCR Validator computes. Notation: *g* = gene, *s* = biological sample,
*E* = amplification factor per cycle (2 = 100 % efficiency), *C* = set of control samples, *R* = set of reference genes.

## 1. Data import

- One row per well. Ct values that cannot be read as numbers (`Undetermined`, `NA`, blank, text) are missing.
- Decimal commas are converted to points.
- Column names are cleaned (lower case, non-alphanumerics → `_`) and matched against synonyms (see README).

## 2. Technical replicates and quality control

For every sample × gene:

1. Wells with Ct > cut-off (default 35) are flagged and, by default, excluded.
2. Optional: if ≥ 3 valid wells and SD > threshold (default 0.5 cycles), the single well furthest from the median is removed.
3. Ct̄(g,s) = arithmetic mean of the remaining wells; SD and the number of wells used are reported.

Flags: `no valid Ct`, `tech SD x > threshold`, `k/n undetermined`, `late (Ct > cut-off)`, `outlier well removed`, `single valid well`.

## 3. Relative quantification

### Calibrator

cal(g) = mean over control samples of Ct̄(g,s).
In a paired design the calibrator is computed per batch/pair: cal(g, b) = mean over control samples in batch b.

### Livak (2^−ΔΔCt)

```
ΔCt(s)  = Ct̄(target,s) − mean_{r∈R} Ct̄(r,s)
ΔΔCt(s) = ΔCt(s) − mean_{c∈C} ΔCt(c)          (per batch when paired)
log2 RE(s) = −ΔΔCt(s);   RE(s) = 2^(−ΔΔCt(s))
```

Averaging reference Ct values equals taking the geometric mean of reference quantities.
Assumes target and reference assays are ≈ 100 % efficient and similar to each other.

### Pfaffl, efficiency-corrected, multiple references

```
log2 RQ(g,s)  = log2(E_g) × (cal(g) − Ct̄(g,s))
log2 NRQ(s)   = log2 RQ(target,s) − mean_{r∈R} log2 RQ(r,s)
RE(s)         = 2^(log2 NRQ(s)) = RQ(target,s) / geometric_mean_{r∈R} RQ(r,s)
```

This is the Pfaffl (2001) ratio generalised to several reference genes as in qBase (Hellemans et al. 2007).
With E = 2 for every gene it is algebraically identical to Livak (checked in `tests/testthat/test-engine.R`).

### Missing reference genes

Default: a sample lacking any selected reference gene is excluded. Optionally the remaining references are used (flagged).

## 4. Summaries

Per gene × treatment, on log2 RE (n = biological replicates):

- mean, SD, SEM = SD/√n, CI = mean ± t(1−α/2, n−1) × SEM
- fold change = 2^mean (geometric mean); CI = 2^CI
- % remaining = 100 × fold change; knockdown % = 100 − % remaining
- arithmetic mean and SD of linear RE are also reported (for reference only).

## 5. Statistics

All tests compare each treatment with the control **on log2 RE** (equivalently on ΔCt), where qPCR data are
approximately normal; linear fold changes are right-skewed and are never tested directly.

| Option | Unpaired | Paired (by batch or sample name) |
|---|---|---|
| Welch (default) | Welch two-sample t-test | paired t-test on batch means |
| Student | pooled-variance t-test | paired t-test |
| Rank | Mann-Whitney U (Hodges-Lehmann estimate & CI) | Wilcoxon signed-rank |
| Dunnett | `lm(log2RE ~ treatment)` + `multcomp::glht(mcp(treatment = "Dunnett"))` | `lm(log2RE ~ treatment + pair)` + Dunnett |

- Estimate = difference in mean log2 RE (treatment − control) with its CI → fold change and knockdown % with CI.
- Effect size: Hedges' g (unpaired) or g_z (paired).
- Multiple comparisons: Holm (default), Benjamini-Hochberg, Bonferroni, Hochberg or none — within each gene or across all comparisons. Dunnett p-values are already adjusted within gene.
- Omnibus test when ≥ 2 treatments: Welch ANOVA, one-way ANOVA, two-way ANOVA with pair block, or Kruskal-Wallis.
- Assumptions (informative only): Shapiro-Wilk per group (n ≥ 3), Brown-Forsythe (Levene on medians, n ≥ 3 per group).
- With n ≤ 3 per group, rank tests cannot reach p < 0.05; the app warns.

### Verdict

With threshold *k* % (default 70) and significance level α (default 0.05), using the point estimate of fold change (FC)
and the adjusted p-value:

| Condition | Verdict |
|---|---|
| FC ≤ 1 − k/100 and p_adj < α | Validated knockdown |
| FC ≤ 1 − k/100 and p_adj ≥ α | Knockdown ≥ threshold, not significant |
| FC < 1 and p_adj < α (above threshold) | Significant, below knockdown threshold |
| FC > 1 and p_adj < α | Significant increase |
| otherwise | No significant change |

## 6. Reference-gene stability

For each reference gene: mean Ct per treatment, largest difference between treatment means, one-way ANOVA across
treatments. A gene that shifts > 0.5 cycles with ANOVA p < 0.05 triggers a warning.
With ≥ 2 references, geNorm M (Vandesompele et al. 2002): M_j = mean over k ≠ j of SD_s(log2 RQ_j − log2 RQ_k).

## 7. Efficiency from standard curves

Per gene, linear regression Ct = a + b × log10(quantity):
E = 10^(−1/b), efficiency % = (E − 1) × 100. Flags: efficiency outside 90–110 %, R² < 0.98, fewer than 3 dilutions.

## 8. Figures

- Log2 and ΔCt axes: arithmetic mean ± SEM/SD/CI.
- Linear fold-change and % axes: geometric mean with back-transformed (asymmetric) error bars by default; arithmetic mean available.
- Significance brackets show the p-values of the chosen test (adjusted by default), so the figure and table always agree.

## 9. Verification

`tests/testthat/test-engine.R` checks:

- Livak ΔΔCt against an independent `pivot_wider` hand calculation;
- Pfaffl NRQ against a direct ratio of E^ΔCt with geometric-mean references;
- Livak ≡ Pfaffl when all E = 2;
- control-group mean log2 RE = 0;
- Welch p-values against `t.test()`;
- efficiency recovered from simulated standard curves;
- paired, rank, Dunnett and multiple-correction options;
- import of awkward files (decimal commas, semicolons, `Undetermined`, alternative column names).

## References

- Livak KJ, Schmittgen TD (2001) *Methods* 25:402–408.
- Pfaffl MW (2001) *Nucleic Acids Res* 29:e45.
- Vandesompele J et al. (2002) *Genome Biol* 3:research0034.
- Hellemans J et al. (2007) *Genome Biol* 8:R19.
- Bustin SA et al. (2009) *Clin Chem* 55:611–622.

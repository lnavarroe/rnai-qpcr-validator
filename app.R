# =============================================================================
#  RNAi/qPCR Validator
#  Relative quantification of RT-qPCR data for validating RNAi knockdowns
#
#  - Livak 2^-ddCt method (assumes 100% amplification efficiency)
#  - Pfaffl efficiency-corrected method, generalised to several reference
#    genes (geometric mean of reference quantities; Hellemans et al. 2007)
#  - Technical-replicate QC, reference-gene stability, standard-curve
#    efficiency estimation, statistics on the log2 scale, editable plots,
#    Excel/CSV/figure/methods-text exports.
#
#  Required packages: shiny, bslib, dplyr, tidyr, ggplot2, DT, openxlsx
#  Optional packages: svglite (SVG export), multcomp (Dunnett test)
# =============================================================================

required_pkgs <- c("shiny", "bslib", "dplyr", "tidyr", "ggplot2", "DT", "openxlsx")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  stop("RNAi/qPCR Validator needs these packages: ", paste(missing_pkgs, collapse = ", "),
       "\nInstall with: install.packages(c(", paste0('"', missing_pkgs, '"', collapse = ", "), "))")
}

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
})

APP_NAME    <- "RNAi/qPCR Validator"
APP_VERSION <- "3.0.1"
HAS_SVGLITE  <- requireNamespace("svglite", quietly = TRUE)
HAS_RAGG     <- requireNamespace("ragg", quietly = TRUE)
IS_MAC       <- identical(Sys.info()[["sysname"]], "Darwin")
HAS_MULTCOMP <- requireNamespace("multcomp", quietly = TRUE)

# =============================================================================
# 1. Small helpers
# =============================================================================

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.atomic(a) && is.na(a))) b else a
}

clean_names_simple <- function(x) {
  x <- tolower(trimws(x))
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

and_join <- function(x) if (length(x) <= 1) paste(x) else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])

safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_sd   <- function(x) if (sum(!is.na(x)) < 2) NA_real_ else stats::sd(x, na.rm = TRUE)

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 1e-4, "p < 0.0001",
                paste0("p = ", formatC(signif(p, 2), format = "fg", digits = 2, flag = "#"))))
}
p_stars <- function(p) {
  as.character(cut(p, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05, Inf),
                   labels = c("****", "***", "**", "*", "ns")))
}

info_tip <- function(text) {
  bslib::tooltip(tags$span("\u24D8", class = "text-muted ms-1", style = "cursor:help;"), text)
}

eff_id <- function(g) paste0("eff_", gsub("[^A-Za-z0-9]", "_", g))

# Column-name synonyms recognised in uploaded data (after name cleaning)
col_synonyms <- list(
  sample    = c("sample", "sample_name", "sample_id", "biological_replicate", "bio_rep",
                "biorep", "replicate"),
  treatment = c("treatment", "group", "condition", "trt", "sirna", "shrna", "dsrna",
                "construct", "treatment_group"),
  gene      = c("gene", "target", "target_name", "gene_name", "detector", "assay", "primer"),
  ct        = c("ct", "cq", "c_t", "c_q", "cp", "ct_value", "cq_value", "crt"),
  batch     = c("batch", "pair", "pairing", "experiment", "block", "exp", "experiment_id",
                "independent_experiment")
)

# Heuristics to pre-select reference genes and the control group
HK_REGEX   <- paste0("^(gapdh|gadph|actb|b[- ]?actin|actin|b2m|rplp0|18s|rn18s|hprt1?|tbp|ppia|",
                     "ubc|ywhaz|gusb|hmbs|sdha|eef1a1?|ef-?1a|rpl13a|rpl32|rp49|rpl19|rps\\d+|",
                     "act5c|alphatub84b|tub(ulin)?|ama-1|act-1|cdc-42|pmp-3|tba-1|ubq\\d*)$")
CTRL_REGEX <- paste0("(ctrl|control|scr|scram|non.?target|^nt$|^sint|^shnt|^nc$|sinc|shnc|",
                     "mock|gfp|lacz|luc|neg|untreated|vehicle|empty|^ev$)")
is_hk   <- function(g) grepl(HK_REGEX, g, ignore.case = TRUE)
is_ctrl <- function(t) grepl(CTRL_REGEX, t, ignore.case = TRUE)

# =============================================================================
# 2. Data import and standardisation
# =============================================================================

detect_delim <- function(header_line) {
  cnt <- c("\t" = lengths(regmatches(header_line, gregexpr("\t", header_line))),
           ";"  = lengths(regmatches(header_line, gregexpr(";", header_line))),
           ","  = lengths(regmatches(header_line, gregexpr(",", header_line))))
  if (all(cnt == 0)) NA_character_ else names(cnt)[which.max(cnt)]
}

read_ct_table <- function(text = NULL, path = NULL, filename = NULL) {
  fname <- filename %||% path %||% ""
  if (!is.null(path) && grepl("\\.xls$", fname, ignore.case = TRUE))
    stop("Legacy .xls files are not supported. Save the sheet as .xlsx, CSV or TSV.")
  if (!is.null(path) && grepl("\\.xlsx$", fname, ignore.case = TRUE)) {
    df <- openxlsx::read.xlsx(path, sheet = 1)
    df[] <- lapply(df, as.character)
    return(df)
  }
  lines <- if (!is.null(text)) strsplit(text, "\r?\n")[[1]] else
    readLines(path, warn = FALSE, encoding = "UTF-8")
  lines <- lines[nzchar(trimws(lines))]
  if (!length(lines)) stop("The data are empty.")
  lines[1] <- sub("^\uFEFF", "", lines[1])
  d <- detect_delim(lines[1])
  if (is.na(d)) {
    utils::read.table(text = lines, header = TRUE, colClasses = "character",
                      check.names = FALSE, strip.white = TRUE)
  } else {
    utils::read.delim(text = lines, sep = d, header = TRUE, colClasses = "character",
                      check.names = FALSE, strip.white = TRUE, quote = "\"",
                      na.strings = character(0))
  }
}

standardize_data <- function(df) {
  if (is.null(df) || !nrow(df)) stop("No rows found in the data.")
  names(df) <- clean_names_simple(names(df))
  found <- lapply(col_synonyms, function(s) intersect(s, names(df))[1])
  req_cols <- c("sample", "treatment", "gene", "ct")
  miss <- req_cols[vapply(found[req_cols], is.na, logical(1))]
  if (length(miss)) {
    stop("Could not find column(s): ", paste(miss, collapse = ", "),
         ". Columns present: ", paste(names(df), collapse = ", "),
         ". Accepted names are listed on the Help tab.")
  }
  ct_raw <- trimws(as.character(df[[found$ct]]))
  ct_num <- suppressWarnings(as.numeric(gsub(",", ".", ct_raw, fixed = TRUE)))
  out <- data.frame(
    sample    = trimws(as.character(df[[found$sample]])),
    treatment = trimws(as.character(df[[found$treatment]])),
    gene      = trimws(as.character(df[[found$gene]])),
    ct        = ct_num,
    ct_raw    = ct_raw,
    batch     = if (!is.na(found$batch)) trimws(as.character(df[[found$batch]])) else NA_character_,
    stringsAsFactors = FALSE
  )
  keep <- !is.na(out$sample) & nzchar(out$sample) &
          !is.na(out$treatment) & nzchar(out$treatment) &
          !is.na(out$gene) & nzchar(out$gene)
  out <- out[keep, , drop = FALSE]
  if (!nrow(out)) stop("No usable rows (sample, treatment and gene must be filled in).")
  out$well <- ave(seq_len(nrow(out)), out$treatment, out$sample, out$gene, FUN = seq_along)
  attr(out, "mapping") <- unlist(found)
  out
}

# =============================================================================
# 3. Technical replicates and QC
# =============================================================================

flag_outlier <- function(x, thresh, enabled) {
  out <- rep(FALSE, length(x))
  ok <- which(!is.na(x))
  if (!isTRUE(enabled) || length(ok) < 3 || stats::sd(x[ok]) <= thresh) return(out)
  dev <- abs(x - stats::median(x[ok]))
  dev[is.na(dev)] <- -Inf
  out[which.max(dev)] <- TRUE
  out
}

summarise_tech_reps <- function(d, max_ct = 35, exclude_late = TRUE, sd_thresh = 0.5,
                                drop_outlier = FALSE) {
  max_ct <- max_ct %||% Inf
  sd_thresh <- sd_thresh %||% 0.5
  d$late   <- !is.na(d$ct) & d$ct > max_ct
  d$ct_use <- if (isTRUE(exclude_late)) ifelse(d$late, NA_real_, d$ct) else d$ct
  d <- d %>%
    group_by(treatment, sample, gene) %>%
    mutate(outlier_removed = flag_outlier(ct_use, sd_thresh, drop_outlier)) %>%
    ungroup()
  d$ct_use[d$outlier_removed] <- NA_real_

  tech <- d %>%
    group_by(treatment, sample, gene) %>%
    summarise(
      batch          = dplyr::first(batch),
      n_wells        = dplyr::n(),
      n_undetermined = sum(is.na(ct)),
      n_late         = sum(late),
      n_removed      = sum(outlier_removed),
      n_used         = sum(!is.na(ct_use)),
      ct_mean        = safe_mean(ct_use),
      ct_sd          = safe_sd(ct_use),
      ct_values      = paste(ifelse(is.na(ct), "Undet.", sprintf("%.2f", ct)), collapse = "; "),
      .groups = "drop"
    )

  tech$flags <- vapply(seq_len(nrow(tech)), function(i) {
    r <- tech[i, ]
    f <- c(
      if (r$n_used == 0) "no valid Ct",
      if (!is.na(r$ct_sd) && r$ct_sd > sd_thresh) sprintf("tech SD %.2f > %.2f", r$ct_sd, sd_thresh),
      if (r$n_undetermined > 0) sprintf("%d/%d undetermined", r$n_undetermined, r$n_wells),
      if (r$n_late > 0) sprintf("%d late (Ct > %g)%s", r$n_late, max_ct,
                                if (isTRUE(exclude_late)) ", excluded" else ""),
      if (r$n_removed > 0) "outlier well removed",
      if (r$n_used == 1 && r$n_wells > 1) "single valid well"
    )
    if (length(f)) paste(f, collapse = "; ") else ""
  }, character(1))
  tech
}

# =============================================================================
# 4. Relative quantification + statistics
# =============================================================================

hedges_g <- function(x, y, paired = FALSE) {
  if (paired) {
    dlt <- x - y; n <- length(dlt)
    if (n < 3 || stats::sd(dlt) == 0) return(NA_real_)
    return(mean(dlt) / stats::sd(dlt) * (1 - 3 / (4 * (n - 1) - 1)))
  }
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2 || n2 < 2) return(NA_real_)
  sp <- sqrt(((n1 - 1) * stats::var(x) + (n2 - 1) * stats::var(y)) / (n1 + n2 - 2))
  if (!is.finite(sp) || sp == 0) return(NA_real_)
  (mean(x) - mean(y)) / sp * (1 - 3 / (4 * (n1 + n2) - 9))
}

# x = experimental values, y = control values (aligned when paired)
compare_two <- function(x, y, test, paired, conf) {
  res <- list(estimate = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, statistic = NA_real_,
              df = NA_real_, p = NA_real_, g = NA_real_, note = "")
  if (paired) {
    ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
    if (length(x) < 2) { res$note <- "fewer than 2 complete pairs"; return(res) }
  } else {
    x <- x[!is.na(x)]; y <- y[!is.na(y)]
    if (length(x) < 2 || length(y) < 2) { res$note <- "n < 2 in a group"; return(res) }
  }
  res$g <- hedges_g(x, y, paired)
  if (test %in% c("welch", "student", "dunnett")) {
    tt <- tryCatch(stats::t.test(x, y, paired = paired, var.equal = (test != "welch"),
                                 conf.level = conf), error = function(e) e)
    if (inherits(tt, "error")) { res$note <- conditionMessage(tt); return(res) }
    res$estimate  <- if (paired) unname(tt$estimate) else mean(x) - mean(y)
    res$ci_lo     <- tt$conf.int[1]; res$ci_hi <- tt$conf.int[2]
    res$statistic <- unname(tt$statistic); res$df <- unname(tt$parameter); res$p <- tt$p.value
  } else {
    wt <- tryCatch(suppressWarnings(stats::wilcox.test(x, y, paired = paired, conf.int = TRUE,
                                                       conf.level = conf)),
                   error = function(e) tryCatch(suppressWarnings(
                     stats::wilcox.test(x, y, paired = paired)), error = function(e2) e2))
    if (inherits(wt, "error")) { res$note <- conditionMessage(wt); return(res) }
    res$estimate  <- if (!is.null(wt$estimate)) unname(wt$estimate) else
      (if (paired) stats::median(x - y) else stats::median(x) - stats::median(y))
    if (!is.null(wt$conf.int)) { res$ci_lo <- wt$conf.int[1]; res$ci_hi <- wt$conf.int[2] }
    res$statistic <- unname(wt$statistic); res$p <- wt$p.value
    nmin <- if (paired) length(x) else min(length(x), length(y))
    if (nmin <= 3) res$note <- "rank test with n <= 3 per group cannot reach p < 0.05"
  }
  res
}

make_verdict <- function(fc, p_adj, alpha, kd_thresh) {
  thr <- 1 - kd_thresh / 100
  dplyr::case_when(
    is.na(fc) | is.na(p_adj)           ~ "Not testable",
    fc <= thr & p_adj < alpha          ~ "Validated knockdown",
    fc <= thr & p_adj >= alpha         ~ "Knockdown >= threshold, not significant",
    fc < 1 & p_adj < alpha             ~ "Significant, below knockdown threshold",
    fc > 1 & p_adj < alpha             ~ "Significant increase",
    TRUE                               ~ "No significant change"
  )
}

reference_stability <- function(d, refs, groups) {
  rd <- d %>% filter(gene %in% refs, !is.na(ct_mean))
  if (!nrow(rd)) return(data.frame())
  out <- lapply(refs, function(g) {
    x <- rd %>% filter(gene == g)
    by_trt <- x %>% group_by(treatment) %>%
      summarise(m = mean(ct_mean), n = dplyr::n(), .groups = "drop")
    p_anova <- NA_real_
    if (nrow(by_trt) >= 2 && all(by_trt$n >= 2)) {
      p_anova <- tryCatch(stats::anova(stats::lm(ct_mean ~ treatment, data = x))$`Pr(>F)`[1],
                          error = function(e) NA_real_)
    }
    data.frame(
      gene = g,
      mean_ct = mean(x$ct_mean),
      sd_ct = safe_sd(x$ct_mean),
      max_group_shift_cycles = max(by_trt$m) - min(by_trt$m),
      group_means = paste(sprintf("%s: %.2f", by_trt$treatment, by_trt$m), collapse = "; "),
      anova_p_treatment = p_anova,
      stringsAsFactors = FALSE
    )
  })
  out <- dplyr::bind_rows(out)
  # geNorm M (needs >= 2 reference genes)
  out$genorm_M <- NA_real_
  if (length(refs) >= 2) {
    w <- d %>% filter(gene %in% refs) %>%
      select(treatment, sample, gene, log2_rq) %>%
      tidyr::pivot_wider(names_from = gene, values_from = log2_rq)
    m <- as.matrix(w[, intersect(refs, names(w)), drop = FALSE])
    m <- m[stats::complete.cases(m), , drop = FALSE]
    if (nrow(m) >= 3) {
      for (j in colnames(m)) {
        others <- setdiff(colnames(m), j)
        out$genorm_M[out$gene == j] <- mean(vapply(others, function(k) stats::sd(m[, j] - m[, k]),
                                                    numeric(1)))
      }
    }
  }
  out
}

run_analysis <- function(tech, targets, refs, control, exps,
                         method = c("livak", "pfaffl"), eff = list(),
                         pairing = c("none", "batch", "sample"),
                         test = c("welch", "student", "wilcox", "dunnett"),
                         p_adjust = "holm", adjust_scope = c("gene", "all"),
                         conf_level = 0.95, alpha = 0.05, kd_thresh = 70,
                         missing_ref = c("drop", "available")) {
  method <- match.arg(method); pairing <- match.arg(pairing); test <- match.arg(test)
  adjust_scope <- match.arg(adjust_scope); missing_ref <- match.arg(missing_ref)
  msgs <- character()

  # ---- validate selections -------------------------------------------------
  if (!length(targets)) stop("Select at least one target gene.")
  if (!length(refs)) stop("Select at least one reference (housekeeping) gene.")
  both <- intersect(targets, refs)
  if (length(both)) stop("Gene(s) selected as both target and reference: ", paste(both, collapse = ", "))
  if (is.null(control) || !nzchar(control)) stop("Select the control treatment.")
  exps <- setdiff(exps, control)
  if (!length(exps)) stop("Select at least one experimental treatment different from the control.")
  if (!is.numeric(conf_level) || is.na(conf_level) || conf_level <= 0.5 || conf_level >= 1)
    stop("Confidence level must be between 0.5 and 1 (e.g. 0.95).")
  if (!is.numeric(alpha) || is.na(alpha) || alpha <= 0 || alpha >= 0.5)
    stop("Significance level must be between 0 and 0.5 (e.g. 0.05).")
  if (test == "dunnett" && !HAS_MULTCOMP) stop("The Dunnett test needs the 'multcomp' package.")
  groups <- c(control, exps)
  genes  <- c(targets, refs)
  d <- tech %>% filter(treatment %in% groups, gene %in% genes)
  miss_g <- setdiff(genes, unique(d$gene))
  if (length(miss_g)) stop("No data for gene(s) in the selected treatments: ", paste(miss_g, collapse = ", "))
  miss_t <- setdiff(groups, unique(d$treatment))
  if (length(miss_t)) stop("No data for treatment(s): ", paste(miss_t, collapse = ", "))

  # ---- amplification efficiencies -----------------------------------------
  E <- stats::setNames(rep(2, length(genes)), genes)
  if (method == "pfaffl") {
    for (g in genes) {
      v <- eff[[g]]
      if (!is.null(v) && is.finite(v)) E[g] <- v
    }
    bad <- names(E)[E <= 1 | E > 2.5]
    if (length(bad)) stop("Efficiency must be an amplification factor between 1 and 2.5 (2 = 100%). Check: ",
                          paste(bad, collapse = ", "))
    odd <- names(E)[E < 1.8 | E > 2.2]
    if (length(odd)) msgs <- c(msgs, sprintf("Efficiency outside 90-110%% (E 1.8-2.2) for %s; check the assay.",
                                             paste(odd, collapse = ", ")))
  }

  # ---- pairing / blocking -----------------------------------------------
  paired <- pairing != "none"
  d$pair_id <- switch(pairing, none = NA_character_, batch = d$batch, sample = d$sample)
  if (pairing == "batch" && all(is.na(d$batch)))
    stop("Paired analysis by batch requires a Batch/Experiment column in the data.")
  if (paired) {
    shared <- intersect(d$pair_id[d$treatment == control], d$pair_id[d$treatment %in% exps])
    if (!length(shared))
      stop("Paired design selected, but no ", if (pairing == "batch") "batch" else "sample name",
           " is shared between the control and the other treatments. Use 'Independent groups'",
           if (pairing == "sample") " or add a Batch/Experiment column" else "", ".")
  }

  # ---- calibrator: mean control Ct per gene (per pair when paired) ---------
  ctrl <- d %>% filter(treatment == control)
  if (!paired) {
    cal <- ctrl %>% group_by(gene) %>% summarise(cal_ct = safe_mean(ct_mean), .groups = "drop")
    d <- d %>% left_join(cal, by = "gene")
  } else {
    cal <- ctrl %>% group_by(pair_id, gene) %>% summarise(cal_ct = safe_mean(ct_mean), .groups = "drop")
    d <- d %>% left_join(cal, by = c("pair_id", "gene"))
    nocal <- unique(d$pair_id[is.na(d$cal_ct) & !is.na(d$ct_mean)])
    if (length(nocal)) msgs <- c(msgs, sprintf("No control sample for pair/batch %s; those samples are excluded.",
                                               paste(nocal, collapse = ", ")))
  }
  d$E <- unname(E[d$gene])
  # log2 relative quantity of each gene vs the calibrator, efficiency weighted
  d$log2_rq <- log2(d$E) * (d$cal_ct - d$ct_mean)

  # ---- per-sample reference factor ----------------------------------------
  n_refs <- length(refs)
  refd <- d %>% filter(gene %in% refs) %>%
    group_by(treatment, sample) %>%
    summarise(
      n_ref_ok    = sum(!is.na(ct_mean)),
      ref_missing = paste(gene[is.na(ct_mean)], collapse = ", "),
      ref_ct_all  = safe_mean(ct_mean),
      ref_rq_all  = safe_mean(log2_rq),
      .groups = "drop"
    ) %>%
    mutate(
      use_ref   = n_ref_ok == n_refs | (missing_ref == "available" & n_ref_ok > 0),
      ref_ct    = ifelse(use_ref, ref_ct_all, NA_real_),
      ref_log2_rq = ifelse(use_ref, ref_rq_all, NA_real_)
    ) %>% select(-ref_ct_all, -ref_rq_all, -use_ref)

  s <- d %>% filter(gene %in% targets) %>%
    select(gene, treatment, sample, pair_id, batch, E, ct_target = ct_mean, ct_sd_target = ct_sd,
           n_wells_used = n_used, cal_ct, log2_rq_target = log2_rq, qc_flags = flags) %>%
    left_join(refd, by = c("treatment", "sample"))

  # Livak quantities (reported for both methods)
  s$dct <- s$ct_target - s$ref_ct
  if (!paired) {
    cd <- s %>% filter(treatment == control) %>% group_by(gene) %>%
      summarise(ctrl_dct = safe_mean(dct), .groups = "drop")
    s <- s %>% left_join(cd, by = "gene")
  } else {
    cd <- s %>% filter(treatment == control) %>% group_by(gene, pair_id) %>%
      summarise(ctrl_dct = safe_mean(dct), .groups = "drop")
    s <- s %>% left_join(cd, by = c("gene", "pair_id"))
  }
  s$ddct <- s$dct - s$ctrl_dct

  # Primary quantity: log2 relative expression
  #   Livak : -ddCt
  #   Pfaffl: log2 NRQ = log2(E_t^dCt_t) - mean_r log2(E_r^dCt_r)  (geometric mean of refs)
  s$log2_rel <- if (method == "livak") -s$ddct else s$log2_rq_target - s$ref_log2_rq
  s$rel_expression <- 2^s$log2_rel
  s$pct_remaining  <- 100 * s$rel_expression

  s$excluded_reason <- dplyr::case_when(
    is.na(s$ct_target)                        ~ "no valid target Ct",
    is.na(s$ref_ct)                           ~ paste0("reference missing: ", s$ref_missing),
    is.na(s$cal_ct) | is.na(s$ctrl_dct)       ~ "no control in pair/batch",
    is.na(s$log2_rel)                         ~ "not computable",
    TRUE ~ ""
  )
  s$ref_missing[s$n_ref_ok == n_refs] <- ""
  if (any(s$ref_missing != "" & s$excluded_reason == "" & !is.na(s$ref_missing)))
    msgs <- c(msgs, "Some samples were normalised with an incomplete set of reference genes (see Per-sample table).")
  excl <- s %>% filter(excluded_reason != "")
  if (nrow(excl)) {
    items <- unique(sprintf("%s/%s/%s (%s)", excl$gene, excl$treatment, excl$sample, excl$excluded_reason))
    msgs <- c(msgs, sprintf("%d target measurement(s) excluded: %s%s", nrow(excl),
                            paste(utils::head(items, 10), collapse = "; "),
                            if (length(items) > 10) sprintf("; ... and %d more (see Per-sample table)", length(items) - 10) else ""))
  }
  s$treatment <- factor(s$treatment, levels = groups)
  s$gene <- factor(s$gene, levels = targets)
  s <- s %>% arrange(gene, treatment, sample)
  ok <- s %>% filter(excluded_reason == "")

  # ---- group summary -----------------------------------------------------
  qz <- function(n) ifelse(n > 1, stats::qt((1 + conf_level) / 2, pmax(n - 1, 1)), NA_real_)
  grp <- ok %>% group_by(gene, treatment) %>%
    summarise(
      n            = dplyr::n(),
      mean_ct_target = mean(ct_target),
      mean_ct_ref  = mean(ref_ct),
      mean_dct     = mean(dct),
      sd_dct       = safe_sd(dct),
      mean_log2    = mean(log2_rel),
      sd_log2      = safe_sd(log2_rel),
      arith_mean_fc = mean(rel_expression),
      sd_fc_arith  = safe_sd(rel_expression),
      .groups = "drop"
    ) %>%
    mutate(
      sem_log2   = sd_log2 / sqrt(n),
      ci_lo_log2 = mean_log2 - qz(n) * sem_log2,
      ci_hi_log2 = mean_log2 + qz(n) * sem_log2,
      fold_change_geomean = 2^mean_log2,
      fc_ci_lo   = 2^ci_lo_log2,
      fc_ci_hi   = 2^ci_hi_log2,
      sem_fc_arith = sd_fc_arith / sqrt(n),
      pct_remaining = 100 * fold_change_geomean,
      knockdown_pct = 100 - pct_remaining
    )
  small <- grp %>% filter(n < 3)
  if (nrow(small)) msgs <- c(msgs, sprintf("Fewer than 3 biological replicates in: %s. Statistics will be unreliable.",
                                           paste(sprintf("%s/%s (n=%d)", small$gene, small$treatment, small$n), collapse = "; ")))

  # ---- comparisons vs control ---------------------------------------------
  stat_rows <- list()
  global_rows <- list()
  for (g in targets) {
    dg <- ok %>% filter(gene == g)
    yc_all <- dg %>% filter(treatment == control)
    present <- intersect(exps, as.character(unique(dg$treatment)))

    dunnett_tab <- NULL
    if (test == "dunnett" && length(present) >= 1 && nrow(yc_all) >= 2) {
      dd <- dg %>% filter(treatment %in% c(control, present)) %>% droplevels()
      dd$treatment <- factor(as.character(dd$treatment), levels = c(control, present))
      fit <- tryCatch({
        if (paired) stats::lm(log2_rel ~ treatment + factor(pair_id), data = dd)
        else stats::lm(log2_rel ~ treatment, data = dd)
      }, error = function(e) NULL)
      if (!is.null(fit)) {
        set.seed(1)
        gl <- tryCatch(multcomp::glht(fit, linfct = multcomp::mcp(treatment = "Dunnett")),
                       error = function(e) NULL)
        if (!is.null(gl)) {
          sm <- summary(gl); ci <- stats::confint(gl, level = conf_level)$confint
          dunnett_tab <- data.frame(treatment = present, estimate = unname(sm$test$coefficients),
                                    statistic = unname(sm$test$tstat), p = unname(sm$test$pvalues),
                                    ci_lo = unname(ci[, "lwr"]), ci_hi = unname(ci[, "upr"]),
                                    df = fit$df.residual, stringsAsFactors = FALSE)
        }
      }
    }

    for (tr in exps) {
      xe <- dg %>% filter(treatment == tr)
      if (paired) {
        pc <- yc_all %>% group_by(pair_id) %>% summarise(y = mean(log2_rel), .groups = "drop")
        pe <- xe %>% group_by(pair_id) %>% summarise(x = mean(log2_rel), .groups = "drop")
        pj <- inner_join(pe, pc, by = "pair_id")
        x <- pj$x; y <- pj$y
      } else {
        x <- xe$log2_rel; y <- yc_all$log2_rel
      }
      cmp <- compare_two(x, y, if (test == "dunnett") "student" else test, paired, conf_level)
      test_label <- switch(test,
                           welch   = if (paired) "Paired t-test" else "Welch's t-test",
                           student = if (paired) "Paired t-test" else "Student's t-test",
                           wilcox  = if (paired) "Wilcoxon signed-rank" else "Mann-Whitney U",
                           dunnett = if (paired) "Dunnett (ANOVA with pair block)" else "Dunnett (one-way ANOVA)")
      if (!is.null(dunnett_tab) && tr %in% dunnett_tab$treatment) {
        r <- dunnett_tab[dunnett_tab$treatment == tr, ]
        cmp$estimate <- r$estimate; cmp$ci_lo <- r$ci_lo; cmp$ci_hi <- r$ci_hi
        cmp$statistic <- r$statistic; cmp$df <- r$df; cmp$p <- r$p
      }
      stat_rows[[length(stat_rows) + 1]] <- data.frame(
        gene = g, treatment = tr, control = control,
        n_control = if (paired) length(y) else sum(!is.na(y)),
        n_treatment = if (paired) length(x) else sum(!is.na(x)),
        test = test_label,
        log2_fc = cmp$estimate, log2_fc_ci_lo = cmp$ci_lo, log2_fc_ci_hi = cmp$ci_hi,
        statistic = cmp$statistic, df = cmp$df, p_value = cmp$p,
        hedges_g = cmp$g, note = cmp$note, stringsAsFactors = FALSE)
    }

    # omnibus test when >= 2 treatments vs control
    if (length(present) >= 2) {
      dd <- dg %>% filter(treatment %in% c(control, present)) %>% droplevels()
      gp <- tryCatch({
        if (paired && test != "wilcox") {
          list(stats::anova(stats::lm(log2_rel ~ treatment + factor(pair_id), data = dd))$`Pr(>F)`[1],
               "Two-way ANOVA (treatment + pair)")
        } else if (test == "welch") {
          list(stats::oneway.test(log2_rel ~ treatment, data = dd, var.equal = FALSE)$p.value, "Welch ANOVA")
        } else if (test == "wilcox") {
          list(stats::kruskal.test(log2_rel ~ treatment, data = dd)$p.value, "Kruskal-Wallis")
        } else {
          list(stats::anova(stats::lm(log2_rel ~ treatment, data = dd))$`Pr(>F)`[1], "One-way ANOVA")
        }
      }, error = function(e) list(NA_real_, "not computable"))
      global_rows[[length(global_rows) + 1]] <- data.frame(gene = g, omnibus_test = gp[[2]],
                                                           omnibus_p = gp[[1]], stringsAsFactors = FALSE)
    }
  }
  st <- dplyr::bind_rows(stat_rows)

  # multiplicity
  if (test == "dunnett") {
    st$p_adj <- st$p_value
    st$p_adj_method <- "Dunnett (within gene)"
  } else if (p_adjust == "none") {
    st$p_adj <- st$p_value; st$p_adj_method <- "none"
  } else if (adjust_scope == "gene") {
    st <- st %>% group_by(gene) %>% mutate(p_adj = stats::p.adjust(p_value, p_adjust)) %>% ungroup()
    st$p_adj_method <- paste0(p_adjust, " (within gene)")
  } else {
    st$p_adj <- stats::p.adjust(st$p_value, p_adjust)
    st$p_adj_method <- paste0(p_adjust, " (all comparisons)")
  }
  st <- st %>% mutate(
    fold_change = 2^log2_fc, fc_ci_lo = 2^log2_fc_ci_lo, fc_ci_hi = 2^log2_fc_ci_hi,
    pct_remaining = 100 * fold_change,
    knockdown_pct = 100 * (1 - fold_change),
    knockdown_ci_lo = 100 * (1 - fc_ci_hi), knockdown_ci_hi = 100 * (1 - fc_ci_lo),
    significant = !is.na(p_adj) & p_adj < alpha,
    verdict = make_verdict(fold_change, p_adj, alpha, kd_thresh)
  )
  if (length(global_rows)) st <- st %>% left_join(dplyr::bind_rows(global_rows), by = "gene")
  else { st$omnibus_test <- NA_character_; st$omnibus_p <- NA_real_ }
  st <- st %>% select(gene, treatment, control, n_control, n_treatment, test, fold_change, fc_ci_lo, fc_ci_hi,
                      pct_remaining, knockdown_pct, knockdown_ci_lo, knockdown_ci_hi, log2_fc,
                      log2_fc_ci_lo, log2_fc_ci_hi, statistic, df, p_value, p_adj, p_adj_method,
                      significant, verdict, hedges_g, omnibus_test, omnibus_p, note)
  if (test == "wilcox") msgs <- c(msgs, "Rank-test estimates are Hodges-Lehmann shifts of log2 expression, not mean differences.")

  # ---- assumptions ---------------------------------------------------------
  assum <- ok %>% group_by(gene, treatment) %>%
    summarise(n = dplyr::n(),
              shapiro_p = if (dplyr::n() >= 3 && stats::sd(log2_rel) > 0)
                stats::shapiro.test(log2_rel)$p.value else NA_real_,
              sd_log2 = safe_sd(log2_rel), .groups = "drop")
  bf <- ok %>% group_by(gene) %>% group_modify(function(x, k) {
    p <- tryCatch({
      x <- x %>% group_by(treatment) %>% mutate(dev = abs(log2_rel - stats::median(log2_rel))) %>% ungroup()
      if (length(unique(x$treatment)) < 2 || any(table(x$treatment) < 3)) NA_real_ else
        suppressWarnings(stats::anova(stats::lm(dev ~ treatment, data = x))$`Pr(>F)`[1])
    }, error = function(e) NA_real_)
    data.frame(brown_forsythe_p = p)
  }) %>% ungroup()
  assum <- assum %>% left_join(bf, by = "gene")

  # ---- reference genes -----------------------------------------------------
  refstab <- reference_stability(d, refs, groups)
  if (nrow(refstab)) {
    shifty <- refstab %>% filter(max_group_shift_cycles > 0.5 & !is.na(anova_p_treatment) & anova_p_treatment < 0.05)
    if (nrow(shifty)) msgs <- c(msgs, sprintf(
      "Reference gene(s) %s differ between treatments (> 0.5 cycles, ANOVA p < 0.05). They may respond to the treatment; consider other references.",
      paste(shifty$gene, collapse = ", ")))
    if (length(refs) == 1) msgs <- c(msgs, "Only one reference gene: MIQE guidelines recommend at least two validated reference genes.")
  }

  n_flag <- sum(nzchar(d$flags))
  if (n_flag) msgs <- c(msgs, sprintf("%d sample/gene combinations carry QC flags (see Data tab).", n_flag))

  params <- list(method = method, targets = targets, refs = refs, control = control, exps = exps,
                 efficiencies = E, pairing = pairing, test = test, p_adjust = p_adjust,
                 adjust_scope = adjust_scope, conf_level = conf_level, alpha = alpha,
                 kd_thresh = kd_thresh, missing_ref = missing_ref)

  list(samples = s, groups = grp, stats = st, assumptions = assum, refs = refstab,
       tech = d, params = params, messages = unique(msgs))
}

# =============================================================================
# 5. Standard curves (efficiency estimation)
# =============================================================================

fit_std_curves <- function(df, log_input = FALSE) {
  names(df) <- clean_names_simple(names(df))
  gcol <- intersect(col_synonyms$gene, names(df))[1]
  ccol <- intersect(col_synonyms$ct, names(df))[1]
  qcol <- intersect(c("quantity", "qty", "dilution", "concentration", "conc", "input", "amount",
                      "copies", "copy_number", "log10_quantity", "log_quantity",
                      "starting_quantity", "sq"), names(df))[1]
  if (any(is.na(c(gcol, ccol, qcol))))
    stop("Standard-curve data need columns Gene, Quantity (or Dilution) and Ct.")
  x <- data.frame(gene = trimws(df[[gcol]]),
                  q = suppressWarnings(as.numeric(gsub(",", ".", df[[qcol]], fixed = TRUE))),
                  ct = suppressWarnings(as.numeric(gsub(",", ".", df[[ccol]], fixed = TRUE))),
                  stringsAsFactors = FALSE)
  x <- x[!is.na(x$q) & !is.na(x$ct) & nzchar(x$gene), ]
  if (!log_input) { x <- x[x$q > 0, ]; x$log10_q <- log10(x$q) } else x$log10_q <- x$q
  fits <- lapply(split(x, x$gene), function(z) {
    if (length(unique(z$log10_q)) < 3) {
      return(data.frame(gene = z$gene[1], n_points = nrow(z), n_dilutions = length(unique(z$log10_q)),
                        slope = NA, intercept = NA, r_squared = NA, E = NA, efficiency_pct = NA,
                        assessment = "needs >= 3 dilutions"))
    }
    f <- stats::lm(ct ~ log10_q, data = z)
    sl <- unname(stats::coef(f)[2]); r2 <- summary(f)$r.squared
    E <- 10^(-1 / sl)
    data.frame(gene = z$gene[1], n_points = nrow(z), n_dilutions = length(unique(z$log10_q)),
               slope = sl, intercept = unname(stats::coef(f)[1]), r_squared = r2,
               E = E, efficiency_pct = (E - 1) * 100,
               assessment = paste(c(if ((E - 1) * 100 < 90 || (E - 1) * 100 > 110) "efficiency outside 90-110%",
                                    if (r2 < 0.98) "R\u00B2 < 0.98"), collapse = "; ") %||% "",
               stringsAsFactors = FALSE)
  })
  fits <- dplyr::bind_rows(fits)
  fits$assessment[is.na(fits$assessment) | fits$assessment == ""] <- "OK"
  list(data = x, fits = fits)
}

# =============================================================================
# 6. Example data (simulated siRNA experiment)
# =============================================================================

make_example_data <- function(seed = 20261215) {
  set.seed(seed)
  trts  <- c("siNT", "siKIF11", "siPLK1")
  genes <- c("KIF11", "PLK1", "GAPDH", "ACTB")
  E     <- c(KIF11 = 1.93, PLK1 = 1.97, GAPDH = 2.00, ACTB = 1.96)
  base  <- c(KIF11 = 24.6, PLK1 = 25.9, GAPDH = 17.3, ACTB = 16.5)
  truth <- matrix(1, 3, 4, dimnames = list(trts, genes))
  truth["siKIF11", "KIF11"] <- 0.18
  truth["siPLK1", "PLK1"]   <- 0.32
  truth["siKIF11", "PLK1"]  <- 0.90
  rows <- list()
  for (b in 1:4) {
    batch_shift <- stats::rnorm(1, 0, 0.3)
    for (t in trts) {
      load <- stats::rnorm(1, 0, 0.35)
      for (g in genes) {
        bio <- stats::rnorm(1, 0, if (g %in% c("GAPDH", "ACTB")) 0.10 else 0.22)
        mu <- base[g] + batch_shift + load - log(truth[t, g] * 2^bio) / log(E[g])
        ct <- mu + stats::rnorm(3, 0, 0.10)
        rows[[length(rows) + 1]] <- data.frame(Sample = paste0(t, "_R", b), Treatment = t, Gene = g,
                                               Batch = paste0("Exp", b), Ct = sprintf("%.2f", ct))
      }
    }
  }
  df <- dplyr::bind_rows(rows)
  i <- which(df$Sample == "siPLK1_R2" & df$Gene == "PLK1")[3]; df$Ct[i] <- "Undetermined"
  j <- which(df$Sample == "siNT_R3" & df$Gene == "KIF11")[2]; df$Ct[j] <- sprintf("%.2f", as.numeric(df$Ct[j]) + 1.6)
  df
}

make_example_std <- function(seed = 7) {
  set.seed(seed)
  E <- c(KIF11 = 1.93, PLK1 = 1.97, GAPDH = 2.00, ACTB = 1.96)
  q <- c(1, 0.2, 0.04, 0.008, 0.0016)
  rows <- list()
  for (g in names(E)) for (qq in q) {
    ct <- 20 - log(qq) / log(E[g]) + stats::rnorm(3, 0, 0.08)
    rows[[length(rows) + 1]] <- data.frame(Gene = g, Quantity = qq, Ct = round(ct, 2))
  }
  dplyr::bind_rows(rows)
}

df_to_tsv <- function(df) {
  paste(c(paste(names(df), collapse = "\t"),
          apply(df, 1, function(r) paste(trimws(r), collapse = "\t"))), collapse = "\n")
}

# =============================================================================
# 7. Plotting
# =============================================================================

PALETTES <- list(
  "Okabe-Ito (colour-blind safe)" = c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00",
                                      "#CC79A7", "#F0E442", "#999999", "#000000"),
  "JCO"    = c("#0073C2", "#EFC000", "#868686", "#CD534C", "#7AA6DC", "#003C67", "#8F7700", "#3B3B3B", "#A73030", "#4A6990"),
  "NPG"    = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85"),
  "Lancet" = c("#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6", "#1B1919"),
  "AAAS"   = c("#3B4992", "#EE0000", "#008B45", "#631879", "#008280", "#BB0021", "#5F559B", "#A20056", "#808180", "#1B1919"),
  "NEJM"   = c("#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1", "#6F99AD", "#FFDC91", "#EE4C97"),
  "JAMA"   = c("#374E55", "#DF8F44", "#00A1D5", "#B24745", "#79AF97", "#6A6599", "#80796B"),
  "Viridis" = NULL, "Greys" = NULL, "Custom" = NULL
)

get_palette <- function(name, groups, custom = "", control_grey = FALSE) {
  n <- length(groups)
  k <- if (control_grey) max(n - 1, 1) else n
  cols <- switch(name,
    "Viridis" = scales::viridis_pal(end = 0.9)(k),
    "Greys"   = grDevices::grey.colors(k, start = 0.25, end = 0.85),
    "Custom"  = {
      cc <- trimws(strsplit(custom %||% "", "[,; ]+")[[1]])
      cc <- cc[nzchar(cc)]
      cc <- cc[vapply(cc, function(z) !inherits(try(grDevices::col2rgb(z), silent = TRUE), "try-error"), logical(1))]
      if (!length(cc)) PALETTES[[1]] else cc
    },
    PALETTES[[name]] %||% PALETTES[[1]])
  cols <- rep_len(cols, k)
  if (control_grey) cols <- c("#BDBDBD", cols)[seq_len(n)]
  stats::setNames(cols, groups)
}

darken <- function(col, f = 0.6) {
  m <- grDevices::col2rgb(col) * f
  grDevices::rgb(m[1, ], m[2, ], m[3, ], maxColorValue = 255)
}

Y_SCALES <- c("log2 relative expression (\u2212\u0394\u0394Ct / log2 NRQ)" = "log2",
              "Fold change (linear axis)" = "fc",
              "Fold change (log2-spaced axis)" = "fc_log",
              "% mRNA remaining (control = 100%)" = "pct",
              "\u0394Ct (Ct target \u2212 Ct reference)" = "dct")

scale_y_trans <- function(trans, ...) {
  if (utils::packageVersion("ggplot2") >= "3.5.0") ggplot2::scale_y_continuous(transform = trans, ...)
  else ggplot2::scale_y_continuous(trans = trans, ...)
}

default_ylab <- function(scale, method) {
  switch(scale,
         log2   = if (method == "livak") "log2 relative expression (\u2212\u0394\u0394Ct)" else "log2 normalised relative expression",
         fc     = "Relative expression (fold change)",
         fc_log = "Relative expression (fold change)",
         pct    = "mRNA remaining (% of control)",
         dct    = "\u0394Ct (Ct target \u2212 Ct reference)")
}

make_qpcr_plot <- function(res, o) {
  method <- res$params$method
  control <- res$params$control
  genes  <- o$genes %||% res$params$targets
  groups <- o$groups %||% c(control, res$params$exps)
  groups <- groups[groups %in% c(control, res$params$exps)]
  if (!length(genes) || !length(groups)) stop("Select at least one gene and one group to plot.")
  sc <- o$y_scale %||% "log2"
  summary_type <- if (sc == "fc_log") "geometric" else (o$summary_type %||% "geometric")
  err_type <- o$error_type %||% "sem"
  conf <- res$params$conf_level

  pts <- res$samples %>% filter(excluded_reason == "", gene %in% genes,
                                as.character(treatment) %in% groups) %>%
    mutate(gene = factor(as.character(gene), levels = genes),
           treatment = factor(as.character(treatment), levels = groups))
  if (!nrow(pts)) stop("No data for the selected genes/groups.")
  pts$pair_id <- ifelse(is.na(pts$pair_id), pts$batch, pts$pair_id)
  base_val <- if (sc == "dct") pts$dct else pts$log2_rel
  to_scale <- switch(sc, log2 = identity, dct = identity, fc = function(v) 2^v,
                     fc_log = function(v) 2^v, pct = function(v) 100 * 2^v)
  pts$y <- if (sc == "dct") pts$dct else to_scale(pts$log2_rel)
  pts$v <- base_val

  err_fun <- function(x) {
    n <- sum(!is.na(x)); s <- safe_sd(x)
    switch(err_type, sd = s, sem = s / sqrt(n),
           ci = if (n > 1) stats::qt((1 + conf) / 2, n - 1) * s / sqrt(n) else NA_real_, none = 0)
  }
  sm <- pts %>% group_by(gene, treatment) %>%
    summarise(m_v = mean(v), e_v = err_fun(v), m_y = mean(y), e_y = err_fun(y), n = dplyr::n(), .groups = "drop")
  if (sc %in% c("log2", "dct") || summary_type == "geometric") {
    sm$center <- to_scale(sm$m_v); sm$lo <- to_scale(sm$m_v - sm$e_v); sm$hi <- to_scale(sm$m_v + sm$e_v)
  } else {
    sm$center <- sm$m_y; sm$lo <- sm$m_y - sm$e_y; sm$hi <- sm$m_y + sm$e_y
  }
  sm$lo[is.na(sm$lo)] <- sm$center[is.na(sm$lo)]; sm$hi[is.na(sm$hi)] <- sm$center[is.na(sm$hi)]
  sm$xpos <- as.numeric(sm$treatment)

  baseline <- switch(sc, log2 = 0, dct = 0, fc = 0, fc_log = 1, pct = 0)
  is_log_axis <- sc == "fc_log"
  tf  <- if (is_log_axis) log2 else identity
  itf <- if (is_log_axis) function(v) 2^v else identity
  if (!is_log_axis && isTRUE(o$reverse_y)) { tf <- function(v) -v; itf <- function(v) -v }

  pal <- get_palette(o$palette %||% "Okabe-Ito (colour-blind safe)", groups, o$custom_cols,
                     isTRUE(o$control_grey) && control %in% groups)
  outline <- switch(o$outline %||% "black", black = "black", none = NA, darker = NULL)
  geom <- o$geom %||% "bar"
  bw <- o$bar_width %||% 0.6
  fill_alpha <- o$fill_alpha %||% 0.85
  lw <- o$line_width %||% 0.6

  p <- ggplot(pts, aes(x = treatment, y = y)) + geom_blank()

  # reference / threshold lines (drawn first, behind the data)
  if (isTRUE(o$ref_line) && sc != "dct") {
    p <- p + geom_hline(yintercept = switch(sc, log2 = 0, fc = 1, fc_log = 1, pct = 100),
                        linetype = "dashed", colour = "grey45", linewidth = 0.4)
  }
  if (isTRUE(o$kd_line) && sc != "dct") {
    r <- 1 - res$params$kd_thresh / 100
    p <- p + geom_hline(yintercept = switch(sc, log2 = log2(r), fc = r, fc_log = r, pct = 100 * r),
                        linetype = "dotted", colour = "#B2182B", linewidth = 0.5)
  }

  # main geometry
  if (geom == "bar") {
    rect <- sm %>% mutate(ymin = pmin(baseline, center), ymax = pmax(baseline, center),
                          xmin = xpos - bw / 2, xmax = xpos + bw / 2)
    if (is.null(outline)) {
      p <- p + geom_rect(data = rect, inherit.aes = FALSE,
                         aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = treatment,
                             colour = treatment), linewidth = lw, alpha = fill_alpha)
    } else {
      p <- p + geom_rect(data = rect, inherit.aes = FALSE,
                         aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = treatment),
                         colour = outline, linewidth = lw, alpha = fill_alpha)
    }
  } else if (geom == "box") {
    if (is.null(outline)) {
      p <- p + geom_boxplot(aes(fill = treatment, colour = treatment), width = bw, outlier.shape = NA,
                            alpha = fill_alpha, linewidth = lw)
    } else {
      p <- p + geom_boxplot(aes(fill = treatment), width = bw, outlier.shape = NA, alpha = fill_alpha,
                            colour = outline %||% "black", linewidth = lw)
    }
  } else if (geom == "violin") {
    p <- p + geom_violin(aes(fill = treatment), width = bw * 1.3, alpha = fill_alpha, scale = "width",
                         colour = if (is.null(outline)) "grey20" else outline, linewidth = lw, trim = FALSE)
  }

  # error bars + mean marker
  show_err <- err_type != "none" && (geom %in% c("bar", "dot") || isTRUE(o$overlay_mean))
  if (show_err) {
    eb <- sm
    if (geom == "bar" && identical(o$error_dir, "up")) {
      up <- eb$center >= baseline
      eb$lo <- ifelse(up, eb$center, eb$lo); eb$hi <- ifelse(up, eb$hi, eb$center)
    }
    p <- p + geom_errorbar(data = eb, inherit.aes = FALSE,
                           aes(x = xpos, ymin = lo, ymax = hi),
                           width = o$error_width %||% 0.25, linewidth = lw, colour = "black")
  }
  if (geom == "dot" || (isTRUE(o$overlay_mean) && geom %in% c("box", "violin"))) {
    p <- p + geom_segment(data = sm, inherit.aes = FALSE,
                          aes(x = xpos - bw / 2.5, xend = xpos + bw / 2.5, y = center, yend = center),
                          linewidth = lw * 2, colour = "black", lineend = "butt")
  }

  # individual biological replicates
  if (isTRUE(o$show_points)) {
    connect <- isTRUE(o$connect_pairs) && !all(is.na(pts$pair_id))
    jit <- if (connect) 0 else (o$jitter %||% 0.12)
    pos <- position_jitter(width = jit, height = 0, seed = 1)
    if (connect) {
      p <- p + geom_line(aes(group = interaction(gene, pair_id)), colour = "grey55", linewidth = 0.35)
    }
    pcol <- o$point_colour %||% "black"
    shape_map <- isTRUE(o$shape_by_pair) && !all(is.na(pts$pair_id))
    psize <- o$point_size %||% 2.2; palpha <- o$point_alpha %||% 0.9
    if (pcol == "group") {
      if (shape_map) {
        p <- p + geom_point(aes(colour = treatment, shape = pair_id), position = pos, size = psize, alpha = palpha)
      } else {
        p <- p + geom_point(aes(colour = treatment), position = pos, size = psize, alpha = palpha)
      }
    } else if (pcol == "white") {
      if (shape_map) {
        p <- p + geom_point(aes(shape = pair_id), position = pos, size = psize, alpha = palpha,
                            fill = "white", colour = "black", stroke = 0.6)
      } else {
        p <- p + geom_point(position = pos, size = psize, alpha = palpha, shape = 21,
                            fill = "white", colour = "black", stroke = 0.6)
      }
    } else {
      if (shape_map) {
        p <- p + geom_point(aes(shape = pair_id), position = pos, size = psize, alpha = palpha, colour = pcol)
      } else {
        p <- p + geom_point(position = pos, size = psize, alpha = palpha, colour = pcol)
      }
    }
    if (shape_map) {
      shp <- if (pcol == "white") c(21, 24, 22, 23, 25) else c(16, 17, 15, 18, 8, 3, 4, 1, 2, 0)
      p <- p + scale_shape_manual(values = rep_len(shp, length(unique(pts$pair_id))), name = "Pair / batch",
                                  guide = guide_legend(order = 2))
    }
  }

  # significance brackets (from the analysis table: same test as reported)
  sig <- o$sig_display %||% "stars"
  if (sig != "none") {
    st <- res$stats %>% filter(gene %in% genes, treatment %in% groups, control %in% groups)
    pcol_name <- if (identical(o$p_which, "raw")) "p_value" else "p_adj"
    st$pp <- st[[pcol_name]]
    st <- st %>% filter(!is.na(pp))
    if (isTRUE(o$hide_ns)) st <- st %>% filter(pp < res$params$alpha)
    if (nrow(st)) {
      ytops <- bind_rows(pts %>% transmute(gene, val = y), sm %>% transmute(gene, val = hi),
                         sm %>% transmute(gene, val = center))
      if (geom == "violin") {
        ytops <- bind_rows(ytops, pts %>% group_by(gene) %>%
                             summarise(val = itf(max(tf(y)) + 0.25 * diff(range(tf(y)))), .groups = "drop"))
      }
      rng_all <- range(tf(c(ytops$val, if (geom == "bar") baseline)), na.rm = TRUE)
      span <- diff(rng_all); if (!is.finite(span) || span == 0) span <- 1
      tops <- ytops %>% group_by(gene) %>% summarise(top = max(tf(val), na.rm = TRUE), .groups = "drop")
      if (!isTRUE(o$free_y)) tops$top <- max(tops$top)
      step <- (o$bracket_step %||% 0.14) * span
      br <- st %>% mutate(gene = factor(gene, levels = genes)) %>%
        left_join(tops, by = "gene") %>%
        mutate(x1 = match(control, groups), x2 = match(treatment, groups)) %>%
        group_by(gene) %>% arrange(abs(x2 - x1), .by_group = TRUE) %>%
        mutate(k = dplyr::row_number(), yb = top + 0.06 * span + (k - 1) * step) %>% ungroup()
      br$label <- switch(sig, stars = p_stars(br$pp), p = fmt_p(br$pp),
                         both = paste0(fmt_p(br$pp), " ", p_stars(br$pp)))
      tick <- 0.025 * span
      segs <- bind_rows(
        br %>% transmute(gene, x = x1, xend = x2, y = yb, yend = yb),
        br %>% transmute(gene, x = x1, xend = x1, y = yb, yend = yb - tick),
        br %>% transmute(gene, x = x2, xend = x2, y = yb, yend = yb - tick)
      ) %>% mutate(y = itf(y), yend = itf(yend))
      labs_df <- br %>% transmute(gene, x = (x1 + x2) / 2, y = itf(yb + 0.012 * span), label)
      p <- p + geom_segment(data = segs, inherit.aes = FALSE, aes(x = x, xend = xend, y = y, yend = yend),
                            linewidth = 0.45) +
        geom_text(data = labs_df, inherit.aes = FALSE, aes(x = x, y = y, label = label),
                  vjust = 0, size = (o$sig_size %||% 4.2), family = o$font_family %||% "sans")
      # invisible point to make room for the top label
      p <- p + geom_blank(data = labs_df %>% mutate(y = itf(tf(y) + 0.07 * span)), inherit.aes = FALSE,
                          aes(x = x, y = y))
    }
  }

  # facets
  if (length(genes) > 1 || isTRUE(o$show_strip)) {
    p <- p + facet_wrap(~gene, scales = if (isTRUE(o$free_y)) "free_y" else "fixed",
                        ncol = if (is.null(o$facet_ncol) || is.na(o$facet_ncol) || o$facet_ncol < 1) NULL
                               else as.integer(o$facet_ncol))
  }

  # x labels
  lab_txt <- trimws(strsplit(o$group_labels %||% "", ",")[[1]])
  xlabs <- stats::setNames(groups, groups)
  if (length(lab_txt) && any(nzchar(lab_txt))) {
    for (i in seq_along(groups)) if (i <= length(lab_txt) && nzchar(lab_txt[i])) xlabs[i] <- lab_txt[i]
  }
  p <- p + scale_x_discrete(labels = xlabs, drop = FALSE)

  # colour scales + legend (one legend entry per treatment, using the display labels)
  leg_pos <- o$legend_pos %||% "none"
  show_leg <- leg_pos != "none"
  leg_title <- o$legend_title %||% "Treatment"
  if (show_leg && geom == "dot") {
    # the dot plot has no filled shapes, so add an invisible layer that carries the legend keys
    p <- p + geom_point(data = sm, inherit.aes = FALSE, aes(x = xpos, y = center, fill = treatment),
                        shape = 22, size = 0, alpha = 0, show.legend = TRUE)
  }
  fill_guide <- if (show_leg) {
    guide_legend(title = if (nzchar(leg_title)) leg_title else NULL, order = 1,
                 override.aes = c(list(alpha = if (geom == "dot") 1 else fill_alpha),
                                  if (geom == "dot") list(size = 5, shape = 22, colour = "black")))
  } else "none"
  p <- p + scale_fill_manual(values = pal, breaks = groups, labels = unname(xlabs[groups]),
                             guide = fill_guide, drop = FALSE)
  if (identical(o$point_colour, "group") || is.null(outline)) {
    p <- p + scale_colour_manual(values = darken(pal), breaks = groups, guide = "none")
  }

  # y axis
  ybrk <- o$y_break
  if (is_log_axis) {
    rr <- range(tf(c(pts$y, sm$lo, sm$hi)), na.rm = TRUE)
    brks <- 2^seq(floor(rr[1]) - 1, ceiling(rr[2]) + 2)
    p <- p + scale_y_trans("log2", breaks = brks,
                           labels = function(x) format(x, drop0trailing = TRUE, trim = TRUE, scientific = FALSE))
  } else {
    expand_y <- if (geom == "bar" && baseline == 0 && all(c(pts$y, sm$lo) >= 0, na.rm = TRUE))
      expansion(mult = c(0, 0.05)) else expansion(mult = c(0.05, 0.05))
    brks <- if (!is.null(ybrk) && !is.na(ybrk) && ybrk > 0) {
      function(lims) seq(floor(min(lims) / ybrk) * ybrk, ceiling(max(lims) / ybrk) * ybrk, by = ybrk)
    } else waiver()
    if (isTRUE(o$reverse_y)) {
      p <- p + scale_y_trans("reverse", breaks = brks, expand = expansion(mult = c(0.05, 0.05)))
    } else {
      p <- p + scale_y_continuous(breaks = brks, expand = expand_y)
    }
  }
  ymin <- o$y_min; ymax <- o$y_max
  if (is_log_axis) {  # a log axis cannot include 0 or negative values
    if (!is.null(ymin) && !is.na(ymin) && ymin <= 0) ymin <- NA
    if (!is.null(ymax) && !is.na(ymax) && ymax <= 0) ymax <- NA
  }
  has_min <- !is.null(ymin) && !is.na(ymin); has_max <- !is.null(ymax) && !is.na(ymax)
  if (has_min && has_max) {
    p <- p + coord_cartesian(ylim = c(ymin, ymax), clip = "off")
  } else {
    if (has_min) p <- p + expand_limits(y = ymin)
    if (has_max) p <- p + expand_limits(y = ymax)
    p <- p + coord_cartesian(clip = "off")
  }

  # labels
  ylab <- if (nzchar(o$ylab %||% "")) o$ylab else default_ylab(sc, method)
  caption <- o$caption %||% ""
  if (isTRUE(o$auto_caption)) {
    err_lab <- switch(err_type, sem = "SEM", sd = "SD", ci = sprintf("%d%% CI", round(conf * 100)), none = NULL)
    ctr_lab <- if (sc %in% c("log2", "dct")) "Mean" else if (summary_type == "geometric") "Geometric mean" else "Mean"
    st0 <- res$stats
    ns <- range(res$groups$n[res$groups$gene %in% genes & res$groups$treatment %in% groups])
    auto <- paste0(ctr_lab, if (!is.null(err_lab) && (geom %in% c("bar", "dot") || isTRUE(o$overlay_mean))) paste0(" \u00B1 ", err_lab) else "",
                   "; points = biological replicates (n = ", if (ns[1] == ns[2]) ns[1] else paste0(ns[1], "\u2013", ns[2]), "). ",
                   if (sig != "none" && nrow(st0)) paste0(st0$test[1], " vs ", control,
                                                          if (!identical(o$p_which, "raw")) paste0(", p adjusted: ", st0$p_adj_method[1]) else "",
                                                          ".") else "")
    auto <- paste(strwrap(auto, width = o$caption_wrap %||% 100), collapse = "\n")
    caption <- if (nzchar(caption)) paste(caption, auto, sep = "\n") else auto
  }
  p <- p + labs(title = if (nzchar(o$title %||% "")) o$title else NULL,
                subtitle = if (nzchar(o$subtitle %||% "")) o$subtitle else NULL,
                x = if (nzchar(o$xlab %||% "")) o$xlab else NULL,
                y = ylab, caption = if (nzchar(caption)) caption else NULL)

  # theme
  fs <- o$font_size %||% 14; ff <- o$font_family %||% "sans"
  th <- switch(o$theme %||% "publication",
               classic = theme_classic(base_size = fs, base_family = ff),
               bw      = theme_bw(base_size = fs, base_family = ff),
               minimal = theme_minimal(base_size = fs, base_family = ff),
               publication = theme_classic(base_size = fs, base_family = ff) +
                 theme(axis.line = element_line(linewidth = 0.6, colour = "black"),
                       axis.ticks = element_line(linewidth = 0.6, colour = "black"),
                       axis.ticks.length = unit(4, "pt"),
                       axis.text = element_text(colour = "black"),
                       strip.background = element_blank(),
                       panel.spacing = unit(1.2, "lines")))
  ang <- as.numeric(o$x_angle %||% 0)
  inside_xy <- switch(leg_pos, inside_tr = c(0.99, 0.99), inside_tl = c(0.01, 0.99),
                      inside_br = c(0.99, 0.01), inside_bl = c(0.01, 0.01), NULL)
  leg_theme <- if (is.null(inside_xy)) {
    theme(legend.position = leg_pos)
  } else if (utils::packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside", legend.position.inside = inside_xy, legend.justification.inside = inside_xy,
          legend.background = element_rect(fill = scales::alpha("white", 0.8), colour = NA))
  } else {
    theme(legend.position = inside_xy, legend.justification = inside_xy,
          legend.background = element_rect(fill = scales::alpha("white", 0.8), colour = NA))
  }
  p <- p + th + leg_theme + theme(
    legend.key.size = unit(1.1, "lines"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    plot.caption = element_text(hjust = 0, size = rel(0.7), colour = "grey30"),
    plot.title.position = "plot", plot.caption.position = "plot",
    strip.text = element_text(face = if (isTRUE(o$italic_genes)) "bold.italic" else "bold", size = rel(1)),
    axis.text.x = element_text(angle = ang, hjust = if (ang > 0) 1 else 0.5, vjust = if (ang > 0) 1 else 0.5)
  )
  if (isTRUE(o$hide_x_groups)) p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  p
}

# =============================================================================
# 8. Exports
# =============================================================================

methods_text <- function(res, tech_opts) {
  pr <- res$params
  meth <- if (pr$method == "livak") {
    "the comparative Ct (2^\u2212\u0394\u0394Ct) method (Livak & Schmittgen, 2001), assuming 100% amplification efficiency for all assays"
  } else {
    paste0("the efficiency-corrected method of Pfaffl (2001), generalised to multiple reference genes (Hellemans et al., 2007). ",
           "Amplification efficiencies (E; 2 = 100%) were: ",
           paste(sprintf("%s %.3f", names(pr$efficiencies), pr$efficiencies), collapse = ", "))
  }
  ref_txt <- if (length(pr$refs) > 1) paste0("the geometric mean of ", length(pr$refs), " reference genes (",
                                             and_join(pr$refs), ")") else paste0("the reference gene ", pr$refs)
  test_txt <- switch(pr$test,
                     welch = if (pr$pairing != "none") "two-sided paired t-tests" else "two-sided Welch's t-tests",
                     student = if (pr$pairing != "none") "two-sided paired t-tests" else "two-sided Student's t-tests",
                     wilcox = if (pr$pairing != "none") "two-sided Wilcoxon signed-rank tests" else "two-sided Mann-Whitney U tests",
                     dunnett = "Dunnett's many-to-one comparisons following a linear model")
  pair_txt <- switch(pr$pairing, none = "", batch = " Samples were paired by independent experiment (batch), and each experiment was calibrated to its own control.",
                     sample = " Samples were paired by sample name across treatments, and each pair was calibrated to its own control.")
  adj_txt <- if (pr$test == "dunnett") "" else if (pr$p_adjust == "none") " P-values were not adjusted for multiple comparisons." else
    paste0(" P-values were adjusted using the ", switch(pr$p_adjust, holm = "Holm", BH = "Benjamini-Hochberg", bonferroni = "Bonferroni",
                                                         hochberg = "Hochberg", pr$p_adjust), " method ",
           if (pr$adjust_scope == "gene") "within each target gene." else "across all comparisons.")
  paste0(
    "Relative mRNA expression was quantified by RT-qPCR using ", meth, ". ",
    "Technical replicate Ct values were averaged (arithmetic mean) per biological sample",
    if (isTRUE(tech_opts$exclude_late)) sprintf(", excluding undetermined wells and wells with Ct > %g", tech_opts$max_ct) else ", excluding undetermined wells",
    if (isTRUE(tech_opts$drop_outlier)) sprintf("; in triplicates with SD > %.2f cycles the most deviant well was removed", tech_opts$sd_thresh) else "",
    ". Expression of ", and_join(pr$targets), " was normalised to ", ref_txt,
    " and expressed relative to the mean of the control group (", pr$control, ").", pair_txt, " ",
    "Statistical analyses were performed on log2-transformed relative expression values (equivalent to \u2212\u0394\u0394Ct), comparing each treatment with the control by ",
    test_txt, ".", adj_txt, " Fold changes are reported as geometric means with ", round(pr$conf_level * 100),
    "% confidence intervals; knockdown = (1 \u2212 fold change) \u00D7 100%. ",
    "A knockdown was considered validated when the remaining expression was \u2264 ", 100 - pr$kd_thresh,
    "% of control (\u2265 ", pr$kd_thresh, "% knockdown) and the ", if (pr$test == "dunnett") "" else "adjusted ",
    "p-value was < ", pr$alpha, ". Analyses were performed with ", APP_NAME, " v", APP_VERSION, " in ",
    R.version$version.string, " (ggplot2 ", utils::packageVersion("ggplot2"), ").\n\n",
    "References\n",
    "Livak KJ, Schmittgen TD (2001) Analysis of relative gene expression data using real-time quantitative PCR and the 2^-\u0394\u0394CT method. Methods 25:402-408.\n",
    "Pfaffl MW (2001) A new mathematical model for relative quantification in real-time RT-PCR. Nucleic Acids Res 29:e45.\n",
    "Hellemans J, Mortier G, De Paepe A, Speleman F, Vandesompele J (2007) qBase relative quantification framework and software for management and automated analysis of real-time quantitative PCR data. Genome Biol 8:R19.\n",
    "Bustin SA et al. (2009) The MIQE guidelines: minimum information for publication of quantitative real-time PCR experiments. Clin Chem 55:611-622.\n"
  )
}

write_results_xlsx <- function(file, res, raw_std, methods, plot = NULL, plot_dims = c(7, 5)) {
  wb <- openxlsx::createWorkbook()
  hs <- openxlsx::createStyle(textDecoration = "bold", fgFill = "#DDE8F0", border = "bottom")
  add <- function(name, df) {
    openxlsx::addWorksheet(wb, name)
    df <- as.data.frame(df)
    for (cc in names(df)) if (is.factor(df[[cc]])) df[[cc]] <- as.character(df[[cc]])
    openxlsx::writeData(wb, name, df, headerStyle = hs)
    openxlsx::freezePane(wb, name, firstRow = TRUE)
    openxlsx::setColWidths(wb, name, cols = seq_len(max(ncol(df), 1)), widths = "auto")
  }
  pr <- res$params
  info <- data.frame(
    item = c("Software", "Date", "Method", "Target genes", "Reference genes", "Control", "Treatments",
             "Efficiencies (E)", "Pairing", "Test", "P adjustment", "Confidence level", "Alpha",
             "Knockdown threshold (%)", "Missing reference handling", "R version"),
    value = c(paste(APP_NAME, APP_VERSION), format(Sys.time(), "%Y-%m-%d %H:%M"),
              if (pr$method == "livak") "Livak 2^-ddCt" else "Pfaffl / efficiency-corrected (geometric mean of references)",
              paste(pr$targets, collapse = ", "), paste(pr$refs, collapse = ", "), pr$control,
              paste(pr$exps, collapse = ", "),
              paste(sprintf("%s=%.3f", names(pr$efficiencies), pr$efficiencies), collapse = ", "),
              pr$pairing, pr$test, if (pr$test == "dunnett") "Dunnett" else paste(pr$p_adjust, pr$adjust_scope),
              pr$conf_level, pr$alpha, pr$kd_thresh, pr$missing_ref, R.version$version.string),
    stringsAsFactors = FALSE)
  add("Summary", info)
  openxlsx::writeData(wb, "Summary", data.frame(Methods = strsplit(methods, "\n")[[1]]),
                      startRow = nrow(info) + 3, headerStyle = hs)
  if (length(res$messages)) openxlsx::writeData(wb, "Summary", data.frame(Messages = res$messages),
                                                startRow = nrow(info) + length(strsplit(methods, "\n")[[1]]) + 6,
                                                headerStyle = hs)
  add("Statistics", res$stats)
  add("Group_summary", res$groups)
  add("Per_sample", res$samples)
  add("Reference_genes", res$refs)
  add("Assumptions", res$assumptions)
  add("Tech_replicates", res$tech)
  add("Raw_data", raw_std)
  if (!is.null(plot)) {
    tf <- tempfile(fileext = ".png")
    ok <- tryCatch({ save_png(tf, plot, plot_dims[1], plot_dims[2], 200); TRUE },
                   error = function(e) FALSE)
    if (ok) {
      openxlsx::addWorksheet(wb, "Plot")
      openxlsx::insertImage(wb, "Plot", tf, width = plot_dims[1], height = plot_dims[2], units = "in")
    }
  }
  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)
}

# Graphics devices that work on every platform. On macOS without XQuartz the Cairo and
# X11 devices that base R uses cannot load, so:
#   - PNG / TIFF / JPEG use the 'ragg' package when installed (no X11 needed, full Unicode);
#     otherwise the native device (Quartz on macOS) without options it does not support.
#   - PDF uses the first device that actually works here: cairo_pdf, Quartz PDF (macOS), base pdf.
.device_works <- function(open_fun) {
  f <- tempfile(fileext = ".pdf")
  ok <- tryCatch({
    suppressWarnings(open_fun(f))
    grDevices::dev.off()
    file.exists(f) && file.size(f) > 0
  }, error = function(e) FALSE)
  unlink(f)
  isTRUE(ok)
}

pdf_device <- local({
  chosen <- NULL
  function() {
    if (!is.null(chosen)) return(chosen)
    chosen <<- if (.device_works(function(f) grDevices::cairo_pdf(f, width = 2, height = 2))) {
      grDevices::cairo_pdf
    } else if (IS_MAC && .device_works(function(f) grDevices::quartz(type = "pdf", file = f, width = 2, height = 2))) {
      function(filename, width, height, bg = "white", ...)
        grDevices::quartz(type = "pdf", file = filename, width = width, height = height, bg = bg)
    } else {
      function(filename, width, height, bg = "white", ...)
        grDevices::pdf(file = filename, width = width, height = height, bg = bg, useDingbats = FALSE)
    }
    chosen
  }
})

raster_device <- function(fmt) {
  if (HAS_RAGG) return(switch(fmt, png = ragg::agg_png, tiff = ragg::agg_tiff, jpeg = ragg::agg_jpeg))
  fmt   # base device chosen by ggsave
}

save_plot_file <- function(file, plot, fmt, w, h, units, dpi) {
  args <- list(filename = file, plot = plot, width = w, height = h, units = units, dpi = dpi, bg = "white")
  args$device <- switch(fmt,
                        png  = raster_device("png"),
                        tiff = raster_device("tiff"),
                        jpeg = raster_device("jpeg"),
                        pdf  = pdf_device(),
                        svg  = if (HAS_SVGLITE) svglite::svglite else "svg",
                        stop("Unknown figure format: ", fmt))
  if (fmt == "tiff" && (HAS_RAGG || !IS_MAC)) args$compression <- "lzw"   # Quartz TIFF has no compression
  if (fmt == "jpeg") args$quality <- 95
  if (!HAS_RAGG && IS_MAC && fmt %in% c("png", "tiff", "jpeg")) args$type <- "quartz"
  do.call(ggplot2::ggsave, args)
  invisible(file)
}

save_png <- function(file, plot, w, h, dpi) save_plot_file(file, plot, "png", w, h, "in", dpi)

# =============================================================================
# 9. User interface
# =============================================================================

dt_table <- function(df, digits = 3, page = 15, pcols = NULL) {
  df <- as.data.frame(df)
  for (cc in names(df)) if (is.factor(df[[cc]])) df[[cc]] <- as.character(df[[cc]])
  num <- names(df)[vapply(df, is.double, logical(1))]
  num <- setdiff(num, pcols)
  out <- DT::datatable(df, rownames = FALSE, filter = "top", extensions = "Buttons",
                       options = list(pageLength = page, scrollX = TRUE, dom = "Bfrtip",
                                      buttons = c("copy", "csv")))
  if (length(num)) out <- DT::formatRound(out, num, digits)
  pc <- intersect(pcols, names(df))
  if (length(pc)) out <- DT::formatSignif(out, pc, 3)
  out
}

app_theme <- bs_theme(
  version = 5, bootswatch = "flatly",
  primary = "#1F5F8B", secondary = "#6C757D", success = "#2E7D32", warning = "#E08E0B", danger = "#B2182B",
  base_font = font_collection("Segoe UI", "Helvetica Neue", "Arial", "sans-serif"),
  "navbar-bg" = "#16425B"
)

help_panel <- function() {
  card(card_body(
    h4("Input format"),
    p("One row per well (technical replicate) in long ('tidy') format. Column names are matched case-insensitively:"),
    tags$table(class = "table table-sm w-auto",
      tags$thead(tags$tr(tags$th("Column"), tags$th("Required"), tags$th("Accepted names"))),
      tags$tbody(
        tags$tr(tags$td("Sample"), tags$td("yes"), tags$td(paste(col_synonyms$sample, collapse = ", "))),
        tags$tr(tags$td("Treatment"), tags$td("yes"), tags$td(paste(col_synonyms$treatment, collapse = ", "))),
        tags$tr(tags$td("Gene"), tags$td("yes"), tags$td(paste(col_synonyms$gene, collapse = ", "))),
        tags$tr(tags$td("Ct"), tags$td("yes"), tags$td(paste(col_synonyms$ct, collapse = ", "), " \u2014 'Undetermined', blank or text = missing; decimal commas accepted")),
        tags$tr(tags$td("Batch"), tags$td("no"), tags$td(paste(col_synonyms$batch, collapse = ", "), " \u2014 independent experiment, for paired analysis"))
      )),
    p("A 'Sample' is one biological replicate (one RNA prep). Rows that share Sample + Treatment + Gene are technical replicates and are averaged.",
      "Accepted files: CSV, TSV, semicolon-separated, or .xlsx (first sheet). Paste directly from Excel."),
    h4("Calculations"),
    tags$ul(
      tags$li(tags$b("Technical replicates: "), "mean Ct per sample and gene, after removing undetermined wells, wells above the Ct cut-off (optional), and optionally the most deviant well of a triplicate whose SD exceeds the threshold."),
      tags$li(tags$b("Livak: "), "\u0394Ct = Ct(target) \u2212 mean Ct(references); \u0394\u0394Ct = \u0394Ct \u2212 mean \u0394Ct(control group); relative expression = 2^(\u2212\u0394\u0394Ct). Averaging reference Ct values is the same as taking the geometric mean of their quantities. Assumes every assay is close to 100% efficient (E \u2248 2)."),
      tags$li(tags$b("Pfaffl / efficiency-corrected: "), "for each gene, log2 RQ = log2(E) \u00D7 (mean control Ct \u2212 sample Ct). Normalised log2 expression = log2 RQ(target) \u2212 mean log2 RQ(references), i.e. target quantity divided by the geometric mean of the reference quantities (Hellemans et al. 2007). With E = 2 for every gene this is identical to Livak."),
      tags$li(tags$b("Paired designs: "), "when each independent experiment has its own control, choose pairing by Batch (or by sample name). Each pair is calibrated to its own control and paired tests are used, which removes day-to-day variation."),
      tags$li(tags$b("Summaries: "), "fold changes are geometric means (2^mean log2) with t-based confidence intervals. Knockdown % = (1 \u2212 fold change) \u00D7 100.")
    ),
    h4("Statistics"),
    tags$ul(
      tags$li("All tests use log2 relative expression (= \u2212\u0394\u0394Ct), where qPCR data are approximately normal. Linear fold changes are skewed and should not be tested directly."),
      tags$li(tags$b("Welch's t-test"), " (default) does not assume equal variances. ", tags$b("Student's t"), " pools variances. ",
              tags$b("Mann-Whitney / Wilcoxon"), " are rank-based; with n = 3 per group they cannot reach p < 0.05."),
      tags$li(tags$b("Dunnett"), " compares several treatments with one control in a single linear model (needs the multcomp package) and controls the family-wise error within each gene."),
      tags$li("With several treatments or genes, adjust p-values (Holm by default; Benjamini-Hochberg for many genes)."),
      tags$li("Shapiro-Wilk and Brown-Forsythe tests are shown for reference only; with n = 3\u20134 they have very little power."),
      tags$li(tags$b("Verdict: "), "'Validated knockdown' = mean remaining expression \u2264 (100 \u2212 threshold)% of control and adjusted p < alpha.")
    ),
    h4("Reference genes"),
    p("For each reference gene the app reports the mean Ct per treatment, the largest difference between treatment means, an ANOVA across treatments and, with \u2265 2 reference genes, the geNorm M value (lower = more stable; < 0.5 is typical for homogeneous cell-line samples). A reference gene that shifts with treatment biases every fold change."),
    h4("References"),
    tags$ul(
      tags$li("Livak & Schmittgen (2001) Methods 25:402\u2013408."),
      tags$li("Pfaffl (2001) Nucleic Acids Res 29:e45."),
      tags$li("Vandesompele et al. (2002) Genome Biol 3:research0034 (geNorm)."),
      tags$li("Hellemans et al. (2007) Genome Biol 8:R19 (qBase, multiple references with efficiency correction)."),
      tags$li("Bustin et al. (2009) Clin Chem 55:611\u2013622 (MIQE guidelines).")
    )
  ))
}

ui <- page_navbar(
  title = tags$span(tags$b("RNAi/qPCR"), " Validator"),
  window_title = APP_NAME,
  theme = app_theme,
  fillable = FALSE,
  header = tags$head(tags$style(HTML("
    .sidebar .form-group { margin-bottom: .6rem; }
    .accordion-button { padding: .55rem .9rem; font-weight: 600; }
    .bslib-value-box .value-box-title { font-size: .95rem; margin-bottom: .2rem; }
    .bslib-value-box .value-box-value { font-size: 1.7rem; line-height: 1.2; margin-bottom: .3rem; }
    .bslib-value-box .value-box-area { padding: .9rem 1.1rem !important; }
    .vb-sub { margin-bottom: .1rem; }
    .vb-sub { font-size: .8rem; opacity: .9; }
    .msg-list li { margin-bottom: .35rem; }
    pre.methods { white-space: pre-wrap; font-size: .85rem; background:#F6F8FA; padding: .8rem; border-radius: .4rem; }
    /* Plot tab: sidebar and figure scroll independently, figure keeps its aspect ratio */
    .plot-layout { min-height: 480px; }
    .plot-card .card-header .form-group, .plot-card .card-header .shiny-input-container { margin-bottom: 0 !important; width: auto; }
    .plot-card .card-header .checkbox { margin: 0; }
    #main_plot { overflow: auto; text-align: center; min-height: 300px; }
    #main_plot img { box-shadow: 0 0 0 1px #E3E6EA; max-width: none; }
  "))),

  # ---- 1. Data ---------------------------------------------------------------
  nav_panel("1 \u00B7 Data",
    layout_sidebar(
      sidebar = sidebar(width = 360,
        navset_pill(
          nav_panel("Paste",
            textAreaInput("ct_paste", NULL, rows = 9, width = "100%",
                          placeholder = "Sample\tTreatment\tGene\tCt\tBatch (optional)\nsiNT_R1\tsiNT\tKIF11\t24.61\tExp1\n..."),
            actionButton("load_paste", "Load pasted data", class = "btn-primary w-100")),
          nav_panel("Upload",
            fileInput("file", NULL, accept = c(".csv", ".tsv", ".txt", ".xlsx"),
                      placeholder = "CSV, TSV or .xlsx"),
            helpText("The file loads as soon as it is uploaded."))
        ),
        hr(),
        actionButton("load_example", "Load example siRNA dataset", class = "btn-outline-secondary w-100"),
        hr(),
        h6("Technical-replicate QC"),
        numericInput("max_ct", tagList("Ct cut-off", info_tip("Wells with Ct above this value are flagged as late/unreliable.")),
                     value = 35, min = 20, max = 45, step = 0.5),
        checkboxInput("exclude_late", "Exclude wells above the cut-off", TRUE),
        numericInput("sd_thresh", tagList("Max technical SD (cycles)", info_tip("Replicate sets with a larger SD are flagged.")),
                     value = 0.5, min = 0.05, max = 3, step = 0.05),
        checkboxInput("drop_outlier", tagList("Auto-remove the most deviant well (n \u2265 3, SD > max)",
                                              info_tip("Removes at most one well per triplicate. Use with care and report it.")), FALSE)
      ),
      uiOutput("data_boxes"),
      navset_card_tab(
        nav_panel("Technical replicates", DTOutput("tech_table")),
        nav_panel("Ct overview", plotOutput("ct_overview", height = "520px")),
        nav_panel("Imported data", uiOutput("mapping_info"), DTOutput("raw_table"))
      )
    )
  ),

  # ---- 2. Analysis -----------------------------------------------------------
  nav_panel("2 \u00B7 Analysis",
    layout_sidebar(
      sidebar = sidebar(width = 360,
        radioButtons("method", "Quantification method",
                     choices = c("Livak (2^\u2212\u0394\u0394Ct, E = 2)" = "livak",
                                 "Pfaffl (efficiency-corrected)" = "pfaffl"),
                     selected = "livak"),
        selectizeInput("target_genes", "Target gene(s)", choices = NULL, multiple = TRUE),
        selectizeInput("ref_genes", tagList("Reference gene(s)", info_tip("Use \u2265 2 validated reference genes (MIQE). Several are combined by geometric mean.")),
                       choices = NULL, multiple = TRUE),
        selectInput("control_trt", "Control (calibrator) treatment", choices = NULL),
        selectizeInput("exp_trts", "Treatments to compare with control", choices = NULL, multiple = TRUE),
        conditionalPanel("input.method == 'pfaffl'",
          div(class = "border rounded p-2 mb-2 bg-light",
              tags$b("Amplification efficiency (E)"),
              helpText("E = 2.00 means 100%. Estimate E on the Standard curves tab."),
              uiOutput("eff_ui"))),
        accordion(open = FALSE,
          accordion_panel("Statistics",
            radioButtons("pairing", tagList("Design", info_tip("Paired: each experiment/batch has its own control; uses paired tests.")),
                         choices = c("Independent groups" = "none"), selected = "none"),
            selectInput("test", "Test (on log2 expression)",
                        choices = c("Welch's t-test" = "welch", "Student's t-test" = "student",
                                    "Mann-Whitney / Wilcoxon" = "wilcox",
                                    if (HAS_MULTCOMP) c("Dunnett (many vs control)" = "dunnett"))),
            selectInput("p_adjust", "Multiple-comparison correction",
                        choices = c("Holm" = "holm", "Benjamini-Hochberg (FDR)" = "BH", "Bonferroni" = "bonferroni",
                                    "Hochberg" = "hochberg", "None" = "none")),
            radioButtons("adjust_scope", "Adjust across", inline = TRUE,
                         choices = c("Within each gene" = "gene", "All comparisons" = "all")),
            numericInput("conf_level", "Confidence level", 0.95, min = 0.8, max = 0.999, step = 0.01),
            numericInput("alpha", "Significance level (alpha)", 0.05, min = 0.001, max = 0.2, step = 0.005)
          ),
          accordion_panel("Validation criteria",
            sliderInput("kd_thresh", "Minimum knockdown to call validated (%)", min = 0, max = 95, value = 70, step = 5),
            radioButtons("missing_ref", "Sample missing a reference gene",
                         choices = c("Exclude the sample" = "drop", "Use remaining references" = "available"))
          )
        ),
        actionButton("run", "Run analysis", class = "btn-primary btn-lg w-100 mt-2"),
        checkboxInput("auto_run", "Update results automatically when settings change", TRUE),
        uiOutput("run_status")
      ),
      uiOutput("kd_boxes"),
      navset_card_tab(
        nav_panel("Statistics", DTOutput("stats_table")),
        nav_panel("Group summary", DTOutput("group_table")),
        nav_panel("Per sample", DTOutput("sample_table")),
        nav_panel("Reference genes", DTOutput("ref_table"), plotOutput("ref_plot", height = "320px")),
        nav_panel("Assumptions", DTOutput("assum_table")),
        nav_panel("Messages", uiOutput("messages"))
      )
    )
  ),

  # ---- 3. Plot ---------------------------------------------------------------
  nav_panel("3 \u00B7 Plot",
    layout_sidebar(
      height = "calc(100vh - 96px)", fillable = TRUE, class = "plot-layout",
      sidebar = sidebar(width = 380,
        accordion(open = c("Data & summary", "Figure size & export"), multiple = TRUE,
          accordion_panel("Data & summary",
            selectizeInput("plot_genes", "Genes", choices = NULL, multiple = TRUE),
            selectizeInput("plot_groups", tagList("Groups (in display order)", info_tip("Remove and re-add groups to change their order.")),
                           choices = NULL, multiple = TRUE),
            textInput("group_labels", "Group display labels (comma-separated, same order)", ""),
            selectInput("y_scale", "Y axis", choices = Y_SCALES, selected = "fc"),
            conditionalPanel("input.y_scale == 'fc' || input.y_scale == 'pct'",
              radioButtons("summary_type", "Bar / mean on linear scale", inline = FALSE,
                           choices = c("Geometric mean (from log2) \u2014 recommended" = "geometric",
                                       "Arithmetic mean" = "arithmetic"))),
            selectInput("error_type", "Error bars", choices = c("SEM" = "sem", "SD" = "sd", "95% CI" = "ci", "None" = "none"))
          ),
          accordion_panel("Geometry",
            selectInput("geom", "Plot type", choices = c("Bar + points" = "bar", "Mean \u00B1 error + points" = "dot",
                                                         "Box plot + points" = "box", "Violin + points" = "violin")),
            conditionalPanel("input.geom == 'box' || input.geom == 'violin'",
                             checkboxInput("overlay_mean", "Overlay mean \u00B1 error", FALSE)),
            conditionalPanel("input.geom == 'bar'",
                             radioButtons("error_dir", "Error bar direction", inline = TRUE,
                                          choices = c("Both" = "both", "Away from baseline" = "up"))),
            sliderInput("bar_width", "Bar / box width", 0.2, 1, 0.6, 0.05),
            sliderInput("error_width", "Error-bar cap width", 0, 0.6, 0.25, 0.05),
            sliderInput("line_width", "Line width", 0.2, 1.5, 0.6, 0.1),
            checkboxInput("show_points", "Show biological replicates", TRUE),
            conditionalPanel("input.show_points",
              selectInput("point_colour", "Point style", choices = c("Black" = "black", "Group colour" = "group",
                                                                     "White, black outline" = "white")),
              sliderInput("point_size", "Point size", 0.5, 6, 2.2, 0.1),
              sliderInput("point_alpha", "Point opacity", 0.1, 1, 0.9, 0.05),
              sliderInput("jitter", "Horizontal jitter", 0, 0.4, 0.12, 0.01),
              checkboxInput("shape_by_pair", "Point shape by pair/batch", FALSE),
              checkboxInput("connect_pairs", "Connect paired samples", FALSE))
          ),
          accordion_panel("Significance",
            selectInput("sig_display", "Annotation", choices = c("Stars" = "stars", "p-value" = "p",
                                                                 "p-value + stars" = "both", "None" = "none")),
            radioButtons("p_which", NULL, inline = TRUE, choices = c("Adjusted p" = "adj", "Raw p" = "raw")),
            checkboxInput("hide_ns", "Hide non-significant comparisons", FALSE),
            sliderInput("sig_size", "Label size", 2, 8, 4.2, 0.1),
            sliderInput("bracket_step", "Bracket spacing", 0.04, 0.4, 0.14, 0.01),
            helpText("Brackets show the test chosen on the Analysis tab, so the plot and the table always agree.")
          ),
          accordion_panel("Colours & theme",
            selectInput("palette", "Palette", choices = names(PALETTES)),
            conditionalPanel("input.palette == 'Custom'",
                             textInput("custom_cols", "Colours (hex or names, comma-separated)", "#BDBDBD, #1F5F8B, #B2182B")),
            checkboxInput("control_grey", "Control in grey", TRUE),
            selectInput("outline", "Outline", choices = c("Black" = "black", "Darker fill colour" = "darker", "None" = "none")),
            sliderInput("fill_alpha", "Fill opacity", 0, 1, 0.85, 0.05),
            selectInput("theme", "Theme", choices = c("Publication" = "publication", "Classic" = "classic",
                                                      "Black & white" = "bw", "Minimal" = "minimal")),
            numericInput("font_size", "Base font size (pt)", 14, min = 6, max = 30),
            selectInput("font_family", "Font", choices = c("Sans (Arial/Helvetica)" = "sans", "Serif" = "serif", "Mono" = "mono")),
            selectInput("x_angle", "X label angle", choices = c(0, 30, 45, 90)),
            checkboxInput("italic_genes", "Italic gene names in panel titles", TRUE),
            checkboxInput("show_strip", "Show gene title with a single gene", TRUE),
            checkboxInput("free_y", "Independent y axis per gene", FALSE),
            numericInput("facet_ncol", "Panels per row (blank = auto)", NA, min = 1, max = 8),
            selectInput("legend_pos", "Treatment legend",
                        choices = c("None" = "none", "Right" = "right", "Bottom" = "bottom", "Top" = "top", "Left" = "left",
                                    "Inside, top right" = "inside_tr", "Inside, top left" = "inside_tl",
                                    "Inside, bottom right" = "inside_br", "Inside, bottom left" = "inside_bl")),
            conditionalPanel("input.legend_pos != 'none'",
              textInput("legend_title", "Legend title (blank = none)", "Treatment"),
              checkboxInput("hide_x_groups", "Hide group names on the x axis", FALSE))
          ),
          accordion_panel("Titles & labels",
            textInput("title", "Title", ""),
            textInput("subtitle", "Subtitle", ""),
            textInput("xlab", "X-axis label", ""),
            textInput("ylab", "Y-axis label (blank = automatic)", ""),
            checkboxInput("auto_caption", "Automatic caption (n, error bars, test)", FALSE),
            textAreaInput("caption", "Caption", "", rows = 2)
          ),
          accordion_panel("Axes & guide lines",
            numericInput("y_min", "Y min", NA), numericInput("y_max", "Y max", NA),
            helpText("Set both to fix the range; one value only extends the axis. On the log2-spaced axis, values \u2264 0 are ignored."),
            numericInput("y_break", "Tick spacing (linear axes)", NA, min = 0),
            checkboxInput("reverse_y", "Reverse y axis (useful for \u0394Ct)", FALSE),
            checkboxInput("ref_line", "Dashed line at control level", TRUE),
            checkboxInput("kd_line", "Dotted line at knockdown threshold", FALSE)
          ),
          accordion_panel("Figure size & export",
            layout_columns(col_widths = c(4, 4, 4),
              numericInput("fig_w", "Width", 6, min = 1, max = 60, step = 0.5),
              numericInput("fig_h", "Height", 4.5, min = 1, max = 60, step = 0.5),
              selectInput("fig_units", "Units", choices = c("in", "cm", "mm"))),
            layout_columns(col_widths = c(6, 6),
              selectInput("fig_fmt", "Format", choices = c("PNG" = "png", "TIFF (LZW)" = "tiff", "PDF (vector)" = "pdf",
                                                           "SVG (vector)" = "svg", "JPEG" = "jpeg")),
              numericInput("fig_dpi", "DPI", 300, min = 72, max = 1200, step = 50)),
            downloadButton("dl_plot", "Download figure", class = "btn-primary w-100"),
            helpText("The preview is drawn at exactly this size, so proportions and text size match the exported file. ",
                     "Font sizes are in points at this size. Journals usually ask for 300–600 dpi (TIFF/PNG) or vector PDF/SVG.")
          )
        )
      ),
      card(full_screen = TRUE, class = "plot-card",
        card_header(class = "d-flex align-items-center gap-3 flex-wrap",
          tags$span(class = "fw-semibold me-auto", textOutput("fig_size_lbl", inline = TRUE)),
          radioButtons("plot_zoom", NULL, inline = TRUE,
                       choices = c("Fit to panel" = "fit", "Actual size" = "actual"), selected = "fit"),
          checkboxInput("live_plot", "Live preview", TRUE),
          conditionalPanel("!input.live_plot",
                           actionButton("refresh_plot", "Update preview", class = "btn-sm btn-primary"))
        ),
        card_body(class = "p-2", fillable = TRUE,
          imageOutput("main_plot", width = "100%", height = "100%")
        )
      )
    )
  ),

  # ---- 4. Standard curves ----------------------------------------------------
  nav_panel("Standard curves",
    layout_sidebar(
      sidebar = sidebar(width = 360,
        p("Estimate amplification efficiency from a dilution series. Columns: Gene, Quantity (or Dilution), Ct."),
        textAreaInput("sc_paste", NULL, rows = 8, placeholder = "Gene\tQuantity\tCt\nKIF11\t1\t20.1\n..."),
        fileInput("sc_file", NULL, accept = c(".csv", ".tsv", ".txt", ".xlsx")),
        checkboxInput("sc_log", "Quantity column is already log10", FALSE),
        actionButton("sc_load", "Fit standard curves", class = "btn-primary w-100"),
        actionButton("sc_example", "Load example dilution series", class = "btn-outline-secondary w-100 mt-2"),
        hr(),
        actionButton("sc_apply", "Use these efficiencies (switches to Pfaffl)", class = "btn-success w-100")
      ),
      card(card_header("Fits"), DTOutput("sc_table"),
           helpText("E = 10^(\u22121/slope); efficiency % = (E \u2212 1) \u00D7 100. Acceptable: 90\u2013110% with R\u00B2 \u2265 0.98 (MIQE).")),
      card(full_screen = TRUE, card_header("Curves"), plotOutput("sc_plot", height = "460px"))
    )
  ),

  # ---- 5. Export -------------------------------------------------------------
  nav_panel("Export",
    layout_columns(col_widths = c(5, 7),
      card(card_header("Download results"),
        p("Complete workbook: summary and parameters, methods text, statistics, group summary, per-sample values, reference genes, assumption tests, technical replicates, raw data and the current figure."),
        downloadButton("dl_xlsx", "Excel workbook (.xlsx)", class = "btn-primary w-100 mb-2"),
        downloadButton("dl_stats", "Statistics (.csv)", class = "btn-outline-primary w-100 mb-2"),
        downloadButton("dl_samples", "Per-sample results (.csv)", class = "btn-outline-primary w-100 mb-2"),
        downloadButton("dl_groups", "Group summary (.csv)", class = "btn-outline-primary w-100 mb-2"),
        downloadButton("dl_methods", "Methods paragraph (.txt)", class = "btn-outline-secondary w-100 mb-2"),
        downloadButton("dl_settings", "Analysis + plot settings (.rds)", class = "btn-outline-secondary w-100"),
        helpText("CSV files use '.' as decimal separator and full numeric precision.")),
      card(card_header("Methods text (draft for your manuscript)"), uiOutput("methods_out"))
    )
  ),

  nav_panel("Help", help_panel()),
  nav_spacer(),
  nav_item(tags$span(class = "navbar-text small", paste0("v", APP_VERSION)))
)

# =============================================================================
# 10. Server
# =============================================================================

server <- function(input, output, session) {
  rv <- reactiveValues(std = NULL, eff = list(), sc = NULL, src = NULL)

  # ---- loading -------------------------------------------------------------
  load_data <- function(df, src) {
    out <- tryCatch(standardize_data(df), error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 12); NULL })
    if (is.null(out)) return(invisible())
    rv$std <- out; rv$src <- src
    res_val(NULL); run_status(list(ok = NA, msg = ""))
    genes <- unique(out$gene); trts <- unique(out$treatment)
    hk <- genes[is_hk(genes)]
    targets <- setdiff(genes, hk)
    ctrl <- trts[is_ctrl(trts)][1] %||% trts[1]
    updateSelectizeInput(session, "target_genes", choices = genes, selected = targets)
    updateSelectizeInput(session, "ref_genes", choices = genes, selected = hk)
    updateSelectInput(session, "control_trt", choices = trts, selected = ctrl)
    updateSelectizeInput(session, "exp_trts", choices = setdiff(trts, ctrl), selected = setdiff(trts, ctrl))
    has_batch <- any(!is.na(out$batch) & nzchar(out$batch))
    pc <- c("Independent groups" = "none",
            if (has_batch) c("Paired by Batch/Experiment column" = "batch"),
            "Paired by sample name" = "sample")
    updateRadioButtons(session, "pairing", choices = pc, selected = "none")
    showNotification(sprintf("Loaded %d wells: %d genes, %d treatments, %d samples.", nrow(out), length(genes),
                             length(trts), nrow(unique(out[, c("treatment", "sample")]))), type = "message")
  }

  observeEvent(input$load_paste, {
    req(nzchar(trimws(input$ct_paste)))
    df <- tryCatch(read_ct_table(text = input$ct_paste), error = function(e) {
      showNotification(paste("Could not read pasted data:", conditionMessage(e)), type = "error"); NULL })
    if (!is.null(df)) load_data(df, "pasted data")
  })
  observeEvent(input$file, {
    df <- tryCatch(read_ct_table(path = input$file$datapath, filename = input$file$name), error = function(e) {
      showNotification(paste("Could not read file:", conditionMessage(e)), type = "error"); NULL })
    if (!is.null(df)) load_data(df, input$file$name)
  })
  observeEvent(input$load_example, {
    ex <- make_example_data()
    updateTextAreaInput(session, "ct_paste", value = df_to_tsv(ex))
    load_data(ex, "example dataset")
  })

  observeEvent(input$control_trt, {
    req(rv$std)
    trts <- unique(rv$std$treatment)
    keep <- setdiff(isolate(input$exp_trts) %||% setdiff(trts, input$control_trt), input$control_trt)
    if (!length(keep)) keep <- setdiff(trts, input$control_trt)
    updateSelectizeInput(session, "exp_trts", choices = setdiff(trts, input$control_trt), selected = keep)
  }, ignoreInit = TRUE)

  tech <- reactive({
    req(rv$std)
    summarise_tech_reps(rv$std, max_ct = input$max_ct, exclude_late = input$exclude_late,
                        sd_thresh = input$sd_thresh, drop_outlier = input$drop_outlier)
  })

  # ---- data tab -------------------------------------------------------------
  output$data_boxes <- renderUI({
    if (is.null(rv$std)) {
      return(card(card_body(
        h5("Load data to start"),
        p("Paste or upload Ct values in long format (Sample, Treatment, Gene, Ct, optional Batch), or load the example siRNA dataset.",
          "Then pick genes and groups on ", tags$b("2 \u00B7 Analysis"), ", and edit the figure on ", tags$b("3 \u00B7 Plot"), "."))))
    }
    d <- rv$std; tq <- tech()
    layout_column_wrap(width = 1/5, fill = FALSE,
      value_box("Wells", nrow(d), p(class = "vb-sub", rv$src), theme = "primary"),
      value_box("Biological samples", nrow(unique(d[, c("treatment", "sample")])), theme = "primary"),
      value_box("Genes", length(unique(d$gene)), p(class = "vb-sub", paste(unique(d$gene), collapse = ", ")), theme = "primary"),
      value_box("Treatments", length(unique(d$treatment)), p(class = "vb-sub", paste(unique(d$treatment), collapse = ", ")), theme = "primary"),
      value_box("QC flags", sum(nzchar(tq$flags)), p(class = "vb-sub", sprintf("%d undetermined wells", sum(is.na(d$ct)))),
                theme = if (sum(nzchar(tq$flags))) "warning" else "success")
    )
  })

  output$tech_table <- renderDT({
    req(tech())
    tq <- tech() %>% select(treatment, sample, gene, batch, n_wells, n_used, ct_mean, ct_sd, ct_values, flags) %>%
      arrange(desc(nzchar(flags)), gene, treatment, sample)
    dt_table(tq, digits = 2) %>%
      DT::formatStyle("flags", backgroundColor = DT::styleEqual("", "white", default = "#FFF3CD"))
  })

  output$raw_table <- renderDT({ req(rv$std); dt_table(rv$std %>% select(-well), digits = 2) })

  output$mapping_info <- renderUI({
    req(rv$std)
    m <- attr(rv$std, "mapping")
    p(class = "small text-muted", "Detected columns: ",
      paste(sprintf("%s \u2190 '%s'", names(m), ifelse(is.na(m), "\u2014", m)), collapse = " \u00B7 "))
  })

  output$ct_overview <- renderPlot({
    req(tech())
    tq <- tech() %>% filter(!is.na(ct_mean))
    ggplot(tq, aes(x = treatment, y = ct_mean, colour = treatment)) +
      geom_point(position = position_jitter(width = 0.12, seed = 1), size = 2.4, alpha = 0.85) +
      stat_summary(fun = mean, geom = "crossbar", width = 0.45, colour = "black", linewidth = 0.3) +
      facet_wrap(~gene, scales = "free_y") +
      scale_colour_manual(values = get_palette("Okabe-Ito (colour-blind safe)", unique(tq$treatment)), guide = "none") +
      labs(x = NULL, y = "Mean Ct of technical replicates",
           title = "Ct by gene and treatment (reference genes should be flat across treatments)") +
      theme_bw(base_size = 13) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  }, res = 96)

  # ---- efficiencies --------------------------------------------------------
  sel_genes <- reactive(unique(c(input$target_genes, input$ref_genes)))
  output$eff_ui <- renderUI({
    genes <- sel_genes()
    if (!length(genes)) return(helpText("Select genes first."))
    tagList(lapply(genes, function(g) {
      numericInput(eff_id(g), g, value = isolate(rv$eff[[g]]) %||% 2, min = 1.5, max = 2.2, step = 0.01)
    }))
  })
  observe({
    for (g in sel_genes()) {
      v <- input[[eff_id(g)]]
      if (!is.null(v) && !is.na(v)) isolate(rv$eff[[g]] <- v)
    }
  })

  # ---- analysis -------------------------------------------------------------
  res_val <- reactiveVal(NULL)
  res <- reactive(res_val())
  run_status <- reactiveVal(list(ok = NA, msg = ""))

  analysis_args <- reactive({
    req(tech())
    genes <- sel_genes()
    eff <- lapply(stats::setNames(genes, genes), function(g) input[[eff_id(g)]] %||% rv$eff[[g]] %||% 2)
    list(tech = tech(), targets = input$target_genes, refs = input$ref_genes,
         control = input$control_trt, exps = input$exp_trts, method = input$method, eff = eff,
         pairing = input$pairing, test = input$test, p_adjust = input$p_adjust,
         adjust_scope = input$adjust_scope, conf_level = input$conf_level %||% 0.95,
         alpha = input$alpha %||% 0.05, kd_thresh = input$kd_thresh %||% 70, missing_ref = input$missing_ref)
  })
  analysis_args_d <- debounce(analysis_args, 600)

  do_run <- function(args, notify = TRUE) {
    out <- tryCatch(do.call(run_analysis, args), error = function(e) e)
    if (inherits(out, "error")) {
      run_status(list(ok = FALSE, msg = conditionMessage(out)))
      if (notify) showNotification(conditionMessage(out), type = "error", duration = 12)
      return(invisible(FALSE))
    }
    res_val(out)
    run_status(list(ok = TRUE, msg = format(Sys.time(), "%H:%M:%S")))
    if (notify) showNotification("Analysis complete.", type = "message", duration = 3)
    invisible(TRUE)
  }
  observeEvent(input$run, do_run(analysis_args(), notify = TRUE))
  # once results exist, keep them in sync with the settings (when enabled)
  observeEvent(analysis_args_d(), {
    if (isTRUE(input$auto_run) && !is.null(res_val())) do_run(analysis_args_d(), notify = FALSE)
  }, ignoreInit = TRUE)

  output$run_status <- renderUI({
    st <- run_status()
    if (is.na(st$ok)) return(NULL)
    if (isTRUE(st$ok)) return(div(class = "small text-success mt-2", "✓ Results up to date (", st$msg, ")"))
    div(class = "alert alert-warning small mt-2 mb-0 p-2",
        tags$b("Results not updated: "), st$msg,
        if (!is.null(res_val())) tags$div("Tables and plot still show the previous valid analysis."))
  })

  # keep the user's plot selection/order when results are refreshed
  observeEvent(res(), {
    r <- res(); req(r)
    keep_sel <- function(cur, all) {
      cur <- intersect(cur %||% character(), all)
      if (!length(cur)) all else cur
    }
    updateSelectizeInput(session, "plot_genes", choices = r$params$targets,
                         selected = keep_sel(isolate(input$plot_genes), r$params$targets))
    g <- c(r$params$control, r$params$exps)
    updateSelectizeInput(session, "plot_groups", choices = g,
                         selected = keep_sel(isolate(input$plot_groups), g))
  })

  output$kd_boxes <- renderUI({
    r <- res()
    if (is.null(r)) {
      return(card(card_body(h5("Choose genes and groups, then click Run analysis"),
                            p("Reference genes and the control group are pre-selected from common names; check them."))))
    }
    st <- r$stats
    if (nrow(st) > 12) st <- st[seq_len(12), ]
    boxes <- lapply(seq_len(nrow(st)), function(i) {
      x <- st[i, ]
      th <- switch(x$verdict,
                   "Validated knockdown" = "success",
                   "Knockdown >= threshold, not significant" = "warning",
                   "Significant, below knockdown threshold" = "warning",
                   "Significant increase" = "danger", "secondary")
      val <- if (is.na(x$fold_change)) "NA" else if (x$fold_change <= 1)
        sprintf("%.0f%% knockdown", x$knockdown_pct) else sprintf("%.2f\u00D7 increase", x$fold_change)
      value_box(
        title = tags$span(tags$b(x$treatment), HTML("&nbsp;\u2192&nbsp;"), tags$i(x$gene)),
        value = val,
        p(class = "vb-sub", sprintf("Remaining %.0f%% (%.0f%% CI %.0f\u2013%.0f%%)", x$pct_remaining,
                                    100 * r$params$conf_level, 100 * x$fc_ci_lo, 100 * x$fc_ci_hi)),
        p(class = "vb-sub", sprintf("%s adj. \u00B7 n = %d vs %d", fmt_p(x$p_adj), x$n_treatment, x$n_control)),
        p(class = "vb-sub", tags$b(x$verdict)),
        theme = th)
    })
    if (nrow(r$stats) > 12)
      boxes <- c(boxes, list(p(class = "text-muted small", sprintf("Showing 12 of %d comparisons; see the Statistics table.", nrow(r$stats)))))
    layout_column_wrap(width = "260px", fill = FALSE, !!!boxes)
  })

  output$stats_table <- renderDT({
    r <- res(); req(r)
    dt_table(r$stats, pcols = c("p_value", "p_adj", "omnibus_p")) %>%
      DT::formatStyle("verdict", backgroundColor = DT::styleEqual(
        c("Validated knockdown", "Knockdown >= threshold, not significant", "Significant, below knockdown threshold",
          "Significant increase"), c("#D4EDDA", "#FFF3CD", "#FFF3CD", "#F8D7DA")))
  })
  output$group_table  <- renderDT({ r <- res(); req(r); dt_table(r$groups) })
  output$sample_table <- renderDT({ r <- res(); req(r); dt_table(r$samples) })
  output$ref_table    <- renderDT({ r <- res(); req(r); dt_table(r$refs, pcols = "anova_p_treatment") })
  output$assum_table  <- renderDT({ r <- res(); req(r); dt_table(r$assumptions, pcols = c("shapiro_p", "brown_forsythe_p")) })
  output$ref_plot <- renderPlot({
    r <- res(); req(r)
    rd <- r$tech %>% filter(gene %in% r$params$refs, !is.na(ct_mean))
    ggplot(rd, aes(treatment, ct_mean, colour = gene, group = gene)) +
      stat_summary(fun = mean, geom = "line", linewidth = 0.6) +
      geom_point(position = position_jitter(width = 0.08, seed = 1), size = 2) +
      labs(x = NULL, y = "Mean Ct", colour = "Reference gene") + theme_bw(base_size = 13)
  }, res = 96)
  output$messages <- renderUI({
    r <- res(); req(r)
    if (!length(r$messages)) return(p(class = "text-success", "No warnings."))
    tags$ul(class = "msg-list", lapply(r$messages, tags$li))
  })

  # ---- plot ----------------------------------------------------------------
  plot_opts <- reactive({
    list(genes = input$plot_genes, groups = input$plot_groups, group_labels = input$group_labels,
         y_scale = input$y_scale, summary_type = input$summary_type, error_type = input$error_type,
         geom = input$geom, overlay_mean = input$overlay_mean, error_dir = input$error_dir,
         bar_width = input$bar_width, error_width = input$error_width, line_width = input$line_width,
         show_points = input$show_points, point_colour = input$point_colour, point_size = input$point_size,
         point_alpha = input$point_alpha, jitter = input$jitter, shape_by_pair = input$shape_by_pair,
         connect_pairs = input$connect_pairs, sig_display = input$sig_display, p_which = input$p_which,
         hide_ns = input$hide_ns, sig_size = input$sig_size, bracket_step = input$bracket_step,
         palette = input$palette, custom_cols = input$custom_cols, control_grey = input$control_grey,
         outline = input$outline, fill_alpha = input$fill_alpha, theme = input$theme, font_size = input$font_size,
         font_family = input$font_family, x_angle = input$x_angle, italic_genes = input$italic_genes,
         show_strip = input$show_strip, free_y = input$free_y, facet_ncol = input$facet_ncol,
         legend_pos = input$legend_pos, legend_title = input$legend_title, hide_x_groups = input$hide_x_groups,
         title = input$title, subtitle = input$subtitle, xlab = input$xlab,
         ylab = input$ylab, auto_caption = input$auto_caption, caption = input$caption,
         y_min = input$y_min, y_max = input$y_max, y_break = input$y_break, reverse_y = input$reverse_y,
         ref_line = input$ref_line, kd_line = input$kd_line)
  })

  build_plot <- function(opts) {
    r <- res()
    validate(need(!is.null(r), "Run the analysis (tab 2) to draw the figure."))
    out <- tryCatch(make_qpcr_plot(r, opts), error = function(e) e)
    validate(need(!inherits(out, "error"), if (inherits(out, "error")) conditionMessage(out) else ""))
    out
  }
  # export always uses the current settings
  plot_obj <- reactive(build_plot(plot_opts()))

  # preview: debounced live updates, or manual refresh when live preview is off
  plot_opts_d <- debounce(plot_opts, 350)
  preview_opts <- reactive({
    if (isTRUE(input$live_plot)) plot_opts_d() else { input$refresh_plot; isolate(plot_opts()) }
  })
  preview_plot <- reactive(build_plot(preview_opts()))

  to_inches <- function(v, u) v / switch(u %||% "in", `in` = 1, cm = 2.54, mm = 25.4)
  fig_dims <- reactive({
    w <- to_inches(input$fig_w %||% 6, input$fig_units); h <- to_inches(input$fig_h %||% 4.5, input$fig_units)
    c(w = min(max(w, 1), 30), h = min(max(h, 1), 30))
  })
  fig_dims_d <- debounce(fig_dims, 350)
  output$fig_size_lbl <- renderText({
    sprintf("Figure · %g × %g %s", input$fig_w %||% NA, input$fig_h %||% NA, input$fig_units)
  })

  # The preview is rendered at the export size in inches, with the dpi chosen so the image
  # fills the panel ("Fit") or shows at 96 px per inch ("Actual size"). Layout, text size and
  # proportions are therefore identical to the downloaded file, and the image stays sharp.
  output$main_plot <- renderImage({
    p <- preview_plot()
    d <- fig_dims_d()
    pw <- session$clientData$output_main_plot_width
    ph <- session$clientData$output_main_plot_height
    pr <- session$clientData$pixelratio %||% 1
    scale <- 96
    if (!identical(input$plot_zoom, "actual") && !is.null(pw) && pw > 50) {
      sw <- (pw - 6) / d[["w"]]
      sh <- if (!is.null(ph) && ph > 50) (ph - 6) / d[["h"]] else sw
      scale <- max(30, min(sw, sh))
    }
    tf <- tempfile(fileext = ".png")
    save_png(tf, p, d[["w"]], d[["h"]], scale * min(pr, 2))
    list(src = tf, width = round(d[["w"]] * scale), height = round(d[["h"]] * scale),
         contentType = "image/png", alt = "qPCR figure preview")
  }, deleteFile = TRUE)

  output$dl_plot <- downloadHandler(
    filename = function() paste0("rnai_qpcr_plot_", format(Sys.Date()), ".", input$fig_fmt),
    content = function(file) save_plot_file(file, plot_obj(), input$fig_fmt, input$fig_w, input$fig_h,
                                            input$fig_units, input$fig_dpi %||% 300)
  )

  # ---- standard curves ------------------------------------------------------
  fit_sc <- function(df) {
    out <- tryCatch(fit_std_curves(df, isTRUE(input$sc_log)), error = function(e) {
      showNotification(conditionMessage(e), type = "error", duration = 10); NULL })
    rv$sc <- out
  }
  observeEvent(input$sc_load, {
    df <- NULL
    if (!is.null(input$sc_file)) {
      df <- tryCatch(read_ct_table(path = input$sc_file$datapath, filename = input$sc_file$name), error = function(e) NULL)
    } else if (nzchar(trimws(input$sc_paste))) {
      df <- tryCatch(read_ct_table(text = input$sc_paste), error = function(e) NULL)
    }
    if (is.null(df)) { showNotification("Paste or upload a dilution series first.", type = "warning"); return() }
    fit_sc(df)
  })
  observeEvent(input$sc_example, {
    ex <- make_example_std()
    updateTextAreaInput(session, "sc_paste", value = df_to_tsv(ex))
    updateCheckboxInput(session, "sc_log", value = FALSE)
    rv$sc <- fit_std_curves(ex, FALSE)
  })
  output$sc_table <- renderDT({ req(rv$sc); dt_table(rv$sc$fits, digits = 3) })
  output$sc_plot <- renderPlot({
    req(rv$sc)
    f <- rv$sc$fits %>% mutate(lab = sprintf("slope %.3f\nE %.3f (%.1f%%)\nR\u00B2 %.4f", slope, E, efficiency_pct, r_squared))
    ggplot(rv$sc$data, aes(log10_q, ct)) + geom_point(size = 2, alpha = 0.8, colour = "#1F5F8B") +
      geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#B2182B", linewidth = 0.7) +
      geom_text(data = f, aes(x = Inf, y = Inf, label = lab), hjust = 1.05, vjust = 1.2, size = 3.4, inherit.aes = FALSE) +
      facet_wrap(~gene, scales = "free_y") + labs(x = "log10 quantity", y = "Ct") + theme_bw(base_size = 13)
  }, res = 96)
  observeEvent(input$sc_apply, {
    req(rv$sc)
    f <- rv$sc$fits %>% filter(!is.na(E))
    if (!nrow(f)) return()
    for (i in seq_len(nrow(f))) {
      rv$eff[[f$gene[i]]] <- round(f$E[i], 3)
      updateNumericInput(session, eff_id(f$gene[i]), value = round(f$E[i], 3))
    }
    updateRadioButtons(session, "method", selected = "pfaffl")
    showNotification(sprintf("Efficiencies set for %s. Method switched to Pfaffl; re-run the analysis.",
                             paste(f$gene, collapse = ", ")), type = "message", duration = 6)
  })

  # ---- exports -------------------------------------------------------------
  tech_opts <- reactive(list(max_ct = input$max_ct, exclude_late = input$exclude_late,
                             sd_thresh = input$sd_thresh, drop_outlier = input$drop_outlier))
  meth_txt <- reactive({ r <- res(); req(r); methods_text(r, tech_opts()) })
  output$methods_out <- renderUI({
    if (is.null(res())) return(p("Run the analysis to generate a methods paragraph."))
    tags$pre(class = "methods", meth_txt())
  })
  stamp <- function() format(Sys.time(), "%Y%m%d_%H%M")
  output$dl_xlsx <- downloadHandler(
    filename = function() paste0("rnai_qpcr_results_", stamp(), ".xlsx"),
    content = function(file) {
      r <- res(); req(r)
      pl <- tryCatch(plot_obj(), error = function(e) NULL)
      dims <- c(input$fig_w, input$fig_h) / switch(input$fig_units, `in` = 1, cm = 2.54, mm = 25.4)
      write_results_xlsx(file, r, rv$std, meth_txt(), pl, dims)
    })
  output$dl_stats   <- downloadHandler(function() paste0("rnai_qpcr_statistics_", stamp(), ".csv"),
                                       function(file) { req(res()); utils::write.csv(res()$stats, file, row.names = FALSE) })
  output$dl_samples <- downloadHandler(function() paste0("rnai_qpcr_per_sample_", stamp(), ".csv"),
                                       function(file) { req(res()); utils::write.csv(res()$samples, file, row.names = FALSE) })
  output$dl_groups  <- downloadHandler(function() paste0("rnai_qpcr_group_summary_", stamp(), ".csv"),
                                       function(file) { req(res()); utils::write.csv(res()$groups, file, row.names = FALSE) })
  output$dl_methods <- downloadHandler(function() paste0("rnai_qpcr_methods_", stamp(), ".txt"),
                                       function(file) writeLines(meth_txt(), file, useBytes = FALSE))
  output$dl_settings <- downloadHandler(function() paste0("rnai_qpcr_settings_", stamp(), ".rds"),
                                        function(file) saveRDS(list(analysis = res()$params %||% NULL, plot = plot_opts(),
                                                                    qc = tech_opts(), version = APP_VERSION), file))
}

shinyApp(ui, server)

targets <- c("KIF11", "PLK1"); refs <- c("GAPDH", "ACTB")
E <- c(KIF11 = 1.93, PLK1 = 1.97, GAPDH = 2.00, ACTB = 1.96)

test_that("Livak ddCt matches an independent hand calculation", {
  tq <- example_tech()
  r <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak")
  w <- example_wide(tq)
  w$dct <- w$KIF11 - (w$GAPDH + w$ACTB) / 2
  w$ddct <- w$dct - mean(w$dct[w$treatment == "siNT"])
  got <- r$samples %>% dplyr::filter(gene == "KIF11") %>% dplyr::mutate(treatment = as.character(treatment)) %>%
    dplyr::left_join(w[, c("treatment", "sample", "ddct")], by = c("treatment", "sample"), suffix = c("", "_hand"))
  expect_equal(got$ddct, got$ddct_hand, tolerance = 1e-10)
  expect_equal(got$log2_rel, -got$ddct_hand, tolerance = 1e-10)
})

test_that("Pfaffl NRQ matches E^dCt ratio with geometric-mean references", {
  tq <- example_tech()
  r <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "pfaffl", eff = as.list(E))
  w <- example_wide(tq)
  cal <- sapply(names(E), function(g) mean(w[[g]][w$treatment == "siNT"]))
  rq <- sapply(names(E), function(g) E[g]^(cal[g] - w[[g]]))
  hand <- data.frame(treatment = w$treatment, sample = w$sample,
                     hand = log2(rq[, "KIF11"] / sqrt(rq[, "GAPDH"] * rq[, "ACTB"])))
  got <- r$samples %>% dplyr::filter(gene == "KIF11") %>% dplyr::mutate(treatment = as.character(treatment)) %>%
    dplyr::left_join(hand, by = c("treatment", "sample"))
  expect_equal(got$log2_rel, got$hand, tolerance = 1e-10)
})

test_that("Pfaffl with E = 2 is identical to Livak and control mean is 0", {
  tq <- example_tech()
  a <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak")
  b <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "pfaffl", eff = list())
  expect_equal(a$samples$log2_rel, b$samples$log2_rel, tolerance = 1e-10)
  ctrl <- a$groups %>% dplyr::filter(treatment == "siNT")
  expect_equal(ctrl$mean_log2, c(0, 0), tolerance = 1e-10)
})

test_that("Welch statistics equal t.test on log2 values and fold change is geometric", {
  tq <- example_tech()
  r <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak", p_adjust = "none")
  s <- r$samples
  x <- s$log2_rel[s$gene == "KIF11" & s$treatment == "siKIF11"]
  y <- s$log2_rel[s$gene == "KIF11" & s$treatment == "siNT"]
  tt <- t.test(x, y)
  st <- r$stats[r$stats$gene == "KIF11" & r$stats$treatment == "siKIF11", ]
  expect_equal(st$p_value, tt$p.value)
  expect_equal(st$fold_change, 2^(mean(x) - mean(y)))
  expect_equal(c(st$fc_ci_lo, st$fc_ci_hi), 2^tt$conf.int[1:2])
  expect_equal(st$knockdown_pct, 100 * (1 - st$fold_change))
  expect_equal(st$verdict, "Validated knockdown")
})

test_that("multiple-comparison correction is applied within gene or across all", {
  tq <- example_tech()
  g <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak", p_adjust = "holm", adjust_scope = "gene")
  for (gg in targets) {
    sub <- g$stats[g$stats$gene == gg, ]
    expect_equal(sub$p_adj, p.adjust(sub$p_value, "holm"))
  }
  a <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak", p_adjust = "BH", adjust_scope = "all")
  expect_equal(a$stats$p_adj, p.adjust(a$stats$p_value, "BH"))
})

test_that("paired, rank and Dunnett options run and return sensible output", {
  tq <- example_tech()
  p <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak", pairing = "batch")
  expect_true(all(p$stats$n_control == 4))
  expect_match(p$stats$test[1], "Paired")
  w <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak", test = "wilcox")
  expect_match(w$stats$test[1], "Mann-Whitney")
  skip_if_not_installed("multcomp")
  d <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak", test = "dunnett")
  expect_true(all(d$stats$p_adj <= 1 & d$stats$p_adj >= 0))
  expect_lt(d$stats$p_adj[d$stats$gene == "KIF11" & d$stats$treatment == "siKIF11"], 0.001)
})

test_that("invalid selections are rejected with clear messages", {
  tq <- example_tech()
  expect_error(run_analysis(tq, "KIF11", "KIF11", "siNT", "siKIF11"), "both target and reference")
  expect_error(run_analysis(tq, "KIF11", "GAPDH", "siNT", "siNT"), "experimental treatment")
  expect_error(run_analysis(tq, "KIF11", "GAPDH", "siNT", "siKIF11", pairing = "sample"), "Paired design")
  expect_error(run_analysis(tq, "KIF11", "GAPDH", "siNT", "siKIF11", conf_level = 95), "Confidence level")
})

test_that("reference-gene stability and messages are produced", {
  tq <- example_tech()
  r <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "livak")
  expect_setequal(r$refs$gene, refs)
  expect_true(all(r$refs$genorm_M > 0))
  r1 <- run_analysis(tq, targets, "GAPDH", "siNT", c("siKIF11", "siPLK1"), "livak")
  expect_true(any(grepl("Only one reference gene", r1$messages)))
})

test_that("standard curves recover the simulated efficiencies", {
  f <- fit_std_curves(make_example_std())
  expect_equal(unname(setNames(f$fits$E, f$fits$gene)[names(E)]), unname(E), tolerance = 0.03)
  expect_true(all(f$fits$r_squared > 0.99))
})

test_that("methods text and Excel workbook are written", {
  tq <- example_tech()
  r <- run_analysis(tq, targets, refs, "siNT", c("siKIF11", "siPLK1"), "pfaffl", eff = as.list(E))
  mt <- methods_text(r, list(max_ct = 35, exclude_late = TRUE, sd_thresh = 0.5, drop_outlier = FALSE))
  expect_match(mt, "Pfaffl")
  f <- tempfile(fileext = ".xlsx")
  write_results_xlsx(f, r, standardize_data(read_ct_table(text = df_to_tsv(make_example_data()))), mt,
                     make_qpcr_plot(r, list()))
  expect_true("Statistics" %in% openxlsx::getSheetNames(f))
  expect_true("Plot" %in% openxlsx::getSheetNames(f))
})

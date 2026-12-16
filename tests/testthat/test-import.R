test_that("tab, comma and semicolon files are read; synonyms and decimal commas handled", {
  txt_tab <- "Sample\tTreatment\tGene\tCt\nS1\tctrl\tA\t20.5\nS1\tctrl\tA\tUndetermined"
  txt_sc  <- "Sample Name;Group;Target;Cq;Experiment\nS1;ctrl;A;20,5;E1\nS1;ctrl;A;;E1"
  txt_cm  <- "sample,condition,gene_name,CT\nS1,ctrl,A,20.5\nS1,ctrl,A,NA"
  for (txt in c(txt_tab, txt_sc, txt_cm)) {
    d <- standardize_data(read_ct_table(text = txt))
    expect_equal(nrow(d), 2)
    expect_equal(d$ct, c(20.5, NA))
    expect_setequal(names(d)[1:4], c("sample", "treatment", "gene", "ct"))
  }
  d <- standardize_data(read_ct_table(text = txt_sc))
  expect_equal(unique(d$batch), "E1")
})

test_that("missing required columns give an informative error", {
  expect_error(standardize_data(read_ct_table(text = "Sample\tGene\tCt\nS1\tA\t20")), "treatment")
})

test_that("xlsx files are read", {
  f <- tempfile(fileext = ".xlsx")
  openxlsx::write.xlsx(make_example_data(), f)
  d <- standardize_data(read_ct_table(path = f, filename = basename(f)))
  expect_equal(nrow(d), nrow(make_example_data()))
})

test_that("example CSV shipped with the repository loads", {
  f <- file.path(app_dir, "example-data", "example_siRNA_qPCR.csv")
  skip_if_not(file.exists(f))
  d <- standardize_data(read_ct_table(path = f, filename = basename(f)))
  expect_equal(length(unique(d$gene)), 4)
})

test_that("technical replicate QC flags late, undetermined and noisy wells", {
  d <- standardize_data(read_ct_table(text = paste(
    "Sample\tTreatment\tGene\tCt",
    "S1\tc\tA\t20.0", "S1\tc\tA\t20.1", "S1\tc\tA\t22.0",
    "S2\tc\tA\t36.5", "S2\tc\tA\t20.0", "S2\tc\tA\tUndetermined", sep = "\n")))
  tq <- summarise_tech_reps(d, max_ct = 35, exclude_late = TRUE, sd_thresh = 0.5, drop_outlier = FALSE)
  s1 <- tq[tq$sample == "S1", ]; s2 <- tq[tq$sample == "S2", ]
  expect_match(s1$flags, "tech SD")
  expect_equal(s1$ct_mean, mean(c(20, 20.1, 22)))
  expect_match(s2$flags, "undetermined"); expect_match(s2$flags, "late")
  expect_equal(s2$ct_mean, 20)
  tq2 <- summarise_tech_reps(d, drop_outlier = TRUE)
  expect_equal(tq2$ct_mean[tq2$sample == "S1"], 20.05)
})

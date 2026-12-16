res <- run_analysis(example_tech(), c("KIF11", "PLK1"), c("GAPDH", "ACTB"), "siNT", c("siKIF11", "siPLK1"), "livak")

test_that("every plot type, y scale and significance style builds without errors or warnings", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  for (sc in c("log2", "fc", "fc_log", "pct", "dct")) for (g in c("bar", "dot", "box", "violin"))
    for (sig in c("stars", "both", "none")) {
      o <- list(y_scale = sc, geom = g, sig_display = sig, show_points = TRUE, error_type = "sem",
                legend_pos = "right", kd_line = TRUE, auto_caption = TRUE)
      expect_no_warning(gt <- ggplot2::ggplotGrob(make_qpcr_plot(res, o)))
    }
})

test_that("the treatment legend appears only when requested and uses display labels", {
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  has_legend <- function(p) {
    gt <- ggplot2::ggplotGrob(p)
    i <- grepl("guide-box", gt$layout$name)
    any(!vapply(gt$grobs[i], inherits, logical(1), "zeroGrob"))
  }
  for (g in c("bar", "dot", "box", "violin")) {
    expect_true(has_legend(make_qpcr_plot(res, list(geom = g, legend_pos = "right"))))
    expect_true(has_legend(make_qpcr_plot(res, list(geom = g, legend_pos = "inside_tr"))))
    expect_false(has_legend(make_qpcr_plot(res, list(geom = g, legend_pos = "none"))))
  }
  p <- make_qpcr_plot(res, list(legend_pos = "right", group_labels = "NT, KIF11 si, PLK1 si"))
  b <- ggplot2::ggplot_build(p)
  expect_true("KIF11 si" %in% b$plot$scales$get_scales("fill")$get_labels())
})

test_that("significance labels agree with the statistics table", {
  p <- make_qpcr_plot(res, list(sig_display = "p", p_which = "adj"))
  lab <- unlist(lapply(ggplot2::ggplot_build(p)$data, function(d) if ("label" %in% names(d)) d$label))
  expect_true(all(fmt_p(res$stats$p_adj) %in% lab))
})

test_that("figures export in every format", {
  p <- make_qpcr_plot(res, list())
  for (fmt in c("png", "tiff", "jpeg", "pdf", if (HAS_SVGLITE) "svg")) {
    f <- tempfile(fileext = paste0(".", fmt))
    save_plot_file(f, p, fmt, 4, 3, "in", 150)
    expect_gt(file.size(f), 1000)
  }
})

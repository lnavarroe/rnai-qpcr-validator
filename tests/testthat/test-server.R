test_that("the Shiny server runs the full workflow", {
  shiny::testServer(server, {
    session$setInputs(load_example = 1)
    expect_false(is.null(rv$std))
    session$setInputs(max_ct = 35, exclude_late = TRUE, sd_thresh = 0.5, drop_outlier = FALSE,
                      target_genes = c("KIF11", "PLK1"), ref_genes = c("GAPDH", "ACTB"),
                      control_trt = "siNT", exp_trts = c("siKIF11", "siPLK1"), method = "livak",
                      pairing = "none", test = "welch", p_adjust = "holm", adjust_scope = "gene",
                      conf_level = 0.95, alpha = 0.05, kd_thresh = 70, missing_ref = "drop", auto_run = TRUE)
    session$setInputs(run = 1)
    expect_false(is.null(res()))
    expect_equal(nrow(res()$stats), 4)
    session$setInputs(fig_fmt = "png", fig_w = 5, fig_h = 4, fig_units = "in", fig_dpi = 100,
                      y_scale = "fc", geom = "bar", legend_pos = "right", legend_title = "siRNA")
    expect_s3_class(plot_obj(), "ggplot")
    expect_gt(file.size(output$dl_plot), 1000)
    expect_gt(file.size(output$dl_xlsx), 5000)
    expect_true(file.exists(output$dl_stats))
    # an invalid change keeps the last valid result
    session$setInputs(ref_genes = c("KIF11"))
    session$setInputs(run = 2)
    expect_false(is.null(res()))
    expect_false(run_status()$ok)
  })
})

# Load all functions, the UI and the server from app.R
app_dir <- normalizePath(file.path(testthat::test_path(), "..", ".."))
source(file.path(app_dir, "app.R"), local = TRUE)

example_tech <- function(...) {
  summarise_tech_reps(standardize_data(read_ct_table(text = df_to_tsv(make_example_data()))), ...)
}
example_wide <- function(tq) {
  tq %>% dplyr::select(treatment, sample, gene, ct_mean) %>%
    tidyr::pivot_wider(names_from = gene, values_from = ct_mean)
}

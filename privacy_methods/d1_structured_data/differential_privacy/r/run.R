#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(jsonlite)
  library(readr)
  library(dplyr)
})

args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_full, value = TRUE)

if (length(file_arg) > 0) {
  script_path <- normalizePath(sub("^--file=", "", file_arg[1]))
  run_dir <- dirname(script_path)
} else {
  # RStudio Console fallback(run.py code path)
  run_dir <- "/r"
  message("Running in R Console mode using fixed run_dir.")
}

method_dir <- normalizePath(file.path(run_dir, ".."))
code_dir <- normalizePath(file.path(method_dir, "code", "R"))

args <- commandArgs(trailingOnly = TRUE)

input_path <- ifelse(
  length(args) >= 1,
  args[1],
  "<Data-Path>"
)

seed <- ifelse(length(args) >= 2, as.integer(args[2]), 0L)
set.seed(seed)

if (!file.exists(input_path)) {
  stop("Input file does not exist: ", input_path)
}

dataset_name <- tools::file_path_sans_ext(basename(input_path))

run_id <- format(Sys.time(), "%Y%m%dT%H%M%SZ", tz = "UTC")
out_dir <- file.path(method_dir, "results", dataset_name, run_id)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

output_dir <- file.path(out_dir, "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

config_path <- file.path(code_dir, "adni_config.json")

if (!file.exists(config_path)) {
  stop("Config file does not exist: ", config_path)
}

params <- list(
  input_path = input_path,
  config_path = config_path,
  dataset = dataset_name,
  seed = seed,
  run_id = run_id,
  method = "adni_dp_modeling_pipeline"
)

write_json(params, file.path(out_dir, "params.json"), pretty = TRUE, auto_unbox = TRUE)

options(
  dp.code_dir = code_dir,
  dp.output_dir = output_dir,
  dp.seed = seed
)

cat("Running ADNI DP pipeline...\n")
cat("Run dir    :", run_dir, "\n")
cat("Method dir :", method_dir, "\n")
cat("Code dir   :", code_dir, "\n")
cat("Input path :", input_path, "\n")
cat("Output dir :", output_dir, "\n")

source(file.path(code_dir, "dp_helpers.R"))
source(file.path(code_dir, "adni_dp_pipeline.R"))

results <- run_adni_dp_pipeline(
  input_path = input_path,
  config_path = config_path,
  output_dir = output_dir
)

summary_file <- file.path(output_dir, "dp_model_summary.csv")

metrics <- list(
  status = "success",
  dataset = dataset_name,
  n_model_rows = if (!is.null(results)) nrow(results) else 0,
  output_file = file.path(output_dir, "dp_model_results.csv"),
  summary_file = summary_file
)

write_json(metrics, file.path(out_dir, "metrics.json"), pretty = TRUE, auto_unbox = TRUE)

cat("Done.\n")
cat("Results written to:", out_dir, "\n")
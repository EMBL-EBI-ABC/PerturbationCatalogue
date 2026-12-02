#!/usr/bin/env Rscript
# Evaluate the original deterministic benchmark expressions without its plot code.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(magrittr)
})
args <- commandArgs(trailingOnly = TRUE)
original <- args[[1]]
input <- args[[2]]
output <- args[[3]]

evaluate_assignments <- function(path, names) {
  for (expression in parse(path)) {
    if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
        is.symbol(expression[[2]]) && as.character(expression[[2]]) %in% names) {
      eval(expression, envir = .GlobalEnv)
    }
  }
}

evaluate_assignments(file.path(original, "src/analysis.R"),
                     c("step_auc", "pr_auc", "calc_roc", "calc_roc_matrix", "calc_roc_loop"))
maves <- read_tsv(file.path(input, "scores.tsv"), show_col_types = FALSE)
gmm_params <- read_tsv(file.path(input, "params.tsv"), show_col_types = FALSE)
meta <- read_tsv(file.path(input, "meta.tsv"), show_col_types = FALSE)
clinvar <- read_tsv(file.path(input, "clinvar.tsv"), show_col_types = FALSE)
gwas_variants <- read_tsv(file.path(input, "gwas.tsv"), show_col_types = FALSE)
dir.create("intermediates/maves", recursive = TRUE, showWarnings = FALSE)
evaluate_assignments(file.path(original, "analysis/mave_gmm_validation.R"),
                     c("score_names", "ctrl_roc", "mave_clinvar", "clinvar_roc", "mave_gwas", "make_gwas_roc"))
gwas_roc <- make_gwas_roc()
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write_tsv(ctrl_roc, file.path(output, "ctrl_roc.tsv"))
write_tsv(clinvar_roc, file.path(output, "clinvar_roc.tsv"))
write_tsv(gwas_roc, file.path(output, "gwas_roc.tsv"))

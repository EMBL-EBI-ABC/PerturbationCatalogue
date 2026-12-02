#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(readr))

fail <- function(...) stop(sprintf(...), call. = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  fail("usage: Rscript --vanilla tests/components/read_gmm_outputs.R <directory> <family> <index>")
}

output_dir <- normalizePath(args[[1]], mustWork = TRUE)
family <- args[[2]]
index_text <- args[[3]]
if (!family %in% c("flexible", "modes")) {
  fail("family must be 'flexible' or 'modes'")
}
if (!grepl("^[0-9]+$", index_text)) {
  fail("index must be a nonnegative integer")
}
index <- as.integer(index_text)
if (is.na(index)) fail("index is outside the supported integer range")

candidate_models <- if (family == "flexible") "flexible" else c("ko", "del", "neut", "pos")
loo_models <- if (family == "flexible") "flexible" else c("ko", "del", "neut")
summary_variables <- if (family == "flexible") {
  c(
    "lp__", "frac_neut", "frac_ko", "frac_del", "frac_pos", "sigma_neut",
    "beta", "delta", "theta_noise", "theta_ko", "theta_del", "theta_neut",
    "theta_pos", "median", "mad"
  )
} else {
  c(
    "lp__", "frac_neut", "sigma_neut", "beta", "delta", "theta_noise",
    "theta_ko", "theta_del", "theta_neut", "theta_pos", "median", "mad"
  )
}

score_columns <- if (family == "flexible") {
  c(
    "score_urn", "hgvs_nt", "hgvs_pro", "s", "w", "mode_density", "mode_sd",
    "model", "top_model"
  )
} else {
  c(
    "model", "top_model", "score_urn", "hgvs_nt", "hgvs_pro", "s", "w",
    "mode_density", "mode_sd"
  )
}
schemas <- list(
  score = score_columns,
  density = if (family == "flexible") {
    c("score_urn", "mode", "name", "x", "density", "scaled_density", "model", "top_model")
  } else {
    c("score_urn", "model", "top_model", "mode", "name", "x", "density", "scaled_density")
  },
  fitted_params = c(
    "score_urn", "model", "top_model", "lp__", "frac_neut",
    if (family == "flexible") c("frac_ko", "frac_del", "frac_pos"),
    "sigma_neut", "beta", "delta", "theta_noise", "theta_ko", "theta_del",
    "theta_neut", "theta_pos", "median", "mad"
  ),
  posterior = c(
    "score_urn", "model", "top_model", "iteration", "chain", "draw", "lp__",
    "frac_neut",
    if (family == "flexible") c("frac_ko", "frac_del", "frac_pos"),
    "theta_noise", "theta_ko", "theta_del", "theta_neut", "theta_pos", "beta",
    "delta", "sigma_neut"
  ),
  fit_summary = c(
    "score_urn", "model", "top_model", "variable", "mean", "median", "sd",
    "mad", "q5", "q95", "rhat", "ess_bulk", "ess_tail"
  ),
  loo = c(
    "score_urn", "model", "elpd_diff", "se_diff", "elpd_loo", "se_elpd_loo",
    "p_loo", "se_p_loo", "looic", "se_looic"
  )
)

filenames <- c(
  score = sprintf("score%d.tsv", index),
  density = sprintf("density%d.tsv", index),
  fitted_params = sprintf("fitted_params%d.tsv", index),
  posterior = sprintf("posterior%d.tsv", index),
  fit_summary = sprintf("fit_summary%d.tsv", index),
  loo = sprintf("loo%d.tsv", index)
)

read_contract_table <- function(table_name) {
  path <- file.path(output_dir, filenames[[table_name]])
  if (!file.exists(path)) fail("missing %s table: %s", table_name, path)
  table <- suppressMessages(
    readr::read_tsv(
      path,
      na = character(),
      col_types = readr::cols(.default = readr::col_character()),
      name_repair = "minimal",
      progress = FALSE
    )
  )
  expected <- schemas[[table_name]]
  if (identical(table_name, "score")) {
    has_dataset_id <- "dataset_id" %in% names(table)
    has_source_row <- "source_row" %in% names(table)
    if (xor(has_dataset_id, has_source_row)) {
      fail("score table must provide both catalogue identity columns or neither")
    }
    if (has_dataset_id) expected <- c(expected, "dataset_id", "source_row")
  }
  if (!identical(names(table), expected)) {
    fail(
      "unexpected %s header in %s\nexpected: %s\nobserved: %s",
      table_name,
      path,
      paste(expected, collapse = ","),
      paste(names(table), collapse = ",")
    )
  }
  table
}

tables <- lapply(names(schemas), read_contract_table)
names(tables) <- names(schemas)

missing_token <- function(values) is.na(values) | values %in% c("", "NA")

parse_numeric_columns <- function(table, columns, label) {
  for (column in columns) {
    raw <- table[[column]]
    missing <- missing_token(raw)
    converted <- suppressWarnings(as.numeric(raw))
    invalid <- !missing & (is.na(converted) | !is.finite(converted))
    if (any(invalid)) {
      row <- which(invalid)[[1]]
      fail("invalid numeric value in %s.%s at row %d: %s", label, column, row, raw[[row]])
    }
    converted[missing] <- NA_real_
    table[[column]] <- converted
  }
  table
}

parse_model_column <- function(table, label) {
  raw <- table$model
  raw[missing_token(raw)] <- NA_character_
  observed <- unique(stats::na.omit(raw))
  allowed <- c(candidate_models, loo_models)
  unknown <- setdiff(observed, allowed)
  if (length(unknown)) {
    fail("unknown model value(s) in %s: %s", label, paste(unknown, collapse = ", "))
  }
  table$model <- raw
  table
}

parse_top_model <- function(table, label) {
  raw <- table$top_model
  invalid <- !raw %in% c("TRUE", "FALSE", "NA", "")
  if (any(invalid)) {
    row <- which(invalid)[[1]]
    fail("invalid top_model value in %s at row %d: %s", label, row, raw[[row]])
  }
  raw[missing_token(raw)] <- NA_character_
  table$top_model <- as.logical(raw)
  table
}

numeric_columns <- list(
  score = c("s", "w"),
  density = c("x", "density", "scaled_density"),
  fitted_params = setdiff(schemas$fitted_params, c("score_urn", "model", "top_model")),
  posterior = setdiff(schemas$posterior, c("score_urn", "model", "top_model")),
  fit_summary = setdiff(schemas$fit_summary, c("score_urn", "model", "top_model", "variable")),
  loo = setdiff(schemas$loo, c("score_urn", "model"))
)
for (table_name in names(tables)) {
  table <- tables[[table_name]]
  table <- parse_numeric_columns(table, numeric_columns[[table_name]], table_name)
  if ("model" %in% names(table)) table <- parse_model_column(table, table_name)
  if ("top_model" %in% names(table)) table <- parse_top_model(table, table_name)
  if ("score_urn" %in% names(table)) {
    if (any(is.na(table$score_urn) | table$score_urn == "")) {
      fail("%s contains an empty score_urn identifier", table_name)
    }
  }
  tables[[table_name]] <- table
}

scores <- tables$score
has_identities <- "dataset_id" %in% names(scores)
if (has_identities && nrow(scores)) {
  if (any(is.na(scores$dataset_id) | scores$dataset_id == "")) {
    fail("score table contains an empty dataset_id")
  }
  if (any(is.na(scores$source_row) | scores$source_row == "")) {
    fail("score table contains an empty source_row")
  }
  if (any(scores$dataset_id != scores$score_urn)) {
    fail("score_urn and dataset_id differ in the score table")
  }
}

all_study_ids <- unique(unlist(lapply(tables, function(table) table$score_urn), use.names = FALSE))
if (!length(all_study_ids)) fail("all six output tables are empty")
all_study_ids <- sort(all_study_ids)

study_rows <- function(table, study_id) {
  table[table$score_urn == study_id, , drop = FALSE]
}

is_missing_field <- function(values) missing_token(as.character(values))

check_top_flags <- function(table, study_id, winner, label) {
  if (!nrow(table)) fail("%s is missing rows for study %s", label, study_id)
  expected <- !is.na(table$model) & table$model == winner
  if (any(is.na(table$top_model)) || any(table$top_model != expected)) {
    fail("%s top_model flags disagree with winner %s for study %s", label, winner, study_id)
  }
}

check_success_table <- function(table_name, table, study_id, winner) {
  rows <- study_rows(table, study_id)
  if (!nrow(rows)) fail("%s is missing rows for study %s", table_name, study_id)
  if (any(is.na(rows$model))) fail("%s has a missing model for successful study %s", table_name, study_id)
  observed_models <- unique(rows$model)
  if (table_name == "loo") {
    if (anyDuplicated(rows$model) || !length(observed_models) ||
        !all(observed_models %in% loo_models) ||
        (family == "modes" && any(rows$p_loo >= 12))) {
      fail("LOO rows for %s must be a unique retained subset of ko/del/neut", study_id)
    }
    expected_models <- observed_models
  } else {
    expected_models <- candidate_models
  }
  if (!setequal(observed_models, expected_models)) {
    fail("%s models for %s are {%s}, expected {%s}", table_name, study_id,
      paste(observed_models, collapse = ","), paste(expected_models, collapse = ","))
  }
  if (table_name != "loo") check_top_flags(rows, study_id, winner, table_name)

  if (table_name == "fitted_params") {
    counts <- table(rows$model)
    if (any(counts[expected_models] != 1L)) {
      fail("fitted_params must have one row per candidate for study %s", study_id)
    }
  }
  if (table_name == "fit_summary") {
    if (any(is.na(rows$variable))) fail("fit_summary has missing variables for %s", study_id)
    for (model in expected_models) {
      variables <- rows$variable[rows$model == model]
      if (!setequal(variables, summary_variables) || anyDuplicated(variables)) {
        fail("fit_summary variable union is inconsistent for study %s model %s", study_id, model)
      }
    }
  }
  if (table_name == "posterior" && family == "modes") {
    neutral_fraction <- rows$frac_neut[rows$model == "neut"]
    if (!length(neutral_fraction) || any(!is.na(neutral_fraction))) {
      fail("neutral posterior frac_neut must be NA for study %s", study_id)
    }
  }
}

check_failure_table <- function(table_name, table, study_id) {
  rows <- study_rows(table, study_id)
  if (table_name == "score" && nrow(rows) == 0L) return(invisible(NULL))
  if (nrow(rows) != 1L && table_name != "score") {
    fail("failed study %s must have one %s sentinel row", study_id, table_name)
  }
  if ("model" %in% names(rows) && any(!is_missing_field(rows$model))) {
    fail("failed study %s has model values in %s", study_id, table_name)
  }
  if ("top_model" %in% names(rows) && any(!is.na(rows$top_model))) {
    fail("failed study %s has top_model flags in %s", study_id, table_name)
  }
  if (table_name == "score") {
    for (column in c("w", "mode_density", "mode_sd")) {
      if (any(!is_missing_field(rows[[column]]))) {
        fail("failed study %s has fitted values in score.%s", study_id, column)
      }
    }
    if (has_identities && anyDuplicated(rows[c("dataset_id", "source_row")])) {
      fail("failed study %s repeats a source identity", study_id)
    }
    return(invisible(NULL))
  }
  numeric <- numeric_columns[[table_name]]
  for (column in numeric) {
    if (any(!is.na(rows[[column]]))) {
      fail("failed study %s has numeric output in %s.%s", study_id, table_name, column)
    }
  }
  for (column in intersect(c("mode", "name", "variable"), names(rows))) {
    if (any(!is_missing_field(rows[[column]]))) {
      fail("failed study %s has labels in %s.%s", study_id, table_name, column)
    }
  }
  invisible(NULL)
}

success_count <- 0L
failure_count <- 0L
for (study_id in all_study_ids) {
  rows <- study_rows(scores, study_id)
  observed_models <- unique(stats::na.omit(rows$model))
  successful <- nrow(rows) > 0L && length(observed_models) > 0L

  if (successful) {
    if (any(is.na(rows$model))) fail("study %s mixes fitted and sentinel score rows", study_id)
    if (!all(observed_models %in% candidate_models)) {
      fail("study %s has an invalid score candidate", study_id)
    }
    if (family == "flexible") {
      if (!setequal(observed_models, "flexible") || any(rows$top_model != TRUE)) {
        fail("flexible score rows do not identify the flexible model as winner for %s", study_id)
      }
      winner <- "flexible"
    } else {
      if (!setequal(observed_models, candidate_models)) {
        fail("modes score rows do not include all candidates for study %s", study_id)
      }
      winners <- unique(rows$model[!is.na(rows$top_model) & rows$top_model])
      if (length(winners) != 1L || identical(winners, "pos")) {
        fail("modes scores must identify exactly one non-pos winner for study %s", study_id)
      }
      winner <- winners[[1]]
      if (any(is.na(rows$top_model))) fail("successful modes rows have missing top_model for %s", study_id)
      if (any(rows$top_model != (rows$model == winner))) {
        fail("modes top_model flags vary within a candidate for study %s", study_id)
      }
    }
    if (has_identities) {
      identity <- rows[c("dataset_id", "source_row")]
      if (family == "flexible") {
        if (anyDuplicated(identity)) fail("flexible score rows repeat source identities for %s", study_id)
      } else {
        identity_model <- cbind(identity, model = rows$model)
        if (anyDuplicated(identity_model)) fail("modes score rows repeat source identity/model pairs for %s", study_id)
        multiplicity <- table(paste(identity$dataset_id, identity$source_row, sep = "\r"))
        if (any(multiplicity != length(candidate_models))) {
          fail("modes score rows do not contain each candidate per source identity for %s", study_id)
        }
      }
    }
    loo <- study_rows(tables$loo, study_id)
    if (family == "flexible") {
      if (!setequal(loo$model, "flexible")) fail("flexible LOO row missing for %s", study_id)
    } else {
      if (!nrow(loo) || anyDuplicated(loo$model) ||
          !all(loo$model %in% loo_models) || any(loo$p_loo >= 12)) {
        fail("modes LOO rows must be a nonempty retained subset of ko/del/neut for %s", study_id)
      }
      if (!winner %in% loo$model) fail("score winner was removed from retained LOO rows for %s", study_id)
      loo_winner <- loo$model[[which.max(loo$elpd_loo)]]
      if (loo_winner != winner) fail("score winner and LOO winner disagree for %s", study_id)
      if (any(loo$elpd_diff > 1e-8)) fail("modes LOO elpd_diff is positive for %s", study_id)
    }
    for (table_name in setdiff(names(tables), "score")) {
      check_success_table(table_name, tables[[table_name]], study_id, winner)
    }
    success_count <- success_count + 1L
  } else {
    for (table_name in names(tables)) {
      check_failure_table(table_name, tables[[table_name]], study_id)
    }
    failure_count <- failure_count + 1L
  }
}

cat(sprintf(
  "Validated %s GMM outputs at index %d: %d successful, %d failed study/studies.\n",
  family, index, success_count, failure_count
))

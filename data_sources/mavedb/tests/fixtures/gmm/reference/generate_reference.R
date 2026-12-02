# Rebuild deterministic R references from fixed draws and log-likelihoods.
# This helper is fixture-generation code; it does not compile or sample Stan.

suppressPackageStartupMessages({
  library(dplyr)
  library(loo)
  library(posterior)
  library(purrr)
  library(readr)
  library(sn)
  library(stringr)
  library(tibble)
  library(tidyr)
})

reference_root <- Sys.getenv(
  "MAVEDB_GMM_REFERENCE_ROOT",
  unset = file.path("..", "ot_perturbation_catalog_mave_experiments")
)
source(file.path(reference_root, "src", "gmms.R"))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
out_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

iterations <- 24L
chains <- 2L
model_names <- c("flexible", "ko", "del", "neut", "pos")
raw_variables <- c(
  "lp__",
  "frac_neut",
  "frac_non_neut[1]",
  "frac_non_neut[2]",
  "frac_non_neut[3]",
  "theta_noise",
  "theta_ko",
  "theta_del",
  "theta_neut",
  "theta_pos",
  "beta",
  "delta",
  "sigma_neut",
  "y_median",
  "y_mad"
)

scores <- tibble(
  score_urn = "urn:fixture:gmm-deterministic",
  hgvs_nt = c("c.1A>G", NA, "c.2G>A", NA, "c.4T>C", "c.5G>A", "c.6C>T", NA),
  hgvs_pro = c(
    "p.Lys1Arg",
    "p.Lys1Arg",
    "p.Gly2=",
    "p.Gly2Ter",
    "p.=" ,
    "p.Val4Gly",
    "p.Val4Gly",
    "p.Gln5Arg"
  ),
  score = c(-2.2, -1.1, -0.3, -0.3, 0.25, 0.85, 1.6, 2.2)
)
write_tsv(scores, file.path(out_dir, "transform_inputs.tsv"), na = "NA")

score_median <- median(scores$score)
score_mad <- mad(scores$score)
model_offset <- c(flexible = 0.04, ko = 0, del = -0.025, neut = -0.05, pos = 0.08)

make_draws <- function(model) {
  draws <- expand.grid(iteration = seq_len(iterations), chain = seq_len(chains)) %>%
    arrange(chain, iteration)
  phase <- 2 * pi * draws$iteration / iterations + 0.37 * draws$chain
  frac_neut <- switch(
    model,
    flexible = 0.79 + 0.025 * sin(phase),
    ko = 0.65 + 0.025 * sin(phase),
    del = 0.72 + 0.020 * sin(phase),
    neut = 0.86 + 0.020 * sin(phase),
    pos = 0.72 + 0.020 * sin(phase)
  )
  sigma_neut <- switch(
    model,
    flexible = 0.10 + 0.008 * cos(phase),
    ko = 0.10 + 0.008 * cos(phase),
    del = 0.10 + 0.006 * cos(phase),
    neut = rep(0.15, nrow(draws)),
    pos = 0.10 + 0.006 * cos(phase)
  )
  beta <- switch(
    model,
    flexible = 1.50 + 0.08 * cos(phase),
    ko = 1.70 + 0.08 * cos(phase),
    del = 1.50 + 0.06 * cos(phase),
    neut = 1.00 + 0.015 * cos(phase),
    pos = 1.50 + 0.07 * cos(phase)
  )
  delta <- switch(
    model,
    flexible = 0.00 + 0.05 * sin(phase),
    ko = -0.20 + 0.05 * sin(phase),
    del = -0.10 + 0.035 * sin(phase),
    neut = 0.00 + 0.03 * sin(phase),
    pos = 0.00 + 0.04 * sin(phase)
  )

  frac_ko <- 0.55 + 0.02 * sin(phase)
  frac_del <- 0.35 - 0.01 * sin(phase)
  frac_pos <- 1 - frac_ko - frac_del
  theta_noise <- switch(
    model,
    flexible = rep(0.01, nrow(draws)),
    ko = rep(0.01, nrow(draws)),
    del = rep(0.01, nrow(draws)),
    neut = rep(0.03, nrow(draws)),
    pos = rep(0.01, nrow(draws))
  )
  theta_ko <- switch(
    model,
    flexible = frac_ko * (1 - frac_neut - theta_noise),
    ko = 0.5 * (1 - frac_neut - theta_noise - 0.03),
    del = rep(0.001, nrow(draws)),
    neut = rep(0.001, nrow(draws)),
    pos = rep(0.001, nrow(draws))
  )
  theta_del <- switch(
    model,
    flexible = frac_del * (1 - frac_neut - theta_noise),
    ko = 0.5 * (1 - frac_neut - theta_noise - 0.03),
    del = 1 - frac_neut - theta_noise - 0.03 - 0.001,
    neut = 0.5 * (1 - frac_neut - theta_noise - 0.001),
    pos = rep(0.1, nrow(draws))
  )
  theta_neut <- frac_neut
  theta_pos <- switch(
    model,
    flexible = frac_pos * (1 - frac_neut - theta_noise),
    ko = rep(0.03, nrow(draws)),
    del = rep(0.03, nrow(draws)),
    neut = 0.5 * (1 - frac_neut - theta_noise - 0.001),
    pos = 1 - frac_neut - theta_noise - 0.001 - 0.1
  )
  frac_non_neut <- if (model == "flexible") {
    list(frac_ko, frac_del, frac_pos)
  } else {
    list(rep(NA_real_, nrow(draws)), rep(NA_real_, nrow(draws)), rep(NA_real_, nrow(draws)))
  }

  tibble(
    model = model,
    chain = draws$chain,
    iteration = draws$iteration,
    lp__ = -8 + 0.3 * match(model, model_names) + 0.25 * sin(phase) + 0.03 * draws$chain,
    frac_neut = frac_neut,
    `frac_non_neut[1]` = frac_non_neut[[1]],
    `frac_non_neut[2]` = frac_non_neut[[2]],
    `frac_non_neut[3]` = frac_non_neut[[3]],
    theta_noise = theta_noise,
    theta_ko = theta_ko,
    theta_del = theta_del,
    theta_neut = theta_neut,
    theta_pos = theta_pos,
    beta = beta,
    delta = delta,
    sigma_neut = sigma_neut,
    y_median = rep(score_median, nrow(draws)),
    y_mad = rep(score_mad, nrow(draws))
  )
}

draws <- bind_rows(lapply(model_names, make_draws)) %>%
  select(model, chain, iteration, all_of(raw_variables))
write_tsv(draws, file.path(out_dir, "draws.tsv"), na = "NA")

observation_base <- c(-0.8, -1.0, -0.65, -0.9, -1.1, -0.72, -0.95, -0.6)
observations <- seq_along(observation_base)
log_lik <- bind_rows(lapply(model_names, function(model) {
  offset <- unname(model_offset[[model]])
  expand.grid(
    observation = observations,
    iteration = seq_len(iterations),
    chain = seq_len(chains)
  ) %>%
    as_tibble() %>%
    mutate(
      model = model,
      value = observation_base[observation] + offset +
        0.12 * cos(2 * pi * iteration / iterations + 0.7 * chain + 0.22 * observation) +
        0.035 * sin(2 * pi * iteration / 8 + 0.3 * chain + 0.4 * observation)
    ) %>%
    select(model, chain, iteration, observation, value)
})) %>%
  arrange(model, chain, iteration, observation)
write_tsv(log_lik, file.path(out_dir, "log_lik.tsv"), na = "NA")

posterior_summary <- bind_rows(lapply(model_names, function(model) {
  model_name <- model
  model_draws <- filter(draws, .data$model == model_name) %>% arrange(chain, iteration)
  variables <- raw_variables[!vapply(model_draws[raw_variables], function(x) all(is.na(x)), logical(1))]
  if (anyNA(model_draws[variables])) {
    stop("unexpected missing draw value for ", model, ": ",
         paste(variables[vapply(model_draws[variables], anyNA, logical(1))], collapse = ", "))
  }
  posterior_df <- model_draws %>%
    select(chain, iteration, all_of(variables)) %>%
    rename(.chain = chain, .iteration = iteration) %>%
    mutate(.draw = row_number()) %>%
    select(.chain, .iteration, .draw, everything())
  q5 <- function(x) unname(quantile(x, probs = 0.05))
  q95 <- function(x) unname(quantile(x, probs = 0.95))
  posterior::summarise_draws(
    posterior::as_draws_df(posterior_df),
    mean = mean,
    median = median,
    sd = sd,
    mad = stats::mad,
    q5 = q5,
    q95 = q95,
    rhat = posterior::rhat,
    ess_bulk = posterior::ess_bulk,
    ess_tail = posterior::ess_tail
  ) %>%
    mutate(model = model, .before = 1)
})) %>%
  select(model, variable, mean, median, sd, mad, q5, q95, rhat, ess_bulk, ess_tail)
write_tsv(posterior_summary, file.path(out_dir, "posterior_summary.tsv"), na = "NA")

make_log_lik_array <- function(model) {
  model_name <- model
  model_rows <- filter(log_lik, .data$model == model_name)
  out <- array(
    NA_real_,
    dim = c(iterations, chains, length(observations)),
    dimnames = list(NULL, NULL, as.character(observations))
  )
  for (row in seq_len(nrow(model_rows))) {
    item <- model_rows[row, ]
    out[item$iteration, item$chain, item$observation] <- item$value
  }
  out
}

logmeanexp <- function(x) {
  maximum <- max(x)
  maximum + log(mean(exp(x - maximum)))
}

loo_objects <- list()
relative_eff_rows <- list()
pointwise_rows <- list()
summary_rows <- list()
for (model in model_names) {
  log_lik_array <- make_log_lik_array(model)
  r_eff <- loo::relative_eff(exp(log_lik_array))
  loo_fit <- loo::loo(log_lik_array, r_eff = r_eff, cores = 1)
  loo_objects[[model]] <- loo_fit

  relative_eff_rows[[model]] <- tibble(
    model = model,
    observation = observations,
    relative_eff = as.numeric(r_eff)
  )
  pointwise <- as.data.frame(loo_fit$pointwise)
  lpd <- vapply(observations, function(observation) {
    logmeanexp(as.vector(log_lik_array[, , observation]))
  }, numeric(1))
  pointwise_rows[[model]] <- tibble(
    model = model,
    observation = observations,
    lpd_i = lpd,
    elpd_loo_i = pointwise$elpd_loo,
    p_loo_i = pointwise$p_loo,
    looic_i = pointwise$looic,
    pareto_k = pointwise$influence_pareto_k,
    mcse_elpd_loo_i = pointwise$mcse_elpd_loo
  )
  estimate <- loo_fit$estimates
  summary_rows[[model]] <- tibble(
    model = model,
    n_observations = length(observations),
    elpd_loo = estimate["elpd_loo", "Estimate"],
    se_elpd_loo = estimate["elpd_loo", "SE"],
    p_loo = estimate["p_loo", "Estimate"],
    se_p_loo = estimate["p_loo", "SE"],
    looic = estimate["looic", "Estimate"],
    se_looic = estimate["looic", "SE"]
  )
}
relative_eff_expected <- bind_rows(relative_eff_rows)
pointwise_expected <- bind_rows(pointwise_rows)
loo_summary <- bind_rows(summary_rows)
write_tsv(relative_eff_expected, file.path(out_dir, "relative_eff.tsv"), na = "NA")
write_tsv(pointwise_expected, file.path(out_dir, "loo_pointwise.tsv"), na = "NA")
write_tsv(loo_summary, file.path(out_dir, "loo_summary.tsv"), na = "NA")

comparison <- as_tibble(loo::loo_compare(loo_objects[c("ko", "del", "neut")]))
write_tsv(comparison, file.path(out_dir, "loo_compare.tsv"), na = "NA")

transform_outputs <- bind_rows(lapply(model_names, function(model) {
  model_name <- model
  model_summary <- filter(posterior_summary, .data$model == model_name)
  fitted_summary <- model_summary %>%
    filter(variable %in% names(model_param_names)) %>%
    mutate(variable = unlist(model_param_names[variable]))
  params <- fitted_summary %>%
    select(variable, median) %>%
    pivot_wider(names_from = variable, values_from = median)
  transformed_scores(scores %>% mutate(s = score) %>% select(-score), params) %>%
    mutate(model = model_name, .before = 1)
}))
write_tsv(transform_outputs, file.path(out_dir, "transformed_scores.tsv"), na = "NA")

density_outputs <- bind_rows(lapply(model_names, function(model) {
  model_name <- model
  model_summary <- filter(posterior_summary, .data$model == model_name)
  fitted_summary <- model_summary %>%
    filter(variable %in% names(model_param_names)) %>%
    mutate(variable = unlist(model_param_names[variable]))
  params <- fitted_summary %>%
    select(variable, median) %>%
    pivot_wider(names_from = variable, values_from = median)
  transformed_density_from_params(params, length_out = 5) %>%
    mutate(model = model_name, .before = 1)
}))
write_tsv(density_outputs, file.path(out_dir, "transformed_density.tsv"), na = "NA")

cat("Generated deterministic reference fixtures with R", as.character(getRversion()),
    "posterior", as.character(packageVersion("posterior")),
    "loo", as.character(packageVersion("loo")), "\n")

# Capture the six legacy downstream tables without calling any Stan sampler.
# The process_study_* implementations above remain the source of the table
# transformations; only their fit_* inputs are replaced with fixed references.
stan_summary_order <- list(
  flexible = c(
    "lp__", "frac_neut", "frac_ko", "frac_del", "frac_pos", "sigma_neut",
    "beta", "delta", "theta_noise", "theta_ko", "theta_del", "theta_neut",
    "theta_pos", "median", "mad"
  ),
  ko = c(
    "lp__", "frac_neut", "sigma_neut", "beta", "delta", "theta_noise",
    "theta_ko", "theta_del", "theta_neut", "theta_pos", "median", "mad"
  ),
  del = c(
    "lp__", "frac_neut", "sigma_neut", "beta", "delta", "theta_noise",
    "theta_ko", "theta_del", "theta_neut", "theta_pos", "median", "mad"
  ),
  neut = c(
    "lp__", "frac_neut", "beta", "delta", "theta_noise", "theta_ko",
    "theta_del", "theta_neut", "theta_pos", "sigma_neut", "median", "mad"
  ),
  pos = c(
    "lp__", "frac_neut", "sigma_neut", "beta", "delta", "theta_noise",
    "theta_ko", "theta_del", "theta_neut", "theta_pos", "median", "mad"
  )
)

fixed_fit <- function(model) {
  model_name <- model
  model_summary <- posterior_summary %>%
    filter(.data$model == model_name) %>%
    mutate(variable = unname(unlist(model_param_names)[variable]))
  order_for_model <- stan_summary_order[[model]]
  model_summary <- model_summary %>%
    mutate(.order = match(variable, order_for_model)) %>%
    arrange(.order) %>%
    select(-.order)
  if (
    nrow(model_summary) != length(order_for_model) ||
      anyNA(model_summary$variable) ||
      anyNA(match(model_summary$variable, order_for_model))
  ) {
    stop(
      "fixed summary does not match Stan variable order for ", model,
      ": n=", nrow(model_summary), ", expected=", length(order_for_model),
      ", variables=", paste(model_summary$variable, collapse = ",")
    )
  }

  model_draws <- draws %>%
    filter(.data$model == model_name) %>%
    arrange(chain, iteration) %>%
    mutate(draw = row_number())
  if (model == "flexible") {
    model_posterior <- model_draws %>%
      select(
        iteration, chain, draw, lp__, frac_neut,
        `frac_non_neut[1]`, `frac_non_neut[2]`, `frac_non_neut[3]`,
        theta_noise, theta_ko, theta_del, theta_neut, theta_pos, beta, delta,
        sigma_neut
      )
  } else {
    mode_posterior_columns <- c(
      "iteration", "chain", "draw", "lp__",
      if (model != "neut") "frac_neut",
      "theta_noise", "theta_ko", "theta_del", "theta_neut", "theta_pos",
      "beta", "delta", "sigma_neut"
    )
    model_posterior <- model_draws %>% select(all_of(mode_posterior_columns))
  }

  model_params <- model_summary %>%
    select(variable, median) %>%
    pivot_wider(names_from = variable, values_from = median)

  list(
    posterior = model_posterior,
    fit_summary = model_summary %>% select(-model),
    params = model_params,
    loo = loo_objects[[model]]
  )
}

fit_flexible_gmm <- function(y, ...) {
  fixed_fit("flexible")
}
fit_ko_gmm <- function(y, ...) fixed_fit("ko")
fit_del_gmm <- function(y, ...) fixed_fit("del")
fit_neut_gmm <- function(y, ...) fixed_fit("neut")
fit_pos_gmm <- function(y, ...) fixed_fit("pos")

# loo 2.10 adds a model column; the legacy process function adds that label
# from row names, so adapt only this call boundary to avoid duplicate columns.
loo_compare <- function(x, ...) {
  comparison <- loo::loo_compare(x, ...)
  if ("model" %in% names(comparison)) {
    row_names <- comparison$model
    comparison$model <- NULL
    rownames(comparison) <- row_names
  }
  comparison
}

legacy_loo_columns <- c(
  "model", "elpd_diff", "se_diff", "elpd_loo", "se_elpd_loo", "p_loo",
  "se_p_loo", "looic", "se_looic"
)
table_fixture_root <- file.path(dirname(out_dir), "tables")
fixture_scores <- scores %>% mutate(score_urn = "urn:fixture:gmm-deterministic")

write_study_tables <- function(fit, family) {
  family_dir <- file.path(table_fixture_root, family)
  dir.create(family_dir, recursive = TRUE, showWarnings = FALSE)
  tables <- list(
    score = fit$scores,
    density = bind_cols(tibble(score_urn = fit$scores$score_urn[[1]]), fit$densities),
    fitted_params = bind_cols(tibble(score_urn = fit$scores$score_urn[[1]]), fit$params),
    posterior = bind_cols(tibble(score_urn = fit$scores$score_urn[[1]]), fit$posterior),
    fit_summary = bind_cols(tibble(score_urn = fit$scores$score_urn[[1]]), fit$fit_summary),
    loo = bind_cols(
      tibble(score_urn = fit$scores$score_urn[[1]]),
      fit$loo_tbl %>% select(all_of(legacy_loo_columns))
    )
  )
  for (table_name in names(tables)) {
    write_tsv(
      tables[[table_name]],
      file.path(family_dir, paste0(table_name, "0.tsv")),
      na = "NA"
    )
  }
}

flexible_tables <- process_study_flexible(
  "urn:fixture:gmm-deterministic", fixture_scores
)
modes_tables <- process_study_modes(
  "urn:fixture:gmm-deterministic", fixture_scores
)
write_study_tables(flexible_tables, "flexible")
write_study_tables(modes_tables, "modes")

# Compact structural reader case: the original best candidate is absent from
# the retained LOO subset, so the next retained candidate is marked as winner.
# Numeric values are copied from the full fixed-draw golden; no new values are
# computed or presented as a scientific fit.
filtered_reader_dir <- file.path(dirname(out_dir), "reader_filtered_best_modes")
dir.create(filtered_reader_dir, recursive = TRUE, showWarnings = FALSE)
read_table_fixture <- function(table_name) {
  read_tsv(
    file.path(table_fixture_root, "modes", paste0(table_name, "0.tsv")),
    na = character(),
    col_types = cols(.default = col_character()),
    name_repair = "minimal",
    show_col_types = FALSE
  )
}
filtered_reader_tables <- list(
  score = read_table_fixture("score") %>%
    group_by(model) %>% slice_head(n = 1) %>% ungroup() %>%
    mutate(top_model = if_else(model == "del", "TRUE", "FALSE")),
  density = read_table_fixture("density") %>%
    group_by(model) %>% slice_head(n = 1) %>% ungroup() %>%
    mutate(top_model = if_else(model == "del", "TRUE", "FALSE")),
  fitted_params = read_table_fixture("fitted_params") %>%
    mutate(top_model = if_else(model == "del", "TRUE", "FALSE")),
  posterior = read_table_fixture("posterior") %>%
    group_by(model) %>% slice_head(n = 1) %>% ungroup() %>%
    mutate(top_model = if_else(model == "del", "TRUE", "FALSE")),
  fit_summary = read_table_fixture("fit_summary") %>%
    mutate(top_model = if_else(model == "del", "TRUE", "FALSE")),
  loo = read_table_fixture("loo") %>% filter(model != "ko")
)
for (table_name in names(filtered_reader_tables)) {
  write_tsv(
    filtered_reader_tables[[table_name]],
    file.path(filtered_reader_dir, paste0(table_name, "0.tsv")),
    na = "NA"
  )
}

cat(
  "Generated six-table fixed-draw references under", table_fixture_root,
  "with R", as.character(getRversion()),
  "posterior", as.character(packageVersion("posterior")),
  "loo", as.character(packageVersion("loo")), "\n"
)

# adni_dp_pipeline.R

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(jsonlite)
  library(broom)
})

# Source helper functions when this file is used as a script.
# In a formal R package, helper functions should live in R/ and this source()
# line should be removed.
helper_path <- file.path(getOption("dp.code_dir", getwd()), "dp_helpers.R")

if (file.exists(helper_path)) {
  source(helper_path)
} else {
  warning("dp_helpers.R was not found at: ", helper_path)
}


#' Convert Model Configuration to a List of Models
#'
#' Converts model configuration objects into a consistent list format.
#'
#' @param models A model configuration object from the JSON config.
#'
#' @return A list of model configuration objects.
#'
#' @keywords internal
as_model_list <- function(models) {
  if (is.null(models)) {
    return(list())
  }
  
  if (is.data.frame(models)) {
    return(lapply(seq_len(nrow(models)), function(i) {
      as.list(models[i, , drop = FALSE])
    }))
  }
  
  if (is.list(models) && !is.null(names(models)) && "model_name" %in% names(models)) {
    return(list(models))
  }
  
  if (is.list(models)) {
    return(models)
  }
  
  list()
}

#' Select Standardized Variable When Available
#'
#' Returns the standardized version of a variable if a column named
#' `<variable>_STD` exists in the data. Otherwise, returns the original variable
#' name.
#'
#' @param var Character scalar. Variable name.
#' @param data A data frame.
#'
#' @return Character scalar containing the selected variable name.
#'
#' @keywords internal
prefer_standardized <- function(var, data) {
  std_var <- paste0(var, "_STD")
  
  if (std_var %in% names(data)) {
    std_var
  } else {
    var
  }
}


#' Fit a Differentially Private Longitudinal Model
#'
#' Fits a longitudinal linear regression model for ADNI-style repeated-measures
#' data and releases its coefficients via sufficient-statistic perturbation:
#' the design crossproduct `X'X`, the outcome crossproduct `X'y`, and the
#' record/participant counts are noised with the analytic Gaussian mechanism
#' (participant-level, add/remove adjacency), and the coefficients are a ridge
#' solve of the noised statistics (pure post-processing).
#'
#' The scientific model is preserved, while participant-level contribution is
#' bounded before fitting. This function limits the maximum number of visits per
#' participant, fits a linear model, and derives the DP release from the design
#' matrix of the same formula.
#'
#' @param df A data frame containing the prepared ADNI-style analysis data.
#' @param model_config A list describing the model. Expected fields include:
#'   `model_name`, `outcome`, `time`, `covariates`, and either `main_predictor`
#'   (single) or `main_predictors` (vector, e.g. symptom clusters), plus
#'   optionally `interactions` (list of variable-name pairs).
#' @param config A list containing global DP settings. Expected fields include:
#'   `privacy_unit`, `max_visits_per_participant`, and `delta`.
#' @param epsilon Numeric scalar. Privacy budget used for this model run.
#'
#' @return A list with two tibbles: `dp` (DP-only release: term, `dp_estimate`,
#'   mechanism-noise `noise_se`/`ci_low`/`ci_high`/`p_value_noise`, mechanism
#'   metadata, noised counts, privacy parameters) and `utility` (true-vs-DP
#'   comparison for evaluation only, marked NOT_FOR_RELEASE). Returns `NULL`
#'   if required columns are missing or the model cannot be fit.
#'
#' @details
#' The non-private `lm()` fit is computed solely to populate the `utility`
#' evaluation output; it never enters the DP release. Entry bounds for the
#' sensitivity derivation come from the FULL prepared data frame (`df`), not
#' the visit-limited model subset, because the standardization constants were
#' computed on the full frame.
#'
#' @export
run_dp_longitudinal_model <- function(df, model_config, config, epsilon) {
  outcome <- model_config$outcome
  time <- model_config$time
  covariates <- model_config$covariates
  model_name <- model_config$model_name

  main_predictor_vars <- unique(c(
    if (!is.null(model_config$main_predictor)) {
      as.character(model_config$main_predictor)
    } else {
      character(0)
    },
    if (!is.null(model_config$main_predictors)) {
      as.character(unlist(model_config$main_predictors))
    } else {
      character(0)
    }
  ))

  required_cols <- unique(c(
    config$privacy_unit,
    outcome,
    time,
    main_predictor_vars,
    covariates
  ))

  if (!check_required_columns(df, required_cols, model_name)) {
    return(NULL)
  }

  df_model <- df %>%
    limit_visits(
      id_col = config$privacy_unit,
      time_col = time,
      max_visits = config$max_visits_per_participant
    )

  outcome_use <- prefer_standardized(outcome, df_model)
  time_use <- prefer_standardized(time, df_model)

  main_predictors_use <- unname(vapply(
    main_predictor_vars,
    prefer_standardized,
    FUN.VALUE = character(1),
    data = df_model
  ))

  covariates_use <- unname(vapply(
    covariates,
    prefer_standardized,
    FUN.VALUE = character(1),
    data = df_model
  ))

  # Standardization can only be skipped for absent columns: strip any residual
  # NA names so they never leak into the model formula.
  main_predictors_use <- main_predictors_use[!is.na(main_predictors_use)]
  covariates_use <- covariates_use[!is.na(covariates_use)]
  
  all_vars <- unique(c(
    config$privacy_unit,
    outcome_use,
    time_use,
    main_predictors_use,
    covariates_use
  ))

  df_model <- safe_model_data(df_model, all_vars)

  if (nrow(df_model) < 20) {
    warning("Skipping ", model_name, ": too few complete records.")
    return(NULL)
  }

  # Interaction terms come from config pair specs (standardized here at
  # formula-build time) and are placed after the main effects, following the
  # established term order: time, predictors, interactions, covariates.
  interactions <- if (is.null(model_config$interactions)) {
    list()
  } else {
    model_config$interactions
  }

  interaction_terms <- unname(vapply(
    interactions,
    function(pair) {
      paste(
        prefer_standardized(pair[1], df_model),
        prefer_standardized(pair[2], df_model),
        sep = ":"
      )
    },
    FUN.VALUE = character(1)
  ))

  rhs <- paste(
    unique(c(time_use, main_predictors_use, interaction_terms, covariates_use)),
    collapse = " + "
  )

  model_formula <- as.formula(paste(outcome_use, "~", rhs))
  
  fit <- tryCatch(
    lm(model_formula, data = df_model),
    error = function(e) {
      warning("Model failed: ", model_name, " | ", e$message)
      NULL
    }
  )
  
  if (is.null(fit)) {
    return(NULL)
  }
  
  tidy_fit <- broom::tidy(fit)

  # Sufficient-statistic perturbation: noise the design crossproduct, the
  # outcome crossproduct, and the counts with the analytic Gaussian mechanism,
  # then solve a ridge system (pure post-processing of the noised statistics).
  X <- stats::model.matrix(model_formula, data = df_model)
  y <- as.numeric(df_model[[outcome_use]])

  # Bounds must be derived from the FULL prepared frame: the standardization
  # constants were computed there, before visit limiting.
  bounds_x <- entry_bounds(
    formula = model_formula,
    design = X,
    data = df,
    clip_bounds = config$clip_bounds
  )
  bound_y <- variable_bound(
    var = outcome_use,
    data = df,
    clip_bounds = config$clip_bounds
  )

  ssp <- ssp_gaussian_lm(
    X = X,
    y = y,
    n_participants_true = dplyr::n_distinct(df_model[[config$privacy_unit]]),
    k = config$max_visits_per_participant,
    bounds_x = bounds_x,
    bound_y = bound_y,
    epsilon = epsilon,
    delta = config$delta
  )

  dp_tbl <- tibble::tibble(
    term = names(ssp$dp_coef),
    dp_estimate = as.numeric(ssp$dp_coef),
    noise_se = as.numeric(ssp$dp_noise_se),
    ci_low = dp_estimate - 1.96 * noise_se,
    ci_high = dp_estimate + 1.96 * noise_se,
    p_value_noise = 2 * stats::pnorm(-abs(dp_estimate) / noise_se),
    epsilon = epsilon,
    model_name = model_name,
    model_type = "DP longitudinal linear regression",
    mechanism = "sufficient-statistic perturbation (analytic Gaussian)",
    formula = paste(deparse(model_formula), collapse = " "),
    n_records_dp = ssp$dp_n_records,
    n_participants_dp = ssp$dp_n_participants,
    privacy_unit = config$privacy_unit,
    max_visits = config$max_visits_per_participant,
    delta = config$delta,
    ridge_lambda = ssp$lambda_used,
    uncertainty_type = "mechanism noise only (not sampling uncertainty)"
  )

  utility_tbl <- tibble::tibble(
    release_status = "NOT_FOR_RELEASE - contains non-private model estimates",
    term = tidy_fit$term,
    estimate = tidy_fit$estimate,
    std.error = tidy_fit$std.error,
    statistic = tidy_fit$statistic,
    p.value = tidy_fit$p.value,
    dp_estimate = as.numeric(ssp$dp_coef)[match(tidy_fit$term, names(ssp$dp_coef))],
    abs_diff = abs(
      as.numeric(ssp$dp_coef)[match(tidy_fit$term, names(ssp$dp_coef))] -
        tidy_fit$estimate
    ),
    epsilon = epsilon,
    model_name = model_name,
    n_records_true = nrow(df_model),
    n_participants_true = dplyr::n_distinct(df_model[[config$privacy_unit]])
  )

  list(dp = dp_tbl, utility = utility_tbl)
}


#' Fit a Differentially Private Logistic Regression Model
#'
#' Fits a participant-level DP logistic regression for ADNI-style progression
#' outcomes (one row per participant) and releases coefficients via output
#' perturbation on a ridge-regularized logistic ERM objective (Chaudhuri,
#' Monteleoni & Sarwate 2011): the internal penalized fit is never released;
#' isotropic Gaussian noise calibrated to the minimizer's L2 sensitivity
#' `Delta = 2G / (lambda * n_floor)` is added to it. `n_floor` is a public
#' constant, so no DP count is needed for noise calibration.
#'
#' @param df_prog One-row-per-participant data frame with the progression
#'   outcome (from `derive_progression_outcomes()`).
#' @param df_full The FULL prepared long data frame; used to recompute exact
#'   entry bounds for `*_STD` columns (standardization constants come from
#'   the full frame).
#' @param model_config A list describing the model. Expected fields include:
#'   `model_name`, `outcome`, `main_predictor`, and `covariates`; optionally
#'   `ridge_lambda`/`n_floor` overrides of the config defaults.
#' @param config A list containing global DP settings. Expected fields include:
#'   `privacy_unit`, `delta`, and `logistic_defaults`.
#' @param epsilon Numeric scalar. Privacy budget used for this model run.
#'
#' @return A list with two tibbles: `dp` (same schema as the longitudinal DP
#'   release; `noise_se` is the per-coefficient noise SD, identical across
#'   terms) and `utility` (non-private glm and penalized fits vs DP, marked
#'   NOT_FOR_RELEASE). Returns `NULL` if required columns are missing or too
#'   few complete records exist.
#'
#' @details
#' The released estimate targets the PENALIZED minimizer; ridge shrinkage bias
#' is a documented limitation. Hard `stop()` when the complete-case sample has
#' fewer than `n_floor + 1` participants: the declared sensitivity would no
#' longer be conservative, so no outputs are produced.
#'
#' @export
run_dp_logistic_model <- function(df_prog, df_full, model_config, config, epsilon) {
  outcome <- model_config$outcome
  predictor <- model_config$main_predictor
  covariates <- model_config$covariates
  model_name <- model_config$model_name

  required_cols <- unique(c(
    config$privacy_unit,
    outcome,
    predictor,
    covariates
  ))

  if (!check_required_columns(df_prog, required_cols, model_name)) {
    return(NULL)
  }

  predictor_use <- prefer_standardized(predictor, df_prog)

  covariates_use <- unname(vapply(
    covariates,
    prefer_standardized,
    FUN.VALUE = character(1),
    data = df_prog
  ))

  # The outcome is a 0/1 event flag: never standardized.
  all_vars <- unique(c(
    config$privacy_unit,
    outcome,
    predictor_use,
    covariates_use
  ))

  df_model <- safe_model_data(df_prog, all_vars)

  if (nrow(df_model) < 20) {
    warning("Skipping ", model_name, ": too few complete records.")
    return(NULL)
  }

  # Drop factor levels absent from the stratum (e.g. baseline diagnoses of
  # other strata): they would create all-zero design columns.
  df_model <- droplevels(df_model)

  ridge_default <- 0.05
  n_floor_default <- 500

  if (!is.null(config$logistic_defaults$ridge_lambda)) {
    ridge_default <- as.numeric(config$logistic_defaults$ridge_lambda)
  }

  if (!is.null(config$logistic_defaults$n_floor)) {
    n_floor_default <- as.numeric(config$logistic_defaults$n_floor)
  }

  lambda <- if (!is.null(model_config$ridge_lambda)) {
    as.numeric(model_config$ridge_lambda)
  } else {
    ridge_default
  }

  n_floor <- if (!is.null(model_config$n_floor)) {
    as.numeric(model_config$n_floor)
  } else {
    n_floor_default
  }

  if (nrow(df_model) - 1 < n_floor) {
    stop(
      "Logistic model ", model_name, " has ", nrow(df_model),
      " complete-case participants, fewer than n_floor + 1 = ",
      n_floor + 1, ". The declared sensitivity would not be conservative. ",
      "No outputs were written."
    )
  }

  rhs <- paste(c(predictor_use, covariates_use), collapse = " + ")
  model_formula <- as.formula(paste(outcome, "~", rhs))

  X <- stats::model.matrix(model_formula, data = df_model)
  y <- as.numeric(df_model[[outcome]])

  # Bounds must be derived from the FULL prepared frame: the standardization
  # constants were computed there (same rationale as the longitudinal model).
  bounds_x <- entry_bounds(
    formula = model_formula,
    design = X,
    data = df_full,
    clip_bounds = config$clip_bounds
  )

  fit_dp <- dp_logistic_output_perturbation(
    X = X,
    y = y,
    lambda = lambda,
    n_pub = n_floor,
    bounds_x = bounds_x,
    epsilon = epsilon,
    delta = config$delta
  )

  dp_tbl <- tibble::tibble(
    term = names(fit_dp$dp_coef),
    dp_estimate = as.numeric(fit_dp$dp_coef),
    noise_se = fit_dp$sigma,
    ci_low = dp_estimate - 1.96 * noise_se,
    ci_high = dp_estimate + 1.96 * noise_se,
    p_value_noise = 2 * stats::pnorm(-abs(dp_estimate) / noise_se),
    epsilon = epsilon,
    model_name = model_name,
    model_type = "DP logistic regression",
    mechanism = paste(
      "output perturbation on ridge-regularized logistic ERM",
      "(Chaudhuri, Monteleoni & Sarwate 2011)"
    ),
    formula = paste(deparse(model_formula), collapse = " "),
    # The logistic release reports the PUBLIC count floor, not a DP statistic.
    n_records_dp = fit_dp$n_pub,
    n_participants_dp = fit_dp$n_pub,
    privacy_unit = config$privacy_unit,
    max_visits = 1L,
    delta = config$delta,
    ridge_lambda = lambda,
    uncertainty_type = "mechanism noise only (not sampling uncertainty)"
  )

  glm_fit <- tryCatch(
    stats::glm(model_formula, data = df_model, family = stats::binomial()),
    error = function(e) {
      warning("Non-private glm failed: ", model_name, " | ", e$message)
      NULL
    }
  )

  if (is.null(glm_fit)) {
    return(NULL)
  }

  tidy_fit <- broom::tidy(glm_fit)

  utility_tbl <- tibble::tibble(
    release_status = "NOT_FOR_RELEASE - contains non-private model estimates",
    term = tidy_fit$term,
    estimate = tidy_fit$estimate,
    std.error = tidy_fit$std.error,
    statistic = tidy_fit$statistic,
    p.value = tidy_fit$p.value,
    dp_estimate = as.numeric(fit_dp$dp_coef)[match(tidy_fit$term, names(fit_dp$dp_coef))],
    abs_diff = abs(
      as.numeric(fit_dp$dp_coef)[match(tidy_fit$term, names(fit_dp$dp_coef))] -
        tidy_fit$estimate
    ),
    # The penalized internal fit: makes the ridge shrinkage visible.
    ridge_estimate = as.numeric(fit_dp$beta_hat)[match(tidy_fit$term, names(fit_dp$beta_hat))],
    epsilon = epsilon,
    model_name = model_name,
    n_records_true = nrow(df_model),
    n_participants_true = dplyr::n_distinct(df_model[[config$privacy_unit]])
  )

  list(dp = dp_tbl, utility = utility_tbl)
}


#' Run the ADNI Differential Privacy Modeling Pipeline
#'
#' Executes the full ADNI-style DP modeling workflow. The pipeline reads an input
#' dataset, loads a JSON configuration file, prepares the data, runs configured
#' longitudinal and logistic models across multiple epsilon values, and writes
#' outputs to the selected output directory.
#'
#' @param input_path Character scalar. Path to the input ADNI-style CSV file.
#' @param config_path Character scalar. Path to the JSON configuration file.
#' @param output_dir Character scalar. Directory where output files should be
#'   written.
#'
#' @return Invisibly returns a tibble containing all model results. Output files
#'   are written to `output_dir`.
#'
#' @details
#' The pipeline performs the following steps:
#'
#' \enumerate{
#'   \item Loads and normalizes the DP configuration.
#'   \item Reads and standardizes the input data.
#'   \item Creates derived variables (MRI/ICV ratios, NPI symptom clusters,
#'     filled severity) in trusted pre-processing.
#'   \item Applies clipping to configured continuous variables.
#'   \item Converts configured categorical variables to factors.
#'   \item Creates standardized versions of configured numeric variables.
#'   \item Derives per-participant progression outcomes for logistic models.
#'   \item Runs DP longitudinal models (sufficient-statistic perturbation) and
#'     DP logistic models (output perturbation) for each epsilon value.
#'   \item Writes DP model results, a DP summary, a utility evaluation file
#'     (non-private, marked NOT_FOR_RELEASE), and a privacy report.
#' }
#'
#' Privacy budget is PER MODEL and PER EPSILON: each model independently
#' receives the full `(epsilon, delta)` at each epsilon in the grid;
#' cross-model/cross-epsilon composition is not accounted for (stated in the
#' privacy report).
#'
#' This implementation is intended as a research prototype and demonstration of
#' participant-level DP modeling logic for ADNI-style data.
#'
#' @export
run_adni_dp_pipeline <- function(input_path, config_path, output_dir) {
  config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
  config <- normalize_config_names(config)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  df <- readr::read_csv(input_path, show_col_types = FALSE)
  df <- standardize_names(df)
  
  if (!config$privacy_unit %in% names(df)) {
    stop("Privacy unit column not found: ", config$privacy_unit)
  }
  
  # Derived variables are created in trusted (non-private) pre-processing,
  # BEFORE clipping, so they are bounded like any other variable.
  df <- apply_derived_vars(df, config$derived_vars)

  df <- apply_clipping(df, config$clip_bounds)
  df <- prepare_categorical_vars(df, config$categorical_vars)
  df <- standardize_numeric_vars(df, config$standardize_vars)
  
  readr::write_csv(
    df,
    file.path(output_dir, "adni_prepared_dp_input.csv")
  )
  
  longitudinal_models <- as_model_list(config$longitudinal_models)
  logistic_models <- as_model_list(config$logistic_models)

  prog_frames <- list()

  if (length(logistic_models) > 0) {
    prog_frames <- derive_progression_outcomes(df, config)
  }

  all_results <- list()
  all_utility <- list()

  for (eps in config$epsilons) {
    message("Running epsilon = ", eps)

    long_results <- lapply(longitudinal_models, function(model_config) {
      run_dp_longitudinal_model(
        df = df,
        model_config = model_config,
        config = config,
        epsilon = eps
      )
    })

    logi_results <- lapply(logistic_models, function(model_config) {
      prog_df <- prog_frames[[model_config$outcome]]

      if (is.null(prog_df)) {
        warning(
          "Skipping ", model_config$model_name,
          ": progression outcome not derived: ", model_config$outcome
        )
        return(NULL)
      }

      run_dp_logistic_model(
        df_prog = prog_df,
        df_full = df,
        model_config = model_config,
        config = config,
        epsilon = eps
      )
    })

    # Drop skipped models (NULL) before extracting the dp/utility tibbles.
    ok_results <- Filter(Negate(is.null), c(long_results, logi_results))

    all_results[[paste0("epsilon_", eps)]] <- dplyr::bind_rows(
      lapply(ok_results, `[[`, "dp")
    )
    all_utility[[paste0("epsilon_", eps)]] <- dplyr::bind_rows(
      lapply(ok_results, `[[`, "utility")
    )
  }

  results <- dplyr::bind_rows(all_results)
  utility <- dplyr::bind_rows(all_utility)

  if (nrow(results) > 0) {
    readr::write_csv(
      results,
      file.path(output_dir, "dp_model_results.csv")
    )

    readr::write_csv(
      utility,
      file.path(output_dir, "utility_metrics.csv")
    )

    summary_results <- results %>%
      group_by(model_name, model_type, epsilon) %>%
      summarise(
        n_terms = n(),
        mean_abs_dp_estimate = mean(abs(dp_estimate), na.rm = TRUE),
        max_abs_dp_estimate = max(abs(dp_estimate), na.rm = TRUE),
        dp_n_records = dplyr::first(n_records_dp),
        dp_n_participants = dplyr::first(n_participants_dp),
        ridge_lambda = dplyr::first(ridge_lambda),
        .groups = "drop"
      )

    readr::write_csv(
      summary_results,
      file.path(output_dir, "dp_model_summary.csv")
    )
  } else {
    warning("No models produced results.")
  }

  privacy_report <- tibble::tibble(
    privacy_unit = config$privacy_unit,
    delta = config$delta,
    epsilons = paste(config$epsilons, collapse = ", "),
    max_visits_per_participant = config$max_visits_per_participant,
    note = paste(
      "Privacy policy: participant-level add/remove DP with RID as the privacy unit",
      "(one unit contributes at most max_visits_per_participant rows in longitudinal",
      "models, exactly 1 row in logistic models). Budget is PER MODEL and PER",
      "EPSILON: each model independently receives the full (epsilon, delta) at each",
      "epsilon in the grid; cross-model and cross-epsilon composition is NOT",
      "accounted for (releases ship together without composition accounting).",
      "Longitudinal linear models: sufficient-statistic perturbation - per model and",
      "epsilon, the design crossproduct XtX, the outcome crossproduct Xty, and the",
      "counts (n_records, n_participants) are each released via the analytic Gaussian",
      "mechanism (Balle & Wang 2018) at budget (epsilon/3, delta/3) per statistic",
      "group (sequential composition); coefficients are a ridge solve of the noised",
      "statistics (pure post-processing). Logistic progression models: output",
      "perturbation on a ridge-regularized logistic ERM objective (Chaudhuri,",
      "Monteleoni & Sarwate 2011); sensitivity Delta = 2G/(lambda*n_floor) with the",
      "PUBLIC constants lambda and n_floor; the release targets the penalized",
      "minimizer (ridge shrinkage bias is a documented limitation not covered by the",
      "CI); n_records_dp/n_participants_dp report the public n_floor, not a DP",
      "statistic. Entry bounds derive from config clip bounds (exact for *_STD",
      "columns via max(|lo-m|,|hi-m|)/s); derived variables (MRI/ICV ratios, NPI",
      "symptom clusters, filled severity) are computed in trusted pre-processing",
      "with pre-specified bounds. Reported noise_se, confidence intervals, and",
      "p-values are MECHANISM-NOISE-ONLY (first-order propagation for linear models)",
      "and do not cover sampling uncertainty or ridge shrinkage bias.",
      "Releasable files: dp_model_results.csv, dp_model_summary.csv, privacy_report.csv.",
      "NOT for release: utility_metrics.csv (true model estimates) and",
      "adni_prepared_dp_input.csv (full prepared microdata incl. RID).",
      "Limitations: standardization constants (mean/SD) and the data-derived design",
      "schema (factor levels) are treated as public and are not noised;",
      "ridge_lambda encodes data-derived constants."
    )
  )
  
  readr::write_csv(
    privacy_report,
    file.path(output_dir, "privacy_report.csv")
  )
  
  invisible(results)
}
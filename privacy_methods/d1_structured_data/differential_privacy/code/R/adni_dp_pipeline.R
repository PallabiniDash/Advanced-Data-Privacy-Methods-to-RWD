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
#'   `model_name`, `outcome`, `time`, `main_predictor`, `covariates`, and
#'   optionally `interaction`.
#' @param config A list containing global DP settings. Expected fields include:
#'   `privacy_unit`, `max_visits_per_participant`, and `delta`.
#' @param epsilon Numeric scalar. Privacy budget used for this model run.
#'
#' @return A list with two tibbles: `dp` (DP-only release: term, `dp_estimate`,
#'   mechanism metadata, noised counts, privacy parameters) and `utility`
#'   (true-vs-DP comparison for evaluation only, marked NOT_FOR_RELEASE).
#'   Returns `NULL` if required columns are missing or the model cannot be fit.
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
  predictor <- model_config$main_predictor
  covariates <- model_config$covariates
  model_name <- model_config$model_name
  
  required_cols <- unique(c(
    config$privacy_unit,
    outcome,
    time,
    predictor,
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
  predictor_use <- prefer_standardized(predictor, df_model)
  
  covariates_use <- unname(vapply(
    covariates,
    prefer_standardized,
    FUN.VALUE = character(1),
    data = df_model
  ))
  
  all_vars <- unique(c(
    config$privacy_unit,
    outcome_use,
    time_use,
    predictor_use,
    covariates_use
  ))
  
  df_model <- safe_model_data(df_model, all_vars)
  
  if (nrow(df_model) < 20) {
    warning("Skipping ", model_name, ": too few complete records.")
    return(NULL)
  }
  
  predictors <- c(time_use, predictor_use, covariates_use)
  
  if (isTRUE(model_config$interaction)) {
    interaction_term <- paste0(time_use, ":", predictor_use)
    
    rhs <- paste(
      c(
        time_use,
        predictor_use,
        interaction_term,
        covariates_use
      ),
      collapse = " + "
    )
  } else {
    rhs <- paste(predictors, collapse = " + ")
  }
  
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
    ridge_lambda = ssp$lambda_used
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


#' Fit a Differentially Private Logistic Regression Model (Not Implemented)
#'
#' This function intentionally stops. Validated DP logistic regression is not
#' implemented in this pipeline: the sufficient-statistic Gaussian mechanism
#' used for the longitudinal models supports linear models only. The earlier
#' prototype (Laplace noise with a `1/sqrt(n)` sensitivity approximation) was
#' removed because it did not deliver the claimed epsilon.
#'
#' This function is intended for ADNI-style progression outcomes, such as
#' progression to MCI or dementia. Each participant would contribute one record
#' to the logistic model.
#'
#' @param df A data frame containing the prepared ADNI-style analysis data.
#' @param model_config A list describing the model. Expected fields include:
#'   `model_name`, `outcome`, `main_predictor`, and `covariates`.
#' @param config A list containing global DP settings. Expected fields include:
#'   `privacy_unit` and `delta`.
#' @param epsilon Numeric scalar. Privacy budget used for this model run.
#'
#' @return This function never returns; it always calls [stop()].
#'
#' @details
#' Defense-in-depth: stopping on entry guarantees no caller can apply an
#' invalid DP mechanism, even if the pipeline-level gate in
#' `run_adni_dp_pipeline()` is bypassed.
#'
#' @export
run_dp_logistic_model <- function(df, model_config, config, epsilon) {
  stop(
    "Validated DP logistic regression is not implemented. ",
    "The sufficient-statistic Gaussian mechanism in this pipeline supports ",
    "linear models only. Remove logistic models from the config or implement ",
    "a validated DP logistic method."
  )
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
#'   \item Loads and normalizes the DP configuration; rejects configs with
#'     logistic models (validated DP logistic regression is not implemented).
#'   \item Reads and standardizes the input data.
#'   \item Applies clipping to configured continuous variables.
#'   \item Converts configured categorical variables to factors.
#'   \item Creates standardized versions of configured numeric variables.
#'   \item Runs DP longitudinal models (sufficient-statistic perturbation) for
#'     each epsilon value.
#'   \item Writes DP model results, a DP summary, a utility evaluation file
#'     (non-private, marked NOT_FOR_RELEASE), and a privacy report.
#' }
#'
#' This implementation is intended as a research prototype and demonstration of
#' participant-level DP modeling logic for ADNI-style data.
#'
#' @export
run_adni_dp_pipeline <- function(input_path, config_path, output_dir) {
  config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
  config <- normalize_config_names(config)

  logistic_models <- as_model_list(config$logistic_models)

  if (length(logistic_models) > 0) {
    stop(
      "Configured logistic models (n = ", length(logistic_models), ") found, but ",
      "validated DP logistic regression is not implemented in this pipeline. ",
      "Remove 'logistic_models' from the config to proceed. ",
      "No outputs were written."
    )
  }

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  df <- readr::read_csv(input_path, show_col_types = FALSE)
  df <- standardize_names(df)
  
  if (!config$privacy_unit %in% names(df)) {
    stop("Privacy unit column not found: ", config$privacy_unit)
  }
  
  df <- apply_clipping(df, config$clip_bounds)
  df <- prepare_categorical_vars(df, config$categorical_vars)
  df <- standardize_numeric_vars(df, config$standardize_vars)
  
  readr::write_csv(
    df,
    file.path(output_dir, "adni_prepared_dp_input.csv")
  )
  
  longitudinal_models <- as_model_list(config$longitudinal_models)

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

    # Drop skipped models (NULL) before extracting the dp/utility tibbles.
    ok_results <- Filter(Negate(is.null), long_results)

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
      "Sufficient-statistic perturbation for linear regression: participant-level",
      "add/remove DP (one privacy unit contributes at most max_visits_per_participant rows).",
      "Per model and epsilon, the design crossproduct XtX, the outcome crossproduct Xty,",
      "and the counts (n_records, n_participants) are each released via the analytic",
      "Gaussian mechanism (Balle & Wang 2018) at budget (epsilon/3, delta/3) per statistic",
      "group (sequential composition); coefficients are a ridge solve of the noised",
      "statistics (pure post-processing). Entry bounds derive from config clip bounds",
      "(exact for *_STD columns via max(|lo-m|,|hi-m|)/s).",
      "Releasable files: dp_model_results.csv, dp_model_summary.csv, privacy_report.csv.",
      "NOT for release: utility_metrics.csv (true model estimates) and",
      "adni_prepared_dp_input.csv (full prepared microdata incl. RID).",
      "Limitations: standardization constants (mean/SD) and the data-derived design",
      "schema (factor levels) are treated as public and are not noised; the epsilon",
      "releases ship together without cross-epsilon composition accounting;",
      "ridge_lambda encodes data-derived constants; validated DP logistic regression",
      "is not implemented (configs with logistic models are rejected)."
    )
  )
  
  readr::write_csv(
    privacy_report,
    file.path(output_dir, "privacy_report.csv")
  )
  
  invisible(results)
}
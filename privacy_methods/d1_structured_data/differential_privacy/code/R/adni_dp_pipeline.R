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


#' Fit a Prototype Differentially Private Longitudinal Model
#'
#' Fits a longitudinal linear regression model for ADNI-style repeated-measures
#' data and applies prototype DP-style output perturbation to the fitted model
#' coefficients.
#'
#' The scientific model is preserved, while participant-level contribution is
#' bounded before fitting. This function limits the maximum number of visits per
#' participant, fits a linear model, and then adds calibrated Laplace noise to
#' the model coefficients.
#'
#' @param df A data frame containing the prepared ADNI-style analysis data.
#' @param model_config A list describing the model. Expected fields include:
#'   `model_name`, `outcome`, `time`, `main_predictor`, `covariates`, and
#'   optionally `interaction`.
#' @param config A list containing global DP settings. Expected fields include:
#'   `privacy_unit`, `max_visits_per_participant`, and `delta`.
#' @param epsilon Numeric scalar. Privacy budget used for this model run.
#'
#' @return A tibble of model terms with original estimates, DP estimates,
#'   perturbation noise, model metadata, and privacy parameters. Returns `NULL`
#'   if required columns are missing or the model cannot be fit.
#'
#' @details
#' This implementation uses prototype output perturbation. For production or
#' publication use, replace this step with a validated DP regression method such
#' as DP-SGD, objective perturbation, or sufficient-statistic perturbation.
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
  
  # Prototype output perturbation.
  # This sensitivity approximation is used for demonstration only.
  sensitivity <- 1 / sqrt(nrow(df_model))
  
  dp_fit <- add_dp_noise_to_coefficients(
    tidy_fit = tidy_fit,
    epsilon = epsilon,
    sensitivity = sensitivity
  )
  
  dp_fit %>%
    mutate(
      model_name = model_name,
      model_type = "DP longitudinal linear regression",
      formula = paste(deparse(model_formula), collapse = " "),
      n_records = nrow(df_model),
      n_participants = dplyr::n_distinct(df_model[[config$privacy_unit]]),
      privacy_unit = config$privacy_unit,
      max_visits = config$max_visits_per_participant,
      delta = config$delta
    )
}


#' Fit a Prototype Differentially Private Logistic Regression Model
#'
#' Fits a participant-level logistic regression model and applies prototype
#' DP-style output perturbation to the model coefficients.
#'
#' This function is intended for ADNI-style progression outcomes, such as
#' progression to MCI or dementia. Each participant contributes one record to the
#' logistic model.
#'
#' @param df A data frame containing the prepared ADNI-style analysis data.
#' @param model_config A list describing the model. Expected fields include:
#'   `model_name`, `outcome`, `main_predictor`, and `covariates`.
#' @param config A list containing global DP settings. Expected fields include:
#'   `privacy_unit` and `delta`.
#' @param epsilon Numeric scalar. Privacy budget used for this model run.
#'
#' @return A tibble of model terms with original estimates, DP estimates,
#'   DP odds ratios, perturbation noise, model metadata, and privacy parameters.
#'   Returns `NULL` if required columns are missing or the model cannot be fit.
#'
#' @details
#' The current implementation adds Laplace noise to fitted coefficients as a
#' prototype output-perturbation approach. For production DP logistic regression,
#' replace this with a validated DP method such as DP-SGD, objective
#' perturbation, or another formally audited DP optimizer.
#'
#' @export
run_dp_logistic_model <- function(df, model_config, config, epsilon) {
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
  
  if (!check_required_columns(df, required_cols, model_name)) {
    return(NULL)
  }
  
  df_model <- df %>%
    group_by(.data[[config$privacy_unit]]) %>%
    slice_head(n = 1) %>%
    ungroup()
  
  predictor_use <- prefer_standardized(predictor, df_model)
  
  covariates_use <- unname(vapply(
    covariates,
    prefer_standardized,
    FUN.VALUE = character(1),
    data = df_model
  ))
  
  all_vars <- unique(c(
    config$privacy_unit,
    outcome,
    predictor_use,
    covariates_use
  ))
  
  df_model <- safe_model_data(df_model, all_vars)
  
  if (nrow(df_model) < 20) {
    warning("Skipping ", model_name, ": too few complete participants.")
    return(NULL)
  }
  
  if (length(unique(df_model[[outcome]])) < 2) {
    warning("Skipping ", model_name, ": outcome has only one class.")
    return(NULL)
  }
  
  predictors <- drop_single_level_factors(
    df = df_model,
    predictors = c(predictor_use, covariates_use)
  )
  
  if (length(predictors) == 0) {
    warning("Skipping ", model_name, ": no usable predictors.")
    return(NULL)
  }
  
  model_formula <- as.formula(
    paste(outcome, "~", paste(predictors, collapse = " + "))
  )
  
  fit <- tryCatch(
    glm(model_formula, data = df_model, family = binomial()),
    error = function(e) {
      warning("Model failed: ", model_name, " | ", e$message)
      NULL
    }
  )
  
  if (is.null(fit)) {
    return(NULL)
  }
  
  tidy_fit <- broom::tidy(fit)
  
  # Prototype output perturbation.
  # This sensitivity approximation is used for demonstration only.
  sensitivity <- 1 / sqrt(nrow(df_model))
  
  dp_fit <- add_dp_noise_to_coefficients(
    tidy_fit = tidy_fit,
    epsilon = epsilon,
    sensitivity = sensitivity
  )
  
  dp_fit %>%
    mutate(
      dp_odds_ratio = exp(dp_estimate),
      model_name = model_name,
      model_type = "DP logistic regression",
      formula = paste(deparse(model_formula), collapse = " "),
      n_records = nrow(df_model),
      n_participants = dplyr::n_distinct(df_model[[config$privacy_unit]]),
      privacy_unit = config$privacy_unit,
      max_visits = 1,
      delta = config$delta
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
#'   \item Reads and standardizes the input data.
#'   \item Loads and normalizes the DP configuration.
#'   \item Applies clipping to configured continuous variables.
#'   \item Converts configured categorical variables to factors.
#'   \item Creates standardized versions of configured numeric variables.
#'   \item Runs DP-style longitudinal and logistic models for each epsilon value.
#'   \item Writes model results, summary results, and a privacy report.
#' }
#'
#' This implementation is intended as a research prototype and demonstration of
#' participant-level DP modeling logic for ADNI-style data.
#'
#' @export
run_adni_dp_pipeline <- function(input_path, config_path, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
  config <- normalize_config_names(config)
  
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
  logistic_models <- as_model_list(config$logistic_models)
  
  all_results <- list()
  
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
    
    logistic_results <- lapply(logistic_models, function(model_config) {
      run_dp_logistic_model(
        df = df,
        model_config = model_config,
        config = config,
        epsilon = eps
      )
    })
    
    all_results[[paste0("epsilon_", eps)]] <- dplyr::bind_rows(
      long_results,
      logistic_results
    )
  }
  
  results <- dplyr::bind_rows(all_results)
  
  if (nrow(results) > 0) {
    readr::write_csv(
      results,
      file.path(output_dir, "dp_model_results.csv")
    )
    
    summary_results <- results %>%
      group_by(model_name, model_type, epsilon) %>%
      summarise(
        n_terms = n(),
        mean_abs_dp_change = mean(dp_abs_change, na.rm = TRUE),
        max_abs_dp_change = max(dp_abs_change, na.rm = TRUE),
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
      "Prototype DP output perturbation.",
      "Replace with validated DP regression for production use."
    )
  )
  
  readr::write_csv(
    privacy_report,
    file.path(output_dir, "privacy_report.csv")
  )
  
  invisible(results)
}
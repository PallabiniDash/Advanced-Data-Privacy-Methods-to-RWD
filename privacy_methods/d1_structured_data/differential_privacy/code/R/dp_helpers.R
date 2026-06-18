# dp_helpers.R

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(jsonlite)
  library(broom)
  library(stringr)
})


#' Standardize Data Frame Column Names
#'
#' Converts all column names in a data frame to uppercase. This helps make the
#' pipeline more robust when input datasets use mixed naming conventions such as
#' `RID`, `rid`, `Rid`, or `DX_bl`.
#'
#' @param df A data frame.
#'
#' @return The input data frame with uppercase column names.
#'
#' @examples
#' standardize_names(data.frame(rid = 1, mmse = 30))
#'
#' @export
standardize_names <- function(df) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  names(df) <- toupper(names(df))
  df
}


#' Normalize Configuration Variable Names
#'
#' Converts variable names inside the JSON configuration object to uppercase so
#' they match standardized input data names.
#'
#' @param config A list created from the JSON configuration file.
#'
#' @return A normalized configuration list.
#'
#' @export
normalize_config_names <- function(config) {
  if (!is.list(config)) {
    stop("`config` must be a list.")
  }
  
  if (!is.null(config$privacy_unit)) {
    config$privacy_unit <- toupper(config$privacy_unit)
  }
  
  normalize_model_df <- function(models, model_type = c("longitudinal", "logistic")) {
    model_type <- match.arg(model_type)
    
    if (is.null(models)) {
      return(list())
    }
    
    # If jsonlite simplified models into a data frame,
    # convert each row into one model list.
    if (is.data.frame(models)) {
      models <- lapply(seq_len(nrow(models)), function(i) {
        as.list(models[i, , drop = FALSE])
      })
    }
    
    # If there is only one model stored as a named list,
    # wrap it into a list of models.
    if (is.list(models) && !is.null(names(models)) && "model_name" %in% names(models)) {
      models <- list(models)
    }
    
    models <- lapply(models, function(m) {
      if (!is.list(m)) {
        return(m)
      }
      
      if (!is.null(m$model_name)) {
        m$model_name <- as.character(m$model_name)
      }
      
      if (!is.null(m$outcome)) {
        m$outcome <- toupper(as.character(m$outcome))
      }
      
      if (!is.null(m$time)) {
        m$time <- toupper(as.character(m$time))
      }
      
      if (!is.null(m$main_predictor)) {
        m$main_predictor <- toupper(as.character(m$main_predictor))
      }
      
      if (!is.null(m$covariates)) {
        m$covariates <- toupper(as.character(unlist(m$covariates)))
      }
      
      if (!is.null(m$interaction)) {
        m$interaction <- as.logical(m$interaction)
      }
      
      m
    })
    
    models
  }
  
  config$longitudinal_models <- normalize_model_df(
    config$longitudinal_models,
    model_type = "longitudinal"
  )
  
  config$logistic_models <- normalize_model_df(
    config$logistic_models,
    model_type = "logistic"
  )
  
  if (!is.null(config$clip_bounds)) {
    names(config$clip_bounds) <- toupper(names(config$clip_bounds))
  }
  
  if (!is.null(config$categorical_vars)) {
    config$categorical_vars <- toupper(as.character(unlist(config$categorical_vars)))
  }
  
  if (!is.null(config$standardize_vars)) {
    config$standardize_vars <- toupper(as.character(unlist(config$standardize_vars)))
  }
  
  if (!is.null(config$epsilons)) {
    config$epsilons <- as.numeric(unlist(config$epsilons))
  }
  
  if (!is.null(config$delta)) {
    config$delta <- as.numeric(config$delta)
  }
  
  if (!is.null(config$max_visits_per_participant)) {
    config$max_visits_per_participant <- as.integer(config$max_visits_per_participant)
  }
  
  config
}

#' Check Required Columns
#'
#' Checks whether all required columns are present in a data frame. If any column
#' is missing, the function returns `FALSE` and issues a warning identifying the
#' missing columns.
#'
#' @param df A data frame.
#' @param required_cols Character vector of required column names.
#' @param model_name Character scalar. Name of the model or processing step.
#'   Used only for warning messages.
#'
#' @return Logical scalar. `TRUE` if all required columns exist, otherwise
#'   `FALSE`.
#'
#' @export
check_required_columns <- function(df, required_cols, model_name = "model") {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  required_cols <- unique(required_cols)
  required_cols <- required_cols[!is.na(required_cols) & nzchar(required_cols)]
  
  missing_cols <- setdiff(required_cols, names(df))
  
  if (length(missing_cols) > 0) {
    warning(
      "Skipping ", model_name,
      ". Missing columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
    return(FALSE)
  }
  
  TRUE
}


#' Limit Visits per Participant
#'
#' Applies participant-level contribution bounding by limiting the maximum number
#' of records or visits contributed by each participant. This is important for
#' longitudinal ADNI-style data because one participant may contribute many rows.
#'
#' @param df A data frame.
#' @param id_col Character scalar. Participant identifier column, usually `RID`.
#' @param time_col Optional character scalar. Time or visit-order column used to
#'   order visits before keeping the first `max_visits`.
#' @param max_visits Integer. Maximum number of visits allowed per participant.
#'
#' @return A data frame with at most `max_visits` records per participant.
#'
#' @details
#' This function supports participant-level differential privacy by limiting how
#' much one participant can influence the downstream model.
#'
#' @export
limit_visits <- function(df, id_col, time_col = NULL, max_visits = 6) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  if (!id_col %in% names(df)) {
    stop("Privacy unit column not found: ", id_col)
  }
  
  if (is.null(max_visits) || is.na(max_visits) || max_visits < 1) {
    stop("`max_visits` must be a positive integer.")
  }
  
  max_visits <- as.integer(max_visits)
  
  if (!is.null(time_col) && time_col %in% names(df)) {
    df <- df %>%
      arrange(.data[[id_col]], .data[[time_col]])
  }
  
  df %>%
    group_by(.data[[id_col]]) %>%
    slice_head(n = max_visits) %>%
    ungroup()
}


#' Clip Numeric Values to a Fixed Range
#'
#' Converts a vector to numeric and clips values to the supplied lower and upper
#' bounds.
#'
#' @param x A vector to be converted to numeric and clipped.
#' @param lower Numeric scalar. Lower clipping bound.
#' @param upper Numeric scalar. Upper clipping bound.
#'
#' @return A numeric vector clipped to `[lower, upper]`.
#'
#' @details
#' Clipping is required for differential privacy because it bounds sensitivity.
#'
#' @export
clip_value <- function(x, lower, upper) {
  if (is.na(lower) || is.na(upper)) {
    stop("Clipping bounds cannot be NA.")
  }
  
  if (lower > upper) {
    stop("`lower` cannot be greater than `upper`.")
  }
  
  x <- suppressWarnings(as.numeric(x))
  pmin(pmax(x, lower), upper)
}


#' Apply Clipping Rules to a Data Frame
#'
#' Applies variable-specific clipping rules defined in the configuration file.
#'
#' @param df A data frame.
#' @param clip_bounds A named list where each name is a variable and each value
#'   contains two numbers: lower and upper bounds.
#'
#' @return A data frame with configured variables clipped.
#'
#' @examples
#' df <- data.frame(AGE = c(20, 50, 120))
#' apply_clipping(df, list(AGE = c(40, 100)))
#'
#' @export
apply_clipping <- function(df, clip_bounds) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  if (is.null(clip_bounds) || length(clip_bounds) == 0) {
    return(df)
  }
  
  for (v in names(clip_bounds)) {
    if (v %in% names(df)) {
      bounds <- unlist(clip_bounds[[v]], use.names = FALSE)
      
      if (length(bounds) != 2) {
        warning("Skipping clipping for ", v, ": bounds must have length 2.", call. = FALSE)
        next
      }
      
      df[[v]] <- clip_value(
        x = df[[v]],
        lower = as.numeric(bounds[1]),
        upper = as.numeric(bounds[2])
      )
    }
  }
  
  df
}

#' Standardize Numeric Variables
#'
#' Creates standardized versions of selected numeric variables using mean zero
#' and standard deviation one. New columns are created using the suffix `_STD`.
#'
#' @param df A data frame.
#' @param vars Character vector of variable names to standardize.
#'
#' @return A data frame with additional standardized columns.
#'
#' @details
#' Standardization is applied after clipping. This stabilizes model fitting and
#' makes coefficients easier to compare across variables.
#'
#' @export
standardize_numeric_vars <- function(df, vars) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  if (is.null(vars) || length(vars) == 0) {
    return(df)
  }
  
  for (v in vars) {
    if (v %in% names(df)) {
      x <- suppressWarnings(as.numeric(df[[v]]))
      s <- stats::sd(x, na.rm = TRUE)
      m <- mean(x, na.rm = TRUE)
      
      if (!is.na(s) && s > 0) {
        df[[paste0(v, "_STD")]] <- (x - m) / s
      } else {
        df[[paste0(v, "_STD")]] <- x
      }
    }
  }
  
  df
}


#' Prepare Categorical Variables
#'
#' Converts selected variables to factors and drops unused factor levels.
#'
#' @param df A data frame.
#' @param vars Character vector of categorical variable names.
#'
#' @return A data frame with selected columns converted to factors.
#'
#' @export
prepare_categorical_vars <- function(df, vars) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  if (is.null(vars) || length(vars) == 0) {
    return(df)
  }
  
  for (v in vars) {
    if (v %in% names(df)) {
      df[[v]] <- as.factor(df[[v]])
      df[[v]] <- droplevels(df[[v]])
    }
  }
  
  df
}


#' Generate Random Laplace Noise
#'
#' Generates random noise from a Laplace distribution using inverse transform
#' sampling.
#'
#' @param n Integer. Number of random values to generate.
#' @param mu Numeric scalar. Location parameter.
#' @param b Numeric scalar. Scale parameter. Must be positive.
#'
#' @return A numeric vector of Laplace-distributed random values.
#'
#' @details
#' In the Laplace mechanism, the scale is usually sensitivity divided by epsilon.
#'
#' @export
rlaplace <- function(n, mu = 0, b = 1) {
  if (n < 1) {
    stop("`n` must be at least 1.")
  }
  
  if (is.na(b) || b <= 0) {
    stop("Laplace scale `b` must be positive.")
  }
  
  u <- stats::runif(n, min = -0.5, max = 0.5)
  mu - b * sign(u) * log(1 - 2 * abs(u))
}


#' Add Prototype DP Noise to Model Coefficients
#'
#' Adds Laplace noise to model coefficient estimates using a supplied epsilon and
#' sensitivity value.
#'
#' @param tidy_fit A tidy model output, usually from `broom::tidy()`, containing
#'   an `estimate` column.
#' @param epsilon Numeric scalar. Privacy budget.
#' @param sensitivity Numeric scalar. Sensitivity approximation.
#'
#' @return A tibble with additional columns:
#'   `epsilon`, `noise`, `dp_estimate`, and `dp_abs_change`.
#'
#' @details
#' This is a prototype output-perturbation approach. For production use, replace
#' it with a validated DP regression method such as DP-SGD, objective
#' perturbation, or sufficient-statistic perturbation.
#'
#' @export
add_dp_noise_to_coefficients <- function(tidy_fit, epsilon, sensitivity = 1) {
  if (!"estimate" %in% names(tidy_fit)) {
    stop("`tidy_fit` must contain an `estimate` column.")
  }
  
  if (is.na(epsilon) || epsilon <= 0) {
    stop("`epsilon` must be positive.")
  }
  
  if (is.na(sensitivity) || sensitivity <= 0) {
    stop("`sensitivity` must be positive.")
  }
  
  scale <- sensitivity / epsilon
  
  tidy_fit %>%
    mutate(
      epsilon = epsilon,
      noise = rlaplace(n(), 0, scale),
      dp_estimate = estimate + noise,
      dp_abs_change = abs(dp_estimate - estimate)
    )
}

#' Prepare Complete-Case Model Data
#'
#' Selects variables needed for a model and removes rows with missing values.
#'
#' @param df A data frame.
#' @param vars Character vector of variables required for the model.
#'
#' @return A complete-case data frame containing the requested variables that
#'   exist in the input data.
#'
#' @export
safe_model_data <- function(df, vars) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  vars <- unique(vars)
  vars <- vars[!is.na(vars) & nzchar(vars)]
  
  missing_vars <- setdiff(vars, names(df))
  
  if (length(missing_vars) > 0) {
    warning(
      "The following variables were not found and will be ignored: ",
      paste(missing_vars, collapse = ", "),
      call. = FALSE
    )
  }
  
  existing_vars <- intersect(vars, names(df))
  
  if (length(existing_vars) == 0) {
    return(df[0, , drop = FALSE])
  }
  
  df %>%
    select(all_of(existing_vars)) %>%
    filter(complete.cases(.))
}

#' Drop Predictors with No Variation
#'
#' Removes predictors that cannot be used in a model because they have no
#' variation. For factors, this means fewer than two levels. For numeric or
#' character variables, this means fewer than two unique non-missing values.
#'
#' @param df A data frame.
#' @param predictors Character vector of candidate predictor names.
#'
#' @return Character vector of usable predictor names.
#'
#' @details
#' This prevents common model errors such as:
#' `contrasts can be applied only to factors with 2 or more levels`.
#'
#' @export
drop_single_level_factors <- function(df, predictors) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }
  
  keep <- character(0)
  
  for (v in predictors) {
    if (!v %in% names(df)) {
      next
    }
    
    if (is.factor(df[[v]])) {
      n_levels <- nlevels(droplevels(df[[v]]))
      
      if (n_levels >= 2) {
        keep <- c(keep, v)
      } else {
        message("Dropping factor with one level: ", v)
      }
    } else {
      n_unique <- length(unique(df[[v]][!is.na(df[[v]])]))
      
      if (n_unique >= 2) {
        keep <- c(keep, v)
      } else {
        message("Dropping variable with no variation: ", v)
      }
    }
  }
  
  keep
}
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


#' Normalize a Config Section of Specification Lists
#'
#' Converts a config section (derived variables, progression outcomes) into a
#' consistent list of spec lists, mirroring how model lists are normalized.
#' Handles the shapes jsonlite can produce: a list of named lists, a single
#' named list, or a data frame of rows.
#'
#' @param specs A config section (possibly `NULL`).
#' @param key Character scalar. Field identifying a spec (e.g. `"name"`).
#'
#' @return A list of spec lists.
#'
#' @keywords internal
as_spec_list <- function(specs, key = "name") {
  if (is.null(specs)) {
    return(list())
  }

  if (is.data.frame(specs)) {
    return(lapply(seq_len(nrow(specs)), function(i) {
      as.list(specs[i, , drop = FALSE])
    }))
  }

  if (is.list(specs) && !is.null(names(specs)) && key %in% names(specs)) {
    return(list(specs))
  }

  if (is.list(specs)) {
    return(specs)
  }

  list()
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
  
  # Normalize interaction specs: each spec is a pair of variable names. Accepts
  # the shapes jsonlite can produce: a list of pairs, a matrix/data frame whose
  # rows are pairs, a data-frame CELL wrapping a matrix of pairs, or a bare
  # length-2 vector for a single pair.
  normalize_interactions <- function(x) {
    if (is.null(x)) {
      return(NULL)
    }

    if (is.data.frame(x) || is.matrix(x)) {
      x <- lapply(seq_len(nrow(x)), function(i) {
        as.character(unlist(x[i, , drop = TRUE]))
      })
    }

    if (is.character(x) && length(x) == 2) {
      x <- list(x)
    }

    pairs <- unlist(
      lapply(x, function(el) {
        if (is.matrix(el) || is.data.frame(el)) {
          lapply(seq_len(nrow(el)), function(i) {
            toupper(as.character(unlist(el[i, , drop = TRUE])))
          })
        } else if (is.list(el)) {
          lapply(el, function(p) toupper(as.character(unlist(p))))
        } else {
          list(toupper(as.character(unlist(el))))
        }
      }),
      recursive = FALSE
    )

    # Data-frame columns hold NA for models without interactions: drop those
    # and any malformed pairs.
    Filter(function(pair) length(pair) >= 2 && !any(is.na(pair[1:2])), pairs)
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
      
      # Data-frame rows carry NA for fields a model does not use: normalize to
      # NULL so downstream code never sees an NA variable name.
      if (!is.null(m$main_predictor) && !is.na(m$main_predictor)) {
        m$main_predictor <- toupper(as.character(m$main_predictor))
      } else {
        m$main_predictor <- NULL
      }
      
      if (!is.null(m$covariates)) {
        v <- toupper(as.character(unlist(m$covariates)))
        m$covariates <- v[!is.na(v) & nzchar(v)]
      }
      
      if (!is.null(m$main_predictors)) {
        v <- toupper(as.character(unlist(m$main_predictors)))
        m$main_predictors <- v[!is.na(v) & nzchar(v)]
      }

      m$interactions <- normalize_interactions(m$interactions)

      # Backward compatibility: the retired `interaction: true` boolean is
      # equivalent to a single time x main_predictor pair.
      if (isTRUE(m$interaction) && is.null(m$interactions) &&
          !is.null(m$time) && !is.null(m$main_predictor)) {
        m$interactions <- list(c(m$time, m$main_predictor))
      }
      m$interaction <- NULL

      if (!is.null(m$ridge_lambda)) {
        m$ridge_lambda <- as.numeric(m$ridge_lambda)
      }

      if (!is.null(m$n_floor)) {
        m$n_floor <- as.numeric(m$n_floor)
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

  # Variable NAMES inside derived-var specs are uppercased; the `type` keyword
  # is lowercased. Source columns may be missing from some inputs, so no
  # existence checks happen here (apply_derived_vars stops on missing).
  if (!is.null(config$derived_vars)) {
    config$derived_vars <- as_spec_list(config$derived_vars, key = "name")

    config$derived_vars <- lapply(config$derived_vars, function(spec) {
      if (!is.list(spec)) {
        return(spec)
      }

      for (f in c("name", "numerator", "denominator", "flag", "severity")) {
        if (!is.null(spec[[f]])) {
          spec[[f]] <- toupper(as.character(spec[[f]]))
        }
      }

      if (!is.null(spec$items)) {
        spec$items <- toupper(as.character(unlist(spec$items)))
      }

      if (!is.null(spec$type)) {
        spec$type <- tolower(as.character(spec$type))
      }

      spec
    })
  }

  if (!is.null(config$progression_outcomes)) {
    config$progression_outcomes <- as_spec_list(
      config$progression_outcomes,
      key = "name"
    )

    config$progression_outcomes <- lapply(config$progression_outcomes, function(spec) {
      if (!is.list(spec)) {
        return(spec)
      }

      if (!is.null(spec$name)) {
        spec$name <- toupper(as.character(spec$name))
      }

      for (f in c("baseline_col", "visit_col", "order_col")) {
        if (!is.null(spec[[f]])) {
          spec[[f]] <- toupper(as.character(spec[[f]]))
        }
      }

      # baseline_dx_bl / event_dx hold VALUES (e.g. "Dementia"), never variable
      # names: the ADNI coding is mixed case, so they must not be uppercased.
      spec
    })
  }

  if (!is.null(config$logistic_defaults)) {
    if (!is.null(config$logistic_defaults$ridge_lambda)) {
      config$logistic_defaults$ridge_lambda <- as.numeric(
        config$logistic_defaults$ridge_lambda
      )
    }

    if (!is.null(config$logistic_defaults$n_floor)) {
      config$logistic_defaults$n_floor <- as.numeric(
        config$logistic_defaults$n_floor
      )
    }
  }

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


#' Apply Derived-Variable Specifications
#'
#' Creates new variables in trusted (non-private) pre-processing, BEFORE
#' clipping and standardization, so downstream DP models can treat them like
#' any other bounded variable.
#'
#' Supported spec types:
#' \itemize{
#'   \item `ratio`: `numerator / denominator` (NA when either input is NA or
#'     the denominator is <= 0), e.g. MRI region / intracranial volume.
#'   \item `severity_fill`: severity when the sanitized symptom flag is 1, 0
#'     otherwise, e.g. NPIKSEV filled at visits without the symptom where the
#'     severity is structurally missing.
#'   \item `cluster_sum`: sum of sanitized (0/1) binary symptom items; NA when
#'     any item is missing (ADNI codes missing binary items as -1).
#' }
#'
#' @param df A data frame with uppercase column names.
#' @param derived_config List of spec lists from the config `derived_vars`
#'   section (possibly `NULL`).
#'
#' @return The data frame with derived columns appended.
#'
#' @details
#' Source items are sanitized as `-1 -> NA` and clipped to [0, 1] before
#' flagging or summing. Missing source columns are a hard error: a silently
#' missing derived variable would produce confusing downstream model skips.
#'
#' @export
apply_derived_vars <- function(df, derived_config) {
  if (!is.data.frame(df)) {
    stop("`df` must be a data frame.")
  }

  if (is.null(derived_config) || length(derived_config) == 0) {
    return(df)
  }

  for (spec in derived_config) {
    if (!is.list(spec) || is.null(spec$name) || is.null(spec$type)) {
      stop("Malformed derived variable spec: ", toString(spec))
    }

    type <- tolower(as.character(spec$type))
    name <- toupper(as.character(spec$name))

    if (name %in% names(df)) {
      stop("Derived variable already exists in data: ", name)
    }

    if (type == "ratio") {
      num <- required_derived_col(df, spec$numerator, name)
      den <- required_derived_col(df, spec$denominator, name)

      x_num <- suppressWarnings(as.numeric(df[[num]]))
      x_den <- suppressWarnings(as.numeric(df[[den]]))

      df[[name]] <- ifelse(
        is.na(x_num) | is.na(x_den) | x_den <= 0,
        NA_real_,
        x_num / x_den
      )
    } else if (type == "severity_fill") {
      flag <- required_derived_col(df, spec$flag, name)
      severity <- required_derived_col(df, spec$severity, name)

      x_flag <- sanitize_binary_item(df[[flag]])
      x_sev <- suppressWarnings(as.numeric(df[[severity]]))

      # NA when the flag itself is missing; 0 when the symptom is absent
      # (the severity column is structurally NA there).
      df[[name]] <- ifelse(x_flag == 1, x_sev, 0)
    } else if (type == "cluster_sum") {
      items <- toupper(as.character(unlist(spec$items)))

      item_cols <- lapply(items, function(it) {
        sanitize_binary_item(df[[required_derived_col(df, it, name)]])
      })

      # rowSums with na.rm = FALSE: any missing item -> missing cluster.
      df[[name]] <- rowSums(do.call(cbind, item_cols))
    } else {
      stop("Unknown derived variable type '", type, "' for ", name)
    }
  }

  df
}

required_derived_col <- function(df, col, name) {
  col <- toupper(as.character(col))

  if (!col %in% names(df)) {
    stop("Derived variable ", name, " requires missing source column: ", col)
  }

  col
}

# ADNI binary symptom items: -1 codes missing; values outside [0, 1] are
# clipped onto the {0, 1} presence coding.
sanitize_binary_item <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[x == -1] <- NA
  pmin(pmax(x, 0), 1)
}


#' Derive Per-Participant Progression Outcomes
#'
#' Builds one-row-per-participant analysis frames for DP logistic regression
#' from visit-level diagnosis data. Runs in trusted pre-processing AFTER
#' clipping/standardization, so first-visit rows carry the `*_STD` columns.
#'
#' For each configured progression outcome:
#' \itemize{
#'   \item Stratum: participants whose baseline diagnosis (`baseline_col`,
#'     default `ADNI_DX_BL`) is in `baseline_dx_bl` (case-insensitive).
#'   \item Event: any visit (including the first) with diagnosis
#'     (`visit_col`, default `ADNI_DX`) in `event_dx`. Every visit-level row is
#'     post-baseline by construction, so first-visit events count.
#'   \item Exclusion: participants with no non-missing visit diagnosis at all.
#'   \item Frame: the first visit row (ordered by `order_col`, default
#'     `ADNI_MONTH`) per included participant, plus the 0/1 outcome column.
#' }
#'
#' @param df The prepared data frame (post-clip, post-standardize).
#' @param config Normalized config with `progression_outcomes` and
#'   `privacy_unit`.
#'
#' @return Named list of one-row-per-participant data frames (name = outcome
#'   name). Empty list when no progression outcomes are configured.
#'
#' @details
#' Single-visit participants are kept with event = 0; their counts are reported
#' via `message()` (never released). Stratum-specific logistic models must omit
#' the baseline diagnosis from their covariates: within a stratum it is
#' constant or collinear with the stratum definition.
#'
#' @export
derive_progression_outcomes <- function(df, config) {
  specs <- as_spec_list(config$progression_outcomes, key = "name")

  if (length(specs) == 0) {
    return(list())
  }

  id_col <- config$privacy_unit

  out <- list()

  for (spec in specs) {
    if (!is.list(spec) || is.null(spec$name)) {
      stop("Malformed progression outcome spec: ", toString(spec))
    }

    name <- toupper(as.character(spec$name))
    baseline_col <- if (!is.null(spec$baseline_col)) spec$baseline_col else "ADNI_DX_BL"
    visit_col <- if (!is.null(spec$visit_col)) spec$visit_col else "ADNI_DX"
    order_col <- if (!is.null(spec$order_col)) spec$order_col else "ADNI_MONTH"
    baseline_dx_bl <- as.character(unlist(spec$baseline_dx_bl))
    event_dx <- as.character(unlist(spec$event_dx))

    required_cols <- c(id_col, baseline_col, visit_col, order_col)
    missing_cols <- setdiff(required_cols, names(df))

    if (length(missing_cols) > 0) {
      stop(
        "Progression outcome ", name, " requires missing columns: ",
        paste(missing_cols, collapse = ", ")
      )
    }

    per_rid <- df %>%
      dplyr::arrange(.data[[id_col]], .data[[order_col]]) %>%
      dplyr::group_by(.data[[id_col]]) %>%
      dplyr::summarise(
        baseline_dx = dplyr::first(as.character(.data[[baseline_col]])),
        has_any_dx = any(!is.na(.data[[visit_col]])),
        event = any(
          toupper(as.character(.data[[visit_col]])) %in% toupper(event_dx),
          na.rm = TRUE
        ),
        n_visits = dplyr::n(),
        .groups = "drop"
      ) %>%
      dplyr::mutate(
        in_stratum = toupper(baseline_dx) %in% toupper(baseline_dx_bl)
      )

    excluded_no_dx <- per_rid %>%
      dplyr::filter(.data$in_stratum, !.data$has_any_dx) %>%
      nrow()

    included <- per_rid %>%
      dplyr::filter(.data$in_stratum, .data$has_any_dx)

    n_events <- sum(included$event)
    n_single_visit <- sum(included$n_visits == 1)

    message(
      "Progression outcome ", name, ": ", nrow(included),
      " participants included, ", n_events, " events (",
      round(100 * n_events / max(nrow(included), 1)), "%), ",
      excluded_no_dx, " excluded (no visit diagnosis), ",
      n_single_visit, " single-visit (event = 0 by construction)."
    )

    event_map <- included %>%
      dplyr::select(dplyr::all_of(id_col), .dp_event_flag = "event")

    out[[name]] <- df %>%
      dplyr::arrange(.data[[id_col]], .data[[order_col]]) %>%
      dplyr::group_by(.data[[id_col]]) %>%
      dplyr::slice_head(n = 1) %>%
      dplyr::ungroup() %>%
      dplyr::inner_join(event_map, by = id_col) %>%
      dplyr::mutate("{name}" := as.integer(.data$.dp_event_flag)) %>%
      dplyr::select(-".dp_event_flag")
  }

  out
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


#' Add Prototype DP Noise to Model Coefficients (Deprecated)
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
#' DEPRECATED: the `1/sqrt(n)` sensitivity approximation this helper was used
#' with is not a valid DP bound, so outputs produced through it do not deliver
#' the claimed epsilon. Retained for reference only; do not use in new code.
#' The pipeline now uses `ssp_gaussian_lm()` (sufficient-statistic perturbation
#' with the analytic Gaussian mechanism).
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


#' Analytic Gaussian Mechanism Calibration (Balle & Wang 2018)
#'
#' Returns the smallest noise standard deviation `sigma` such that the Gaussian
#' mechanism with the given sensitivity is `(epsilon, delta)`-differentially
#' private. This is the smallest `sigma` for which `r = sensitivity / sigma`
#' satisfies
#' `pnorm(r/2 - epsilon/r) + exp(epsilon) * pnorm(-r/2 - epsilon/r) <= delta`.
#'
#' Valid for all `epsilon > 0`. The classic rule
#' `sensitivity * sqrt(2 * log(1.25 / delta)) / epsilon` is provable only for
#' `epsilon <= 1`; this pipeline releases epsilon up to 8, where the classic
#' rule demonstrably fails (at epsilon = 8, delta = 1e-6 it delivers roughly
#' delta = 6e-6).
#'
#' Pure base R: bisection on log(sigma).
#'
#' @param epsilon Numeric scalar > 0. Privacy budget.
#' @param delta Numeric scalar in (0, 1). Privacy failure probability.
#' @param sensitivity Numeric scalar > 0. The mechanism's sensitivity; the
#'   answer scales linearly with it.
#'
#' @return Numeric scalar sigma > 0 satisfying the analytic Gaussian condition.
#'
#' @export
gaussian_sigma <- function(epsilon, delta, sensitivity = 1) {
  if (length(epsilon) != 1 || is.na(epsilon) || epsilon <= 0) {
    stop("`epsilon` must be a single positive number.")
  }

  if (length(delta) != 1 || is.na(delta) || delta <= 0 || delta >= 1) {
    stop("`delta` must be a single number in (0, 1).")
  }

  if (length(sensitivity) != 1 || is.na(sensitivity) || sensitivity <= 0) {
    stop("`sensitivity` must be a single positive number.")
  }

  phi <- stats::pnorm

  # Privacy-loss condition: excess over delta, monotone decreasing in sigma
  # for sigma >= sensitivity / sqrt(2 * epsilon).
  excess <- function(sig) {
    r <- sensitivity / sig
    phi(r / 2 - epsilon / r) + exp(epsilon) * phi(-r / 2 - epsilon / r) - delta
  }

  # Bracket: the floor is where the condition can start to hold; the classic
  # scale is the initial ceiling (expanded if still infeasible).
  lo <- sensitivity / sqrt(2 * epsilon) * (1 + 1e-12)
  hi <- sensitivity * sqrt(2 * log(1.25 / delta)) / epsilon
  if (hi <= lo) {
    hi <- 2 * lo
  }

  n_expand <- 0L
  while (excess(hi) > 0 && n_expand < 200L) {
    hi <- hi * 2
    n_expand <- n_expand + 1L
  }
  if (excess(hi) > 0) {
    stop("Failed to bracket a valid sigma for epsilon = ", epsilon,
         ", delta = ", delta, ".")
  }

  n_shrink <- 0L
  while (excess(lo) <= 0 && n_shrink < 400L) {
    lo <- lo / 2
    n_shrink <- n_shrink + 1L
  }

  # Bisection on log(sigma).
  for (i in seq_len(200L)) {
    mid <- sqrt(lo * hi)
    if (excess(mid) > 0) {
      lo <- mid
    } else {
      hi <- mid
    }
  }

  # Return the upper bracket: the condition is guaranteed to hold there
  # (the geometric mean can violate it by a tiny margin).
  hi
}


#' Ridge-Regularized Logistic ERM Solver
#'
#' Computes the minimizer of the strongly convex objective
#' `J(beta) = (1/n) * sum_i ell_i(beta) + (lambda/2) * ||beta||^2`
#' (logistic log-loss `ell_i`) via ridge-penalized IRLS (Newton iterations on
#' the full system). Deterministic - no random numbers - as required for
#' output perturbation, which needs the exact minimizer.
#'
#' @param X Design matrix (n x p) from `model.matrix`; no NAs. All columns are
#'   penalized, including the intercept, matching the sensitivity derivation.
#' @param y Numeric 0/1 outcome vector of length n.
#' @param lambda Numeric scalar > 0. Ridge penalty (public, chosen a priori).
#' @param max_iter Integer. Iteration cap.
#' @param tol Numeric scalar. Convergence tolerance on the max absolute step.
#'
#' @return Numeric vector of length p (names = `colnames(X)`): the penalized
#'   minimizer.
#'
#' @details
#' Linear-predictor overflow is guarded by clipping to +/-30; the IRLS weights
#' are floored at 1e-10.
#'
#' @export
ridge_logistic_erm <- function(X, y, lambda, max_iter = 200L, tol = 1e-12) {
  X <- as.matrix(X)
  p <- ncol(X)
  n <- nrow(X)

  y <- as.numeric(y)
  lambda <- as.numeric(lambda)

  if (is.na(lambda) || lambda <= 0) {
    stop("`lambda` must be positive.")
  }

  beta <- rep(0, p)
  names(beta) <- colnames(X)

  pen <- n * lambda * diag(p)

  step <- rep(Inf, p)

  for (iter in seq_len(max_iter)) {
    linpred <- pmin(pmax(as.vector(X %*% beta), -30), 30)
    prob <- as.vector(stats::plogis(linpred))
    weights <- pmax(prob * (1 - prob), 1e-10)

    hessian <- crossprod(X, X * weights) + pen
    gradient <- as.vector(crossprod(X, y - prob)) - n * lambda * beta

    step <- as.vector(tryCatch(
      solve(hessian, gradient),
      error = function(e) {
        stop("Ridge logistic IRLS failed: ", e$message)
      }
    ))

    beta <- beta + step

    if (max(abs(step)) < tol) {
      break
    }
  }

  if (max(abs(step)) >= tol) {
    warning(
      "Ridge logistic IRLS did not converge in ", max_iter, " iterations ",
      "(max |step| = ", signif(max(abs(step)), 3), ")."
    )
  }

  beta
}


#' DP Logistic Regression via Output Perturbation
#'
#' Releases logistic regression coefficients under participant-level
#' add/remove differential privacy using output perturbation on a strongly
#' convex regularized objective (Chaudhuri, Monteleoni & Sarwate 2011).
#'
#' Mechanism:
#' \enumerate{
#'   \item Fit `beta_hat = argmin (1/n) sum_i ell_i(beta) + (lambda/2)||beta||^2`
#'     internally (never released) via [ridge_logistic_erm()].
#'   \item Per-example gradients are bounded by `G = max ||x_i||_2 <=
#'     sqrt(sum_j B_j^2)` where `B_j` are the design entry bounds, so the
#'     minimizer's L2 sensitivity is `Delta = 2G / (lambda * n_pub)`. `n_pub`
#'     is a PUBLIC floor with `n_pub <= n - 1`, which keeps Delta conservative
#'     for every neighbor pair and keeps sigma a pure function of public
#'     constants (no DP count is consumed for calibration).
#'   \item Release `beta_dp = beta_hat + N(0, sigma^2 I_p)` with
#'     `sigma = gaussian_sigma(epsilon, delta, Delta)`.
#' }
#'
#' This is ONE vector query with L2 sensitivity Delta released with isotropic
#' Gaussian noise: no `sqrt(p)` factor applies. Contrast the group release
#' inside [ssp_gaussian_lm()], where per-coordinate sensitivities are
#' heterogeneous and the `sqrt(m)` factor is required.
#'
#' @param X Design matrix (n x p) from `model.matrix`; no NAs.
#' @param y Numeric 0/1 outcome vector.
#' @param lambda Numeric scalar > 0. Public ridge penalty.
#' @param n_pub Numeric scalar. Public participant-count floor used in the
#'   sensitivity denominator; must satisfy `n_pub <= n - 1` (checked by the
#'   caller).
#' @param bounds_x Named numeric vector from [entry_bounds()].
#' @param epsilon,delta Numeric scalars. Privacy budget for this release.
#'
#' @return List: `dp_coef` (named), `beta_hat` (named, internal-only),
#'   `sigma` (per-coefficient noise SD, identical across coordinates),
#'   `sensitivity`, `G`, `p`, `n_pub`.
#'
#' @details
#' The released coefficients estimate the PENALIZED minimizer: the
#' `(lambda/2)||beta||^2` term shrinks them toward zero. This bias is a
#' documented trade-off of output perturbation and is not covered by the
#' mechanism-noise CI. RNG draw order: a single `rnorm(p, 0, sigma)` call.
#'
#' @export
dp_logistic_output_perturbation <- function(X, y, lambda, n_pub, bounds_x,
                                            epsilon, delta) {
  X <- as.matrix(X)
  p <- ncol(X)

  G <- sqrt(sum(as.numeric(bounds_x)^2))
  sensitivity <- 2 * G / (as.numeric(lambda) * as.numeric(n_pub))

  sigma <- gaussian_sigma(
    epsilon = epsilon,
    delta = delta,
    sensitivity = sensitivity
  )

  beta_hat <- ridge_logistic_erm(X = X, y = y, lambda = lambda)

  dp_coef <- beta_hat + stats::rnorm(p, mean = 0, sd = sigma)

  list(
    dp_coef = dp_coef,
    beta_hat = beta_hat,
    sigma = sigma,
    sensitivity = sensitivity,
    G = G,
    p = p,
    n_pub = n_pub
  )
}


#' Exact Entry Bound for One Model Variable
#'
#' Computes an exact upper bound `B` with `|value| <= B` for every row of a
#' model variable, as required for participant-level sensitivity bounds.
#'
#' @param var Character scalar. Column name as it appears in the model
#'   (possibly with a `_STD` suffix).
#' @param data The FULL prepared data frame (post-clip, post-standardize),
#'   NOT the visit-limited or complete-case subset: standardization constants
#'   were computed on the full frame and must be reproduced exactly.
#' @param clip_bounds Named list from the configuration file (uppercase names).
#'
#' @return Numeric scalar `B`.
#'
#' @details Rules, in order: (1) factor or character column -> 1 (0/1 dummies
#'   under `contr.treatment`); (2) `_STD` suffix -> `max(|lo - m|, |hi - m|) / s`
#'   where `m`, `s` are recomputed from the full frame (exact because the raw
#'   column is clipped to `[lo, hi]` before standardizing; falls back to the
#'   raw bound when `s <= 0`, matching `standardize_numeric_vars`' copy-through);
#'   (3) raw numeric -> `max(|lo|, |hi|)`. Stops with a clear error for
#'   variables lacking clip bounds: a silently unbounded variable would break
#'   the privacy claim.
#'
#' @export
variable_bound <- function(var, data, clip_bounds) {
  if (!var %in% names(data)) {
    stop("Variable not found in data: ", var)
  }

  if (is.factor(data[[var]]) || is.character(data[[var]])) {
    return(1)
  }

  raw <- sub("_STD$", "", var)
  bounds <- clip_bounds[[raw]]

  if (is.null(bounds)) {
    stop(
      "No clip bound available for ", var, " (raw: ", raw, "). ",
      "Cannot bound sensitivity for differential privacy. ",
      "Add it to clip_bounds in the config."
    )
  }

  b <- unlist(bounds, use.names = FALSE)
  lo <- as.numeric(b[1])
  hi <- as.numeric(b[2])

  if (is.na(lo) || is.na(hi) || length(b) != 2) {
    stop("Invalid clip bounds for ", raw, ": expected two numbers.")
  }

  if (grepl("_STD$", var)) {
    x <- suppressWarnings(as.numeric(data[[raw]]))
    s <- stats::sd(x, na.rm = TRUE)
    m <- mean(x, na.rm = TRUE)

    if (!is.na(s) && s > 0) {
      return(max(abs(lo - m), abs(hi - m)) / s)
    }
  }

  max(abs(lo), abs(hi))
}


#' Entry Bounds for All Design Matrix Columns
#'
#' Computes exact per-column entry bounds for a design matrix by mapping each
#' design column to its formula term and multiplying the involved variables'
#' bounds.
#'
#' @param formula The model formula actually fit.
#' @param design Design matrix from `model.matrix(formula, data)`; only
#'   `attr(design, "assign")` and `colnames` are used.
#' @param data Full prepared data frame (passed through to
#'   [variable_bound()]).
#' @param clip_bounds Config clip bounds.
#'
#' @return Named numeric vector with one entry per column of `design`
#'   (names = `colnames(design)`). Intercept term = 1; interaction term =
#'   product of involved variable bounds; every design column expanded from a
#'   term (e.g. factor dummies) inherits the term bound.
#'
#' @details Uses `attr(terms(formula), "factors")` and
#'   `attr(design, "assign")` for the term-to-column mapping; column names are
#'   never parsed.
#'
#' @export
entry_bounds <- function(formula, design, data, clip_bounds) {
  fct <- attr(stats::terms(formula), "factors")
  assign_idx <- attr(design, "assign")

  if (is.null(fct) || is.null(assign_idx)) {
    stop("`formula`/`design` must come from stats::terms()/model.matrix().")
  }

  # Variables involved in each term (element 1 = intercept, involved in none).
  term_vars <- c(
    list(character(0)),
    lapply(seq_len(ncol(fct)), function(j) {
      rownames(fct)[fct[, j, drop = TRUE] != 0]
    })
  )

  term_bound <- vapply(
    term_vars,
    function(vs) {
      if (length(vs) == 0) {
        1
      } else {
        prod(vapply(
          vs,
          variable_bound,
          FUN.VALUE = numeric(1),
          data = data,
          clip_bounds = clip_bounds
        ))
      }
    },
    FUN.VALUE = numeric(1)
  )

  setNames(unname(term_bound[assign_idx + 1]), colnames(design))
}


#' Mechanism-Noise Covariance for the SSP Linear Release
#'
#' First-order propagation of the injected Gaussian noise on `X'X` and `X'y`
#' through the ridge solve `beta_dp = M^-1 b_noisy` with
#' `M = A_noisy + lambda * I`:
#'
#' `Var(beta_dp) ~= M^-1 [ diag(sigma_b^2) + Var(N_A v) ] M^-T`
#'
#' with a feasible plug-in `v` (usually `dp_coef`). Because the symmetric
#' `X'X` noise draws one value per unordered pair, `Var(N_A v)` has the closed
#' form `diag_i = sum_j s_ij^2 v_j^2` and off-diagonal `s_ik^2 v_i v_k`.
#'
#' @param M The solved system matrix `A_noisy + lambda * I` (p x p).
#' @param sigma_xtx p x p matrix of per-entry noise SDs on `X'X`.
#' @param sigma_b Numeric vector of per-entry noise SDs on `X'y`.
#' @param beta Numeric vector (the plug-in `v`, usually `dp_coef`).
#'
#' @return p x p approximate covariance matrix of `dp_coef` attributable to
#'   mechanism noise only.
#'
#' @details
#' Excludes sampling variance, the ridge shrinkage bias, and second-order
#' noise-in-M effects; the counts noise does not enter the solve. Pure
#' post-processing of public mechanism parameters: no privacy cost.
#'
#' @export
ssp_noise_covariance <- function(M, sigma_xtx, sigma_b, beta) {
  v <- as.numeric(beta)

  d2 <- as.matrix(sigma_xtx)^2

  var_na <- d2 * outer(v, v)
  diag(var_na) <- as.numeric(d2 %*% (v^2))

  m_inv <- solve(M)
  m_inv %*% (diag(as.numeric(sigma_b)^2) + var_na) %*% t(m_inv)
}


#' Sufficient-Statistic Perturbation for the Linear Model
#'
#' Given a design matrix and outcome, adds analytic-Gaussian noise calibrated
#' to participant-level (add/remove) sensitivity to the sufficient statistics
#' (`X'X`, `X'y`, record and participant counts) and solves a ridge system.
#' All returned quantities are `(epsilon, delta)`-DP or post-processing
#' thereof.
#'
#' @param X Design matrix (n x p) from `model.matrix`; no NAs.
#' @param y Numeric outcome vector of length n; no NAs; entries bounded by
#'   `bound_y`.
#' @param n_participants_true Integer. Distinct privacy units in `X`.
#' @param k Integer. Contribution bound (`max_visits_per_participant` rows per
#'   participant).
#' @param bounds_x Named numeric vector from [entry_bounds()].
#' @param bound_y Numeric scalar from [variable_bound()] on the outcome.
#' @param epsilon,delta Numeric scalars. Privacy budget for this release.
#' @param ridge_lambda `NULL` (default: `2 * c1 * max(diag(Delta_XtX))`) or a
#'   user-supplied positive scalar.
#'
#' @return A list with elements: `dp_coef` (named numeric, length p, order =
#'   `colnames(X)`), `dp_n_records`, `dp_n_participants` (noised, clamped at
#'   0), `lambda_used`, `gamma` (unit analytic sigma at
#'   `(epsilon/3, delta/3)`), `sigma_max_xtx_diag`, `min_eigenvalue` (of the
#'   solved system), `sigma_xtx`/`sigma_b` (per-entry noise SDs actually
#'   injected into `X'X`/`X'y`), `dp_noise_se` (first-order mechanism-noise SE
#'   per coefficient), `p`.
#'
#' @details Budget split: equal thirds over the statistic groups
#'   `{X'X, X'y, counts}`, each released at `(epsilon/3, delta/3)`
#'   (sequential composition gives exactly `(epsilon, delta)`). Per-coordinate
#'   noise scale is `Delta * gamma(epsilon/3, delta/3) * sqrt(m_group)` with
#'   `m_XtX = p(p+1)/2` (symmetric noise drawn on the upper triangle and
#'   mirrored), `m_Xty = p`, `m_counts = 2` (`n_records` sensitivity `k`,
#'   `n_participants` sensitivity 1). The `sqrt(m)` factor is required: the
#'   privacy losses of the `m` coordinates compose, and the multivariate
#'   Gaussian analysis yields exactly this factor. The ridge solve uses a full
#'   identity penalty with a deterministic conditioning-floor guard
#'   (escalate lambda until the minimum eigenvalue reaches 1 percent of the
#'   largest diagonal entry); the solve, guard, and count clamping are pure
#'   post-processing of the noised statistics and cost no additional privacy.
#'   RNG draw order is fixed (XtX upper triangle, then Xty, then the two
#'   counts) so a fixed seed reproduces outputs exactly.
#'
#' @export
ssp_gaussian_lm <- function(X, y, n_participants_true, k, bounds_x, bound_y,
                            epsilon, delta, ridge_lambda = NULL) {
  X <- as.matrix(X)
  p <- ncol(X)
  n <- nrow(X)

  bounds_x <- unname(as.numeric(bounds_x))
  bound_y <- as.numeric(bound_y)

  m_xtx <- p * (p + 1) / 2
  m_xty <- p
  m_counts <- 2

  # Analytic Gaussian calibration at the per-group budget (unit sensitivity).
  gam <- gaussian_sigma(epsilon = epsilon / 3, delta = delta / 3)
  c1 <- gam * sqrt(m_xtx)
  c2 <- gam * sqrt(m_xty)
  c3 <- gam * sqrt(m_counts)

  delta_xtx <- k * outer(bounds_x, bounds_x)
  delta_xty <- k * bounds_x * bound_y

  # Noise the sufficient statistics. Fixed RNG draw order for reproducibility.
  noise_mat <- matrix(0, nrow = p, ncol = p)
  upper <- upper.tri(noise_mat, diag = TRUE)
  noise_mat[upper] <- stats::rnorm(m_xtx, mean = 0, sd = c1 * delta_xtx[upper])
  noise_mat <- noise_mat + t(noise_mat)

  a_noisy <- crossprod(X) + noise_mat
  b_noisy <- as.numeric(
    crossprod(X, y) + stats::rnorm(p, mean = 0, sd = delta_xty * c2)
  )

  n_dp <- max(0, n + stats::rnorm(1, mean = 0, sd = k * c3))
  n_participants_dp <- max(0, n_participants_true + stats::rnorm(1, mean = 0, sd = c3))

  # Ridge solve with conditioning-floor guard: escalate lambda until the
  # smallest eigenvalue reaches a fixed fraction of the largest diagonal.
  lam <- if (!is.null(ridge_lambda)) {
    as.numeric(ridge_lambda)
  } else {
    2 * c1 * max(diag(delta_xtx))
  }

  diag_scale <- max(diag(a_noisy))
  min_ev <- min(
    eigen(a_noisy + lam * diag(p), symmetric = TRUE, only.values = TRUE)$values
  )

  guard_iter <- 0L
  while (min_ev < 0.01 * diag_scale && guard_iter < 50L) {
    lam <- lam + (0.01 * diag_scale - min_ev) + 0.01 * diag_scale
    min_ev <- min(
      eigen(a_noisy + lam * diag(p), symmetric = TRUE, only.values = TRUE)$values
    )
    guard_iter <- guard_iter + 1L
  }

  dp_coef <- tryCatch(
    solve(a_noisy + lam * diag(p), b_noisy),
    error = function(e) {
      warning("DP ridge solve failed: ", e$message)
      rep(NA_real_, p)
    }
  )

  names(dp_coef) <- colnames(X)

  # Mechanism-noise SE per coefficient: first-order propagation of the
  # injected noise through the ridge solve. Pure post-processing of public
  # mechanism parameters - no privacy cost, no RNG consumption.
  sigma_xtx <- c1 * delta_xtx
  sigma_b <- delta_xty * c2

  dp_noise_se <- tryCatch(
    sqrt(diag(ssp_noise_covariance(
      M = a_noisy + lam * diag(p),
      sigma_xtx = sigma_xtx,
      sigma_b = sigma_b,
      beta = dp_coef
    ))),
    error = function(e) {
      warning("Noise-SE propagation failed: ", e$message)
      rep(NA_real_, p)
    }
  )
  names(dp_noise_se) <- colnames(X)

  list(
    dp_coef = dp_coef,
    dp_n_records = n_dp,
    dp_n_participants = n_participants_dp,
    lambda_used = lam,
    gamma = gam,
    sigma_max_xtx_diag = c1 * max(diag(delta_xtx)),
    min_eigenvalue = min_ev,
    sigma_xtx = sigma_xtx,
    sigma_b = sigma_b,
    dp_noise_se = dp_noise_se,
    p = p
  )
}
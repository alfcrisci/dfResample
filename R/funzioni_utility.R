#' Utility Functions for dfResample Package
#'
#' Internal utility functions used by the main resampling functions.
#' These functions are not exported but used internally.
#'
#' @name dfResample_utilities
#' @keywords internal
NULL

#' Validate Input Data
#'
#' Internal function to validate input data and parameters.
#'
#' @param data Input data frame
#' @param variable Variable name to validate
#' @param stratifications Stratification variables
#' @param distribution Distribution type
#' @param n_per_group Samples per group
#' @return Logical indicating if validation passed
#' @keywords internal


#' Calculate Group Sizes Proportionally
#' @keywords internal


.validate_inputs <- function(data, variable = NULL, stratifications = NULL,
                            distribution = NULL, n_per_group = NULL) {

  if (!is.data.frame(data)) {
    stop("Il parametro 'data' deve essere un data frame.")
  }

  if (nrow(data) == 0) {
    stop("Il data frame non contiene righe.")
  }

  if (!is.null(variable)) {
    if (!is.character(variable) || length(variable) != 1) {
      stop("Il parametro 'variable' deve essere una stringa singola.")
    }
    if (!variable %in% names(data)) {
      stop(paste("Variabile", variable, "non trovata nel data frame."))
    }
    if (!is.numeric(data[[variable]])) {
      stop(paste("La variabile", variable, "deve essere numerica."))
    }
  }

  if (!is.null(stratifications)) {
    if (!is.character(stratifications)) {
      stop("Il parametro 'stratifications' deve essere un vettore di stringhe.")
    }
    for (strat in stratifications) {
      if (!strat %in% names(data)) {
        stop(paste("Variabile di stratificazione", strat, "non trovata."))
      }
    }
  }

  if (!is.null(distribution)) {
    valid_distributions <- c("normal", "t-student", "uniform")
    if (!distribution %in% valid_distributions) {
      stop(paste("Distribuzione non valida. Scegli tra:",
                 paste(valid_distributions, collapse = ", ")))
    }
  }

  if (!is.null(n_per_group)) {
    if (!is.numeric(n_per_group) || length(n_per_group) != 1 ||
        n_per_group <= 0 || !is.finite(n_per_group)) {
      stop("'n_per_group' deve essere un numero positivo finito.")
    }
    n_per_group <- as.integer(n_per_group)
  }

  return(TRUE)
}

#' Check and Install Required Packages
#'
#' Internal function to check if required packages are installed.
#'
#' @param packages Vector of package names to check
#' @param install_if_missing Logical, whether to install missing packages
#' @return Logical indicating if all packages are available
#' @keywords internal
.check_packages <- function(packages, install_if_missing = FALSE) {
  missing_pkgs <- character(0)

  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      missing_pkgs <- c(missing_pkgs, pkg)
    }
  }

  if (length(missing_pkgs) > 0) {
    if (install_if_missing) {
      message("Installazione pacchetti mancanti: ",
              paste(missing_pkgs, collapse = ", "))
      install.packages(missing_pkgs, dependencies = TRUE)
      return(TRUE)
    } else {
      warning("Pacchetti mancanti: ", paste(missing_pkgs, collapse = ", "),
              ". Alcune funzionalità potrebbero non essere disponibili.")
      return(FALSE)
    }
  }

  return(TRUE)
}

#' Calculate Group Sizes Proportionally
#'
#' Internal function to calculate proportional group sizes.
#'
#' @param data Input data frame
#' @param stratifications Stratification variables
#' @param total_samples Total number of samples
#' @return Data frame with group sizes
#' @keywords internal
.calculate_proportional_sizes <- function(data, stratifications, total_samples) {
  # Calcola dimensioni originali dei gruppi
  group_sizes <- data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
    dplyr::reframe(n_original = dplyr::n()) %>%
    dplyr::distinct()

  if (nrow(group_sizes) == 0) {
    return(data.frame())
  }

  total_original <- sum(group_sizes$n_original)

  if (total_original == 0) {
    return(group_sizes %>% dplyr::mutate(n_proportional = 0))
  }

  # Calcola dimensioni proporzionali
  group_sizes <- group_sizes %>%
    dplyr::mutate(
      proportion = n_original / total_original,
      n_proportional = ceiling(proportion * total_samples)
    )

  # Aggiusta se la somma supera total_samples
  while (sum(group_sizes$n_proportional) > total_samples && 
         any(group_sizes$n_proportional > 1)) {
    max_idx <- which.max(group_sizes$n_proportional)
    if (group_sizes$n_proportional[max_idx] > 1) {
      group_sizes$n_proportional[max_idx] <- group_sizes$n_proportional[max_idx] - 1
    }
  }

  # Aggiusta se la somma è minore di total_samples
  while (sum(group_sizes$n_proportional) < total_samples) {
    min_idx <- which.min(group_sizes$n_proportional)
    group_sizes$n_proportional[min_idx] <- group_sizes$n_proportional[min_idx] + 1
  }

  return(group_sizes)
}

#' Create Group Identifier
#'
#' Internal function to create a unique identifier for stratification groups.
#'
#' @param group_data Data for a single group
#' @param stratifications Stratification variables
#' @return Character string identifier
#' @keywords internal
.create_group_id <- function(group_data, stratifications) {
  if (nrow(group_data) == 0 || all(sapply(stratifications, function(s) is.null(group_data[[s]])))) {
    return("empty_group")
  }
  
  id_parts <- sapply(stratifications, function(s) {
    val <- unique(group_data[[s]])[1]
    if (is.null(val) || length(val) == 0) {
      "NA"
    } else {
      as.character(val)
    }
  })
  paste(id_parts, collapse = "_")
}

#' Sample from Distribution with Error Handling
#'
#' Internal function to sample from distributions with robust error handling.
#'
#' @param values Numeric vector to base sampling on
#' @param n Number of samples
#' @param distribution Distribution type
#' @param params List of distribution parameters
#' @param fallback_distribution Fallback distribution if primary fails
#' @return Numeric vector of samples
#' @keywords internal
.safe_sample_distribution <- function(values, n, distribution, params = list(),
                                     fallback_distribution = "normal") {

  # Rimuovi NA
  clean_values <- values[!is.na(values)]

  if (length(clean_values) < 2) {
    warning("Troppi pochi valori non-NA per il campionamento. Restituisco NA.", call. = FALSE)
    return(rep(NA_real_, n))
  }

  tryCatch({
    switch(distribution,
           "normal" = {
             mean_val <- mean(clean_values)
             sd_val <- stats::sd(clean_values)
             if (sd_val == 0 || is.na(sd_val)) sd_val <- 1e-6
             stats::rnorm(n, mean = mean_val, sd = sd_val)
           },
           "t-student" = {
             mean_val <- mean(clean_values)
             sd_val <- stats::sd(clean_values)
             if (sd_val == 0 || is.na(sd_val)) sd_val <- 1e-6
             df <- ifelse(is.null(params$df), 5, params$df)
             stats::rt(n, df = df) * sd_val + mean_val
           },
           "uniform" = {
             min_val <- min(clean_values)
             max_val <- max(clean_values)
             if (min_val == max_val) {
               min_val <- min_val - 1e-6
               max_val <- max_val + 1e-6
             }
             stats::runif(n, min = min_val, max = max_val)
           },
           stop("Distribuzione non supportata")
    )
  }, error = function(e) {
    warning("Errore nel campionamento con distribuzione ", distribution,
            ": ", e$message, ". Usando fallback: ", fallback_distribution, call. = FALSE)
    # Fallback alla distribuzione specificata
    .safe_sample_distribution(values, n, fallback_distribution, params)
  })
}

#' Estimate Distribution Parameters
#'
#' Internal function to estimate parameters for different distributions.
#'
#' @param values Numeric vector
#' @param distribution Distribution type
#' @return List of estimated parameters
#' @keywords internal
.estimate_parameters <- function(values, distribution) {

  clean_values <- values[!is.na(values)]

  if (length(clean_values) < 2) {
    return(list())
  }

  params <- switch(distribution,
                   "normal" = {
                     list(
                       mean = mean(clean_values),
                       sd = stats::sd(clean_values)
                     )
                   },
                   "t-student" = {
                     # Stima df dalla curtosi se disponibile
                     if (requireNamespace("moments", quietly = TRUE) &&
                         length(clean_values) >= 4) {
                       kurt <- moments::kurtosis(clean_values)
                       df_est <- max(2.1, 6/(kurt - 3) + 4)
                     } else {
                       df_est <- 5
                     }
                     list(
                       mean = mean(clean_values),
                       sd = stats::sd(clean_values),
                       df = df_est
                     )
                   },
                   "uniform" = {
                     list(
                       min = min(clean_values),
                       max = max(clean_values)
                     )
                   },
                   list()
  )

  return(params)
}

#' Generate Summary Statistics for Resampling
#'
#' Internal function to generate summary statistics for resampling results.
#'
#' @param original_data Original data frame
#' @param resampled_data Resampled data frame
#' @param variable Variable name
#' @param stratifications Stratification variables
#' @return Data frame with summary statistics
#' @keywords internal
.generate_summary_stats <- function(original_data, resampled_data,
                                   variable, stratifications) {

  if (is.null(stratifications)) {
    stratifications <- setdiff(
      intersect(names(original_data), names(resampled_data)),
      variable
    )
    stratifications <- stratifications[sapply(
      original_data[stratifications],
      function(x) !is.numeric(x)
    )]
  }

  # Statistiche per dati originali
  original_stats <- original_data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
    dplyr::reframe(
      n_original = dplyr::n(),
      mean_original = mean(.data[[variable]], na.rm = TRUE),
      sd_original = stats::sd(.data[[variable]], na.rm = TRUE),
      min_original = min(.data[[variable]], na.rm = TRUE),
      max_original = max(.data[[variable]], na.rm = TRUE)
    ) %>%
    dplyr::distinct()

  # Statistiche per dati resampled
  resampled_stats <- resampled_data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
    dplyr::reframe(
      n_resampled = dplyr::n(),
      mean_resampled = mean(.data[[variable]], na.rm = TRUE),
      sd_resampled = stats::sd(.data[[variable]], na.rm = TRUE),
      min_resampled = min(.data[[variable]], na.rm = TRUE),
      max_resampled = max(.data[[variable]], na.rm = TRUE)
    ) %>%
    dplyr::distinct()

  # Combina le statistiche
  summary_stats <- dplyr::full_join(
    original_stats,
    resampled_stats,
    by = stratifications
  ) %>%
    dplyr::mutate(
      mean_diff = mean_resampled - mean_original,
      sd_ratio = sd_resampled / sd_original
    )

  return(summary_stats)
}

#' Print Sampling Information
#'
#' Internal function to print sampling information from attributes.
#'
#' @param data Data frame with sampling_info attribute
#' @return Invisibly returns the sampling info
#' @keywords internal
.print_sampling_info <- function(data) {
  sampling_info <- attr(data, "sampling_info")

  if (is.null(sampling_info)) {
    message("Nessuna informazione di campionamento trovata.")
    return(invisible(NULL))
  }

  cat("=== INFORMAZIONI DI CAMPIONAMENTO ===\n")
  for (name in names(sampling_info)) {
    if (name != "timestamp") {
      cat(sprintf("%-20s: %s\n", name, paste(sampling_info[[name]], collapse = ", ")))
    }
  }
  if (!is.null(sampling_info$timestamp)) {
    cat(sprintf("%-20s: %s\n", "timestamp", as.character(sampling_info$timestamp)))
  }
  cat("=====================================\n")

  return(invisible(sampling_info))
}

#' Check Data Types
#'
#' Internal function to check and report data types.
#'
#' @param data Input data frame
#' @return List with data type information
#' @keywords internal
.check_data_types <- function(data) {
  type_info <- list(
    numeric = names(data)[sapply(data, is.numeric)],
    factor = names(data)[sapply(data, is.factor)],
    character = names(data)[sapply(data, is.character)],
    logical = names(data)[sapply(data, is.logical)],
    date = names(data)[sapply(data, function(x) inherits(x, "Date"))]
  )

  return(type_info)
}

#' Handle Missing Values
#'
#' Internal function to handle missing values in resampling.
#'
#' @param values Numeric vector
#' @param strategy Strategy for handling missing values
#'   Options: "omit", "mean", "median", "sample"
#' @return Vector with handled missing values
#' @keywords internal
.handle_missing_values <- function(values, strategy = "omit") {

  if (all(is.na(values))) {
    return(values)
  }

  na_indices <- is.na(values)

  if (!any(na_indices)) {
    return(values)
  }

  non_na_values <- values[!na_indices]

  switch(strategy,
         "omit" = {
           # Rimuovi NA (già fatto nella selezione)
           non_na_values
         },
         "mean" = {
           values[na_indices] <- mean(non_na_values, na.rm = TRUE)
           values
         },
         "median" = {
           values[na_indices] <- stats::median(non_na_values, na.rm = TRUE)
           values
         },
         "sample" = {
           values[na_indices] <- sample(non_na_values, sum(na_indices), replace = TRUE)
           values
         },
         {
           warning("Strategia per valori mancanti non riconosciuta. Usando 'omit'.", call. = FALSE)
           non_na_values
         }
  )
}

#' Generate Random Seed
#'
#' Internal function to generate a random seed if none provided.
#'
#' @param seed User-provided seed or NULL
#' @return Integer seed
#' @keywords internal
.generate_seed <- function(seed = NULL) {
  if (is.null(seed)) {
    seed <- as.integer(Sys.time()) %% 1000000L
  }
  return(as.integer(seed))
}

#' Create Sampling Report
#'
#' Internal function to create a comprehensive sampling report.
#'
#' @param original_data Original data
#' @param resampled_data Resampled data
#' @param sampling_info Sampling information
#' @param output_type Type of output: "text", "list", "data.frame"
#' @return Report in specified format
#' @keywords internal
.create_sampling_report <- function(original_data, resampled_data,
                                   sampling_info, output_type = "text") {

  report <- list()

  # Informazioni base
  report$sampling_info <- sampling_info

  # Dimensioni
  report$dimensions <- list(
    original = dim(original_data),
    resampled = dim(resampled_data)
  )

  # Variabili
  if (!is.null(sampling_info$variable)) {
    var <- sampling_info$variable
    report$variable_stats <- list(
      original = summary(original_data[[var]]),
      resampled = summary(resampled_data[[var]])
    )
  } else if (!is.null(sampling_info$numeric_variables)) {
    vars <- sampling_info$numeric_variables
    report$variable_stats <- lapply(vars, function(v) {
      list(
        original = if (v %in% names(original_data)) summary(original_data[[v]]) else NA,
        resampled = if (v %in% names(resampled_data)) summary(resampled_data[[v]]) else NA
      )
    })
    names(report$variable_stats) <- vars
  }

  # Gruppi
  if (!is.null(sampling_info$stratifications)) {
    strat <- sampling_info$stratifications
    # Calcola conteggi usando reframe
    report$group_counts <- list(
      original = as.data.frame(table(original_data[strat])),
      resampled = as.data.frame(table(resampled_data[strat]))
    )
  }

  switch(output_type,
         "text" = {
           cat("=== REPORT DI CAMPIONAMENTO ===\n")
           cat(sprintf("Tempo: %s\n", Sys.time()))
           cat(sprintf("Distribuzione: %s\n", sampling_info$distribution))
           if (!is.null(sampling_info$variable)) {
             cat(sprintf("Variabile: %s\n", sampling_info$variable))
           }
           cat(sprintf("Stratificazioni: %s\n",
                       paste(sampling_info$stratifications, collapse = ", ")))
           cat(sprintf("Campioni per gruppo: %s\n", sampling_info$n_per_group))
           cat(sprintf("Dimensioni: Originale %dx%d, Resampled %dx%d\n",
                       report$dimensions$original[1], report$dimensions$original[2],
                       report$dimensions$resampled[1], report$dimensions$resampled[2]))
           cat("================================\n")
           invisible(report)
         },
         "list" = {
           report
         },
         "data.frame" = {
           # Converti a data.frame per alcune statistiche
           df_report <- data.frame(
             metric = c("n_rows", "n_cols", "distribution", "n_per_group"),
             original = c(
               report$dimensions$original[1],
               report$dimensions$original[2],
               NA,
               NA
             ),
             resampled = c(
               report$dimensions$resampled[1],
               report$dimensions$resampled[2],
               sampling_info$distribution,
               sampling_info$n_per_group
             )
           )
           df_report
         },
         report
  )
}
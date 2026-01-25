#' Advanced Stratified Resampling with Multiple Options
#' @export
campionamento_avanzato <- function(data,
                                   target_variables = NULL,
                                   stratifications,
                                   distribution = "normal",
                                   method = "moment",
                                   n_per_group = 20,
                                   seed = NULL,
                                   return_fits = FALSE,
                                   min_group_size = 2,
                                   handle_small_groups = "skip") {
  
  # Validazione input
  if (!method %in% c("parametric", "moment", "bootstrap")) {
    stop("Il metodo deve essere: 'parametric', 'moment' o 'bootstrap'.")
  }
  
  # Imposta seed
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Determina variabili target
  if (is.null(target_variables)) {
    target_variables <- data %>%
      dplyr::select(-dplyr::all_of(stratifications)) %>%
      dplyr::select(where(is.numeric)) %>%
      names()
  }
  
  # Ottieni gruppi unici
  unique_groups <- data %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(stratifications)))
  
  result_list <- list()
  fits_list <- list()
  
  for (i in 1:nrow(unique_groups)) {
    group_row <- unique_groups[i, , drop = FALSE]
    group_id <- paste(unlist(group_row), collapse = "_")
    
    # Filtra dati del gruppo
    group_data <- data
    for (strat in stratifications) {
      group_data <- group_data[group_data[[strat]] == group_row[[strat]][1], ]
    }
    
    # Crea dataframe per campioni
    group_samples <- data.frame(matrix(NA_real_, nrow = n_per_group, 
                                       ncol = length(target_variables)))
    colnames(group_samples) <- target_variables
    
    group_fits <- list()
    
    for (var in target_variables) {
      var_values <- group_data[[var]]
      clean_values <- var_values[!is.na(var_values)]
      
      # Gestione gruppi piccoli
      if (length(clean_values) < min_group_size) {
        if (handle_small_groups == "skip") {
          group_samples[[var]] <- rep(NA_real_, n_per_group)
          next
        } else if (handle_small_groups == "pool") {
          clean_values <- data[[var]][!is.na(data[[var]])]
          if (length(clean_values) < min_group_size) {
            group_samples[[var]] <- rep(NA_real_, n_per_group)
            next
          }
        }
      }
      
      if (length(clean_values) == 0) {
        group_samples[[var]] <- rep(NA_real_, n_per_group)
        next
      }
      
      # Applica metodo
      if (method == "bootstrap") {
        sampled_values <- sample(clean_values, n_per_group, replace = TRUE)
        fit_params <- NULL
        
      } else if (method == "moment") {
        mean_val <- mean(clean_values)
        sd_val <- sd(clean_values)
        min_val <- min(clean_values)
        max_val <- max(clean_values)
        
        if (sd_val == 0 || is.na(sd_val)) sd_val <- 0.01
        
        if (distribution == "normal") {
          sampled_values <- rnorm(n_per_group, mean_val, sd_val)
          fit_params <- list(mean = mean_val, sd = sd_val)
        } else if (distribution == "t-student") {
          df <- 5
          sampled_values <- rt(n_per_group, df = df) * sd_val + mean_val
          fit_params <- list(mean = mean_val, sd = sd_val, df = df)
        } else if (distribution == "uniform") {
          if (min_val == max_val) {
            min_val <- min_val - 0.01
            max_val <- max_val + 0.01
          }
          sampled_values <- runif(n_per_group, min_val, max_val)
          fit_params <- list(min = min_val, max = max_val)
        }
        
      } else if (method == "parametric") {
        # Versione semplificata - usa momenti invece di fit distribuzione
        mean_val <- mean(clean_values)
        sd_val <- sd(clean_values)
        min_val <- min(clean_values)
        max_val <- max(clean_values)
        
        if (sd_val == 0 || is.na(sd_val)) sd_val <- 0.01
        
        if (distribution == "normal") {
          sampled_values <- rnorm(n_per_group, mean_val, sd_val)
          fit_params <- list(mean = mean_val, sd = sd_val)
        } else if (distribution == "uniform") {
          if (min_val == max_val) {
            min_val <- min_val - 0.01
            max_val <- max_val + 0.01
          }
          sampled_values <- runif(n_per_group, min_val, max_val)
          fit_params <- list(min = min_val, max = max_val)
        } else {
          # Per t-student usa momenti
          df <- 5
          sampled_values <- rt(n_per_group, df = df) * sd_val + mean_val
          fit_params <- list(mean = mean_val, sd = sd_val, df = df)
        }
      }
      
      group_samples[[var]] <- sampled_values
      
      if (return_fits) {
        group_fits[[var]] <- fit_params
      }
    }
    
    # Aggiungi variabili di stratificazione
    for (strat in stratifications) {
      group_samples[[strat]] <- group_row[[strat]][1]
    }
    
    result_list[[i]] <- group_samples
    
    if (return_fits && length(group_fits) > 0) {
      fits_list[[group_id]] <- group_fits
    }
  }
  
  # Combina risultati
  result <- dplyr::bind_rows(result_list)
  
  # Prepara output
  if (return_fits) {
    output <- list(
      samples = result,
      fits = fits_list,
      sampling_info = list(
        target_variables = target_variables,
        stratifications = stratifications,
        distribution = distribution,
        method = method,
        n_per_group = n_per_group,
        min_group_size = min_group_size,
        handle_small_groups = handle_small_groups,
        seed = seed,
        timestamp = Sys.time()
      )
    )
    class(output) <- "dfResample_result"
  } else {
    output <- result
    attr(output, "sampling_info") <- list(
      target_variables = target_variables,
      stratifications = stratifications,
      distribution = distribution,
      method = method,
      n_per_group = n_per_group,
      min_group_size = min_group_size,
      handle_small_groups = handle_small_groups,
      seed = seed,
      timestamp = Sys.time()
    )
  }
  
  return(output)

}

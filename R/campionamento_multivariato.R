#' Multivariate Stratified Resampling
#' @export
campionamento_multivariato <- function(data,
                                       stratifications,
                                       distribution = "normal",
                                       n_per_group = 20,
                                       preserve_correlation = TRUE,
                                       seed = NULL,
                                       min_group_size = 2) {
  
  # Validazione input
  .validate_inputs(data, NULL, stratifications, distribution, n_per_group)
  
  if (preserve_correlation && distribution != "normal") {
    warning("La preservazione della correlazione è supportata solo per la distribuzione normale. Impostato preserve_correlation = FALSE.")
    preserve_correlation <- FALSE
  }
  
  # Imposta seed se specificato
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Identifica variabili numeriche
  numeric_vars <- data %>%
    dplyr::select(-dplyr::all_of(stratifications)) %>%
    dplyr::select(where(is.numeric)) %>%
    names()
  
  if (length(numeric_vars) == 0) {
    stop("Nessuna variabile numerica trovata.")
  }
  
  # Ottieni gruppi unici
  unique_groups <- data %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(stratifications)))
  
  result_list <- list()
  
  for (i in 1:nrow(unique_groups)) {
    group_row <- unique_groups[i, , drop = FALSE]
    
    # Filtra dati del gruppo
    group_data <- data
    for (strat in stratifications) {
      group_data <- group_data[group_data[[strat]] == group_row[[strat]][1], ]
    }
    
    # Matrice numerica
    numeric_matrix <- as.matrix(group_data[, numeric_vars, drop = FALSE])
    complete_cases <- complete.cases(numeric_matrix)
    
    if (sum(complete_cases) < min_group_size) {
      # Non abbastanza dati per correlazione
      preserve_correlation_local <- FALSE
    } else {
      preserve_correlation_local <- preserve_correlation
    }
    
    sampled_numeric <- matrix(NA_real_, nrow = n_per_group, ncol = length(numeric_vars))
    
    if (preserve_correlation_local && distribution == "normal" && sum(complete_cases) >= 2) {
      # Campionamento multivariato con correlazione
      complete_matrix <- numeric_matrix[complete_cases, , drop = FALSE]
      group_mean <- colMeans(complete_matrix, na.rm = TRUE)
      
      if (nrow(complete_matrix) > 1) {
        group_cov <- cov(complete_matrix, use = "complete.obs")
        # Aggiungi regolarizzazione
        diag(group_cov) <- diag(group_cov) + 1e-6
        sampled_numeric <- MASS::mvrnorm(n_per_group, mu = group_mean, Sigma = group_cov)
      } else {
        preserve_correlation_local <- FALSE
      }
    }
    
    if (!preserve_correlation_local) {
      # Campionamento indipendente per variabile
      for (j in seq_along(numeric_vars)) {
        var_values <- numeric_matrix[, j]
        clean_values <- var_values[!is.na(var_values)]
        
        if (length(clean_values) < min_group_size) {
          sampled_numeric[, j] <- rep(NA_real_, n_per_group)
          next
        }
        
        switch(distribution,
               "normal" = {
                 mean_val <- mean(clean_values)
                 sd_val <- sd(clean_values)
                 if (sd_val == 0 || is.na(sd_val)) sd_val <- 0.01
                 sampled_numeric[, j] <- rnorm(n_per_group, mean_val, sd_val)
               },
               "t-student" = {
                 mean_val <- mean(clean_values)
                 sd_val <- sd(clean_values)
                 if (sd_val == 0 || is.na(sd_val)) sd_val <- 0.01
                 df <- 5
                 sampled_numeric[, j] <- rt(n_per_group, df = df) * sd_val + mean_val
               },
               "uniform" = {
                 min_val <- min(clean_values)
                 max_val <- max(clean_values)
                 if (min_val == max_val) {
                   min_val <- min_val - 0.01
                   max_val <- max_val + 0.01
                 }
                 sampled_numeric[, j] <- runif(n_per_group, min_val, max_val)
               }
        )
      }
    }
    
    # Crea dataframe risultato
    group_result <- as.data.frame(sampled_numeric)
    colnames(group_result) <- numeric_vars
    
    # Aggiungi variabili di stratificazione
    for (strat in stratifications) {
      group_result[[strat]] <- group_row[[strat]][1]
    }
    
    result_list[[i]] <- group_result
  }
  
  # Combina risultati
  result <- dplyr::bind_rows(result_list)
  
  # Aggiungi attributi
  attr(result, "sampling_info") <- list(
    stratifications = stratifications,
    distribution = distribution,
    n_per_group = n_per_group,
    preserve_correlation = preserve_correlation,
    numeric_variables = numeric_vars,
    min_group_size = min_group_size,
    seed = seed,
    timestamp = Sys.time()
  )
  
  return(result)
}
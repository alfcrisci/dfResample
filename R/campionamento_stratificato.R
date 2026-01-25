#' Stratified Resampling with Custom Distributions
#' @export
campionamento_stratificato <- function(data,
                                       variable,
                                       stratifications,
                                       distribution = "normal",
                                       params = list(),
                                       n_per_group = 20,
                                       seed = NULL,
                                       proportional = FALSE,
                                       min_group_size = 2,
                                       handle_small_groups = "skip") {
  
  # Validazione input
  .validate_inputs(data, variable, stratifications, distribution, n_per_group)
  
  # Validazione handle_small_groups
  valid_handling <- c("skip", "pool", "global")
  if (!handle_small_groups %in% valid_handling) {
    stop("handle_small_groups deve essere: ", paste(valid_handling, collapse = ", "))
  }
  
  # Imposta seed se specificato
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Calcola statistiche globali se necessario
  global_stats <- NULL
  if (handle_small_groups == "global") {
    global_stats <- list(
      mean = mean(data[[variable]], na.rm = TRUE),
      sd = sd(data[[variable]], na.rm = TRUE),
      min = min(data[[variable]], na.rm = TRUE),
      max = max(data[[variable]], na.rm = TRUE)
    )
    if (global_stats$sd == 0 || is.na(global_stats$sd)) global_stats$sd <- 0.01
  }
  
  # Funzione semplificata per campionamento
  .simple_sample <- function(values, n, dist, pars, group_id) {
    clean_values <- values[!is.na(values)]
    
    if (length(clean_values) < min_group_size) {
      # Gestione gruppi piccoli
      if (handle_small_groups == "skip") {
        return(rep(NA_real_, n))
      } else if (handle_small_groups == "pool") {
        clean_values <- data[[variable]][!is.na(data[[variable]])]
        if (length(clean_values) < min_group_size) {
          return(rep(NA_real_, n))
        }
      } else if (handle_small_groups == "global" && !is.null(global_stats)) {
        # Usa statistiche globali
        if (dist == "normal" || dist == "t-student") {
          clean_values <- stats::rnorm(100, mean = global_stats$mean, sd = global_stats$sd)
        } else if (dist == "uniform") {
          clean_values <- stats::runif(100, min = global_stats$min, max = global_stats$max)
        }
      }
    }
    
    if (length(clean_values) == 0) {
      return(rep(NA_real_, n))
    }
    
    mean_val <- mean(clean_values)
    sd_val <- sd(clean_values)
    min_val <- min(clean_values)
    max_val <- max(clean_values)
    
    # Gestisci sd zero
    if (sd_val == 0 || is.na(sd_val)) {
      sd_val <- ifelse(!is.null(pars$min_sd), pars$min_sd, 0.01)
    }
    
    # Gestisci min == max per uniforme
    if (dist == "uniform" && min_val == max_val) {
      min_val <- min_val - sd_val
      max_val <- max_val + sd_val
    }
    
    # Campiona
    switch(dist,
           "normal" = stats::rnorm(n, mean = mean_val, sd = sd_val),
           "t-student" = {
             df <- ifelse(!is.null(pars$df), pars$df, 5)
             stats::rt(n, df = df) * sd_val + mean_val
           },
           "uniform" = stats::runif(n, min = min_val, max = max_val)
    )
  }
  
  # Calcola dimensioni proporzionali (semplificato)
  if (proportional) {
    # Calcola proporzioni semplici
    group_props <- data %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
      dplyr::summarise(n_obs = dplyr::n(), .groups = 'drop') %>%
      dplyr::mutate(prop = n_obs / sum(n_obs),
                    n_samples = ceiling(prop * n_per_group * nrow(.)))
    
    # Assicurati che la somma sia corretta
    while (sum(group_props$n_samples) > n_per_group * nrow(group_props) && 
           any(group_props$n_samples > 1)) {
      idx <- which.max(group_props$n_samples)
      group_props$n_samples[idx] <- group_props$n_samples[idx] - 1
    }
  }
  
  # Esegui campionamento per ogni gruppo
  result_list <- list()
  
  # Ottieni tutti i gruppi unici
  unique_groups <- data %>%
    dplyr::distinct(dplyr::across(dplyr::all_of(stratifications)))
  
  for (i in 1:nrow(unique_groups)) {
    group_row <- unique_groups[i, , drop = FALSE]
    
    # Filtra i dati per questo gruppo
    group_data <- data
    for (strat in stratifications) {
      group_data <- group_data[group_data[[strat]] == group_row[[strat]][1], ]
    }
    
    # Calcola n per questo gruppo
    if (proportional) {
      # Trova il numero di campioni per questo gruppo
      n_for_group <- n_per_group  # default
      if (!is.null(group_props)) {
        match_idx <- sapply(stratifications, function(s) {
          group_props[[s]] == group_row[[s]][1]
        })
        if (is.matrix(match_idx)) {
          match_idx <- apply(match_idx, 1, all)
        }
        if (any(match_idx)) {
          n_for_group <- group_props$n_samples[which(match_idx)[1]]
        }
      }
    } else {
      n_for_group <- n_per_group
    }
    
    # Campiona
    sampled_values <- .simple_sample(
      group_data[[variable]],
      n = n_for_group,
      dist = distribution,
      pars = params,
      group_id = paste(group_row[1, ], collapse = "_")
    )
    
    # Crea dataframe per questo gruppo
    group_result <- data.frame(
      sampled_values = sampled_values
    )
    colnames(group_result) <- variable
    
    # Aggiungi variabili di stratificazione
    for (strat in stratifications) {
      group_result[[strat]] <- group_row[[strat]][1]
    }
    
    result_list[[i]] <- group_result
  }
  
  # Combina tutti i risultati
  result <- dplyr::bind_rows(result_list)
  
  # Rimuovi NA se skip
  if (handle_small_groups == "skip") {
    result <- result[!is.na(result[[variable]]), ]
  }
  
  # Ordina per variabili di stratificazione
  result <- result %>%
    dplyr::arrange(dplyr::across(dplyr::all_of(stratifications)))
  
  # Aggiungi attributi
  attr(result, "sampling_info") <- list(
    variable = variable,
    stratifications = stratifications,
    distribution = distribution,
    params = params,
    n_per_group = n_per_group,
    proportional = proportional,
    min_group_size = min_group_size,
    handle_small_groups = handle_small_groups,
    seed = seed,
    timestamp = Sys.time()
  )
  
  return(result)
}
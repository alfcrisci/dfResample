#' Simple Stratified Bootstrap Resampling
#'
#' A simplified version of stratified resampling that performs bootstrap
#' resampling within each stratification group. This function is easier to use
#' than \code{\link{campionamento_stratificato}} for basic bootstrap applications.
#'
#' @param data A data frame containing the data to resample.
#' @param variables The name(s) of the numeric variable(s) to resample.
#'   Can be a single string or a character vector. Default is all numeric
#'   variables excluding stratification variables.
#' @param stratifications A character vector of column names to use for stratification.
#' @param n_per_group Number of samples to generate per stratification group.
#'   Default is 20.
#' @param seed Random seed for reproducibility. Default is NULL.
#' @param replace Logical indicating whether to sample with replacement.
#'   Default is TRUE (bootstrap sampling).
#' @param ignore_small_groups Logical indicating whether to ignore groups with
#'   insufficient data (TRUE) or stop with an error (FALSE). Default is TRUE.
#' @param min_group_size Minimum number of observations required in a group
#'   to perform resampling. Default is 2.
#' @param proportional Logical indicating whether to use proportional sampling
#'   where group sample sizes are proportional to original group sizes.
#'   Default is FALSE.
#'
#' @return A data frame with the resampled values, stratified by the specified
#'   variables. The result contains the stratification columns and the resampled
#'   variable(s).
#'
#' @examples
#' \dontrun{
#' data(mtcars)
#' # Simple stratified bootstrap of mpg
#' result <- campionamento_stratificato_semplice(
#'   data = mtcars,
#'   variables = "mpg",
#'   stratifications = c("cyl", "gear"),
#'   n_per_group = 10,
#'   seed = 123
#' )
#'
#' # Bootstrap multiple variables
#' result2 <- campionamento_stratificato_semplice(
#'   data = mtcars,
#'   variables = c("mpg", "hp", "wt"),
#'   stratifications = "cyl",
#'   n_per_group = 15,
#'   seed = 456
#' )
#' }
#'
#' @export
campionamento_stratificato_semplice <- function(data,
                                                variables = NULL,
                                                stratifications,
                                                n_per_group = 20,
                                                seed = NULL,
                                                replace = TRUE,
                                                ignore_small_groups = TRUE,
                                                min_group_size = 2,
                                                proportional = FALSE) {

  # Validazione input di base
  if (!is.data.frame(data)) {
    stop("Il parametro 'data' deve essere un data frame.")
  }

  if (!is.character(stratifications)) {
    stop("Il parametro 'stratifications' deve essere un vettore di stringhe.")
  }

  for (strat in stratifications) {
    if (!strat %in% names(data)) {
      stop(paste("Variabile di stratificazione", strat, "non trovata."))
    }
  }

  # Imposta seed se specificato
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # Determina le variabili da campionare
  if (is.null(variables)) {
    # Usa tutte le variabili numeriche (escluse quelle di stratificazione)
    variables <- data %>%
      dplyr::select(-dplyr::all_of(stratifications)) %>%
      dplyr::select(where(is.numeric)) %>%
      names()
  }

  # Verifica che le variabili esistano e siano numeriche
  for (var in variables) {
    if (!var %in% names(data)) {
      stop(paste("Variabile", var, "non trovata nel data frame."))
    }
    if (!is.numeric(data[[var]])) {
      stop(paste("La variabile", var, "deve essere numerica."))
    }
  }

  if (length(variables) == 0) {
    stop("Nessuna variabile numerica specificata o trovata.")
  }

  # Calcola dimensioni proporzionali se richiesto
  if (proportional) {
    group_sizes <- data %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
      dplyr::summarise(n_original = dplyr::n(), .groups = 'drop')

    total_obs <- sum(group_sizes$n_original)

    group_sizes <- group_sizes %>%
      dplyr::mutate(
        proportion = n_original / total_obs,
        n_proportional = ceiling(proportion * n_per_group * nrow(group_sizes))
      )

    # Aggiusta se la somma non è corretta
    while (sum(group_sizes$n_proportional) > n_per_group * nrow(group_sizes) &&
           any(group_sizes$n_proportional > 1)) {
      idx <- which.max(group_sizes$n_proportional)
      group_sizes$n_proportional[idx] <- group_sizes$n_proportional[idx] - 1
    }
  }

  # Raggruppa per le variabili di stratificazione
  data_stratificato <- data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
    tidyr::nest()

  # Applica il campionamento bootstrap a ciascun gruppo
  data_boot <- data_stratificato %>%
    dplyr::mutate(
      boot_data = purrr::map(data, ~ {
        # Se il gruppo non ha righe
        if (nrow(.x) == 0) {
          if (ignore_small_groups) {
            return(NULL)
          } else {
            stop("Trovato gruppo senza osservazioni.")
          }
        }

        # Controlla se il gruppo ha abbastanza osservazioni
        if (nrow(.x) < min_group_size) {
          if (ignore_small_groups) {
            warning(paste("Gruppo con solo", nrow(.x), "osservazioni (minimo richiesto:",
                          min_group_size, "). Saltato."))
            return(NULL)
          } else {
            stop(paste("Gruppo con solo", nrow(.x), "osservazioni (minimo richiesto:",
                       min_group_size, ")."))
          }
        }

        # Determina numero di campioni per questo gruppo
        n_samples <- n_per_group
        if (proportional) {
          # Trova il gruppo corrispondente in group_sizes
          group_match <- group_sizes
          for (strat in stratifications) {
            group_val <- unique(.x[[strat]])[1]
            group_match <- group_match[group_match[[strat]] == group_val, ]
          }
          if (nrow(group_match) > 0) {
            n_samples <- group_match$n_proportional[1]
          }
        }

        # Campiona righe con/senza sostituzione
        if (n_samples > 0) {
          indici <- sample(1:nrow(.x), size = n_samples, replace = replace)
          .x[indici, variables, drop = FALSE]
        } else {
          NULL
        }
      })
    ) %>%
    dplyr::select(-data) %>%
    tidyr::unnest(boot_data, keep_empty = FALSE) %>%
    dplyr::ungroup()

  # Se non ci sono dati (tutti i gruppi saltati)
  if (nrow(data_boot) == 0) {
    warning("Nessun gruppo aveva abbastanza osservazioni. Restituito data frame vuoto.")
  }

  # Aggiungi attributi per tracciabilità
  attr(data_boot, "sampling_info") <- list(
    variables = variables,
    stratifications = stratifications,
    method = "bootstrap",
    n_per_group = n_per_group,
    replace = replace,
    ignore_small_groups = ignore_small_groups,
    min_group_size = min_group_size,
    proportional = proportional,
    seed = seed,
    timestamp = Sys.time()
  )

  return(data_boot)
}

#' Stratified Bootstrap Resampling (Alias)
#'
#' Alias for \code{\link{campionamento_stratificato_semplice}} for backward
#' compatibility. Performs simple stratified bootstrap resampling.
#'
#' @inheritParams campionamento_stratificato_semplice
#' @param var_boot The name(s) of the numeric variable(s) to resample.
#'   Default is all numeric variables.
#' @param var_strat A character vector of column names to use for stratification.
#' @param n_group Number of samples to generate per stratification group.
#'   Default is 18.
#' @param replacing_data Logical indicating whether to sample with replacement.
#'   Default is TRUE.
#'
#' @return A data frame with the resampled values.
#'
#' @examples
#' \dontrun{
#' data(mtcars)
#' result <- bootstrap_stratificato(
#'   data = mtcars,
#'   var_boot = "mpg",
#'   var_strat = c("cyl", "gear"),
#'   n_group = 10
#' )
#' }
#'
#' @export
bootstrap_stratificato <- function(data,
                                   var_boot = NULL,
                                   var_strat,
                                   n_group = 18,
                                   replacing_data = TRUE) {

  # Se var_boot è NULL, usa tutte le variabili numeriche
  if (is.null(var_boot)) {
    var_boot <- data %>%
      dplyr::select(-dplyr::all_of(var_strat)) %>%
      dplyr::select(where(is.numeric)) %>%
      names()
  }

  # Chiama la funzione principale con parametri tradotti
  result <- campionamento_stratificato_semplice(
    data = data,
    variables = var_boot,
    stratifications = var_strat,
    n_per_group = n_group,
    replace = replacing_data,
    seed = NULL,
    ignore_small_groups = TRUE,
    min_group_size = 1,
    proportional = FALSE
  )

  return(result)
}

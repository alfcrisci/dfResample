#' Visualize Original vs Resampled Distributions
#'
#' Create plots comparing original and resampled distributions
#' for each stratification group.
#'
#' @param original_data The original data frame.
#' @param resampled_data The resampled data frame (output from campionamento_stratificato
#'   or campionamento_multivariato).
#' @param variable The variable to visualize (if NULL, uses first numeric variable
#'   from resampled data).
#' @param stratifications The stratification variables (if NULL, extracted from
#'   resampled_data attributes).
#' @param plot_type Type of plot. Options: "density", "histogram", "boxplot".
#'   Default is "density".
#' @param alpha Transparency level for density plots (0-1). Default is 0.5.
#' @param bins Number of bins for histogram. Default is 30.
#'
#' @return A ggplot object showing the comparison between original and resampled
#'   distributions, faceted by stratification groups.
#'
#' @examples
#' \dontrun{
#' data(mtcars)
#' resampled <- campionamento_stratificato(
#'   mtcars, "mpg", c("cyl", "gear"), "normal", n_per_group = 10
#' )
#' p <- visualizza_distribuzioni(mtcars, resampled, "mpg")
#' print(p)
#' }
#'
#' @export
visualizza_distribuzioni <- function(original_data,
                                     resampled_data,
                                     variable = NULL,
                                     stratifications = NULL,
                                     plot_type = "density",
                                     alpha = 0.5,
                                     bins = 30) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Il pacchetto ggplot2 è necessario per questa funzione.")
  }

  # Determina la variabile da visualizzare
  if (is.null(variable)) {
    numeric_vars <- names(resampled_data)[sapply(resampled_data, is.numeric)]
    # Escludi le variabili di stratificazione
    if (is.null(stratifications)) {
      sampling_info <- attr(resampled_data, "sampling_info")
      if (!is.null(sampling_info$stratifications)) {
        stratifications <- sampling_info$stratifications
      }
    }
    if (!is.null(stratifications)) {
      numeric_vars <- setdiff(numeric_vars, stratifications)
    }
    if (length(numeric_vars) == 0) {
      stop("Nessuna variabile numerica trovata nei dati resampled.")
    }
    variable <- numeric_vars[1]
    message(paste("Usando variabile:", variable))
  }

  if (!variable %in% names(original_data) || !variable %in% names(resampled_data)) {
    stop(paste("Variabile", variable, "non trovata in entrambi i dataset."))
  }

  # Determina variabili di stratificazione
  if (is.null(stratifications)) {
    # Prova a estrarre dagli attributi
    sampling_info <- attr(resampled_data, "sampling_info")
    if (!is.null(sampling_info$stratifications)) {
      stratifications <- sampling_info$stratifications
    } else {
      # Usa tutte le variabili non numeriche comuni
      common_vars <- intersect(names(original_data), names(resampled_data))
      non_numeric_vars <- common_vars[sapply(original_data[common_vars], function(x) !is.numeric(x))]
      stratifications <- non_numeric_vars
    }
  }

  # Verifica che le stratificazioni esistano in entrambi i dataset
  missing_strat <- setdiff(stratifications, intersect(names(original_data), names(resampled_data)))
  if (length(missing_strat) > 0) {
    stop(paste("Variabili di stratificazione non trovate in entrambi i dataset:",
               paste(missing_strat, collapse = ", ")))
  }

  # Prepara i dati per la visualizzazione
  original_plot_data <- original_data %>%
    dplyr::select(dplyr::all_of(c(variable, stratifications))) %>%
    dplyr::mutate(dataset = "Originale")

  resampled_plot_data <- resampled_data %>%
    dplyr::select(dplyr::all_of(c(variable, stratifications))) %>%
    dplyr::mutate(dataset = "Resampled")

  plot_data <- dplyr::bind_rows(original_plot_data, resampled_plot_data)

  # Rimuovi NA dalla variabile di interesse
  plot_data <- plot_data %>%
    dplyr::filter(!is.na(.data[[variable]]))

  # Crea il plot base
  if (plot_type == "boxplot") {
    p <- ggplot2::ggplot(plot_data,
                         ggplot2::aes(x = dataset,
                                      y = .data[[variable]],
                                      fill = dataset)) +
      ggplot2::geom_boxplot(alpha = alpha, na.rm = TRUE)
    
    # Aggiungi facet se ci sono stratificazioni
    if (!is.null(stratifications) && length(stratifications) > 0) {
      if (length(stratifications) == 1) {
        p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", stratifications[1])))
      } else {
        # Per più stratificazioni, combina in una colonna
        plot_data <- plot_data %>%
          dplyr::mutate(strat_group = apply(
            dplyr::across(dplyr::all_of(stratifications)),
            1, paste, collapse = " | "))
        p <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = dataset,
                                          y = .data[[variable]],
                                          fill = dataset)) +
          ggplot2::geom_boxplot(alpha = alpha, na.rm = TRUE) +
          ggplot2::facet_wrap(~strat_group)
      }
    }
    
  } else if (plot_type == "density") {
    p <- ggplot2::ggplot(plot_data, 
                         ggplot2::aes(x = .data[[variable]], 
                                      fill = dataset,
                                      color = dataset)) +
      ggplot2::geom_density(alpha = alpha, na.rm = TRUE)
    
    # Aggiungi facet se ci sono stratificazioni
    if (!is.null(stratifications) && length(stratifications) > 0) {
      if (length(stratifications) == 1) {
        p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", stratifications[1])))
      } else {
        # Per più stratificazioni, combina in una colonna
        plot_data <- plot_data %>%
          dplyr::mutate(strat_group = apply(
            dplyr::across(dplyr::all_of(stratifications)),
            1, paste, collapse = " | "))
        p <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = .data[[variable]], 
                                          fill = dataset,
                                          color = dataset)) +
          ggplot2::geom_density(alpha = alpha, na.rm = TRUE) +
          ggplot2::facet_wrap(~strat_group)
      }
    }
    
  } else if (plot_type == "histogram") {
    p <- ggplot2::ggplot(plot_data, 
                         ggplot2::aes(x = .data[[variable]], 
                                      fill = dataset)) +
      ggplot2::geom_histogram(alpha = alpha, bins = bins, 
                             position = "identity", na.rm = TRUE)
    
    # Aggiungi facet se ci sono stratificazioni
    if (!is.null(stratifications) && length(stratifications) > 0) {
      if (length(stratifications) == 1) {
        p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", stratifications[1])))
      } else {
        # Per più stratificazioni, combina in una colonna
        plot_data <- plot_data %>%
          dplyr::mutate(strat_group = apply(
            dplyr::across(dplyr::all_of(stratifications)),
            1, paste, collapse = " | "))
        p <- ggplot2::ggplot(plot_data,
                             ggplot2::aes(x = .data[[variable]], 
                                          fill = dataset)) +
          ggplot2::geom_histogram(alpha = alpha, bins = bins, 
                                 position = "identity", na.rm = TRUE) +
          ggplot2::facet_wrap(~strat_group)
      }
    }
    
  } else {
    stop("Tipo di plot non supportato. Usare: 'density', 'histogram', o 'boxplot'.")
  }

  # Personalizza il plot
  p <- p +
    ggplot2::labs(
      title = paste("Confronto distribuzioni:", variable),
      subtitle = "Originale vs Resampled",
      x = variable,
      y = if (plot_type == "density") "Densità" else if (plot_type == "histogram") "Frequenza" else variable,
      fill = "Dataset",
      color = "Dataset"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      strip.text = ggplot2::element_text(size = 10, face = "bold")
    ) +
    ggplot2::scale_fill_brewer(palette = "Set1") +
    ggplot2::scale_color_brewer(palette = "Set1")

  return(p)
}
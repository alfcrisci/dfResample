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
#' @param scales Facet scales, passed to [ggplot2::facet_wrap()]: "fixed"
#'   (default), "free", "free_x" or "free_y".
#'
#' @return A ggplot object showing the comparison between original and resampled
#'   distributions, faceted by stratification groups.
#'
#' @examples
#' data(mtcars)
#' resampled <- campionamento_stratificato(
#'   mtcars, "mpg", c("cyl", "gear"), "normal", n_per_group = 10
#' )
#' p <- visualizza_distribuzioni(mtcars, resampled, "mpg")
#' print(p)
#'
#' @export
visualizza_distribuzioni <- function(original_data,
                                     resampled_data,
                                     variable = NULL,
                                     stratifications = NULL,
                                     plot_type = "density",
                                     alpha = 0.5,
                                     bins = 30,
                                     scales = "fixed") {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Serve il pacchetto ggplot2.")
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
  keep <- c(variable, stratifications)
  plot_data <- rbind(
    data.frame(original_data[, keep, drop = FALSE], dataset = "Originale"),
    data.frame(resampled_data[, keep, drop = FALSE], dataset = "Resampled"))
  plot_data <- plot_data[!is.na(plot_data[[variable]]), , drop = FALSE]
  plot_data$value <- plot_data[[variable]]
  has_strata <- length(stratifications) > 0
  if (has_strata) {
    lab <- function(df) do.call(paste, c(lapply(df, as.character), sep = " | "))
    keys <- unique(plot_data[stratifications])
    keys <- keys[do.call(order, unname(as.list(keys))), , drop = FALSE]
    # panels follow the order of the stratification variables (factor levels)
    plot_data$strat_group <- factor(lab(plot_data[stratifications]), levels = unique(lab(keys)))
  }

  if (plot_type == "density") {
    # a density needs at least two values per panel and dataset
    cell <- paste(if (has_strata) plot_data$strat_group else "", plot_data$dataset)
    few <- stats::ave(plot_data$value, cell, FUN = length) < 2
    if (any(few)) {
      message("Esclusi dal grafico ", length(unique(cell[few])),
              " gruppi con meno di due valori (densita' non calcolabile).")
      plot_data <- plot_data[!few, , drop = FALSE]
    }
  }

  p <- switch(plot_type,
    boxplot = ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$dataset, y = .data$value,
                                                      fill = .data$dataset)) +
      ggplot2::geom_boxplot(alpha = alpha, na.rm = TRUE),
    density = ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$value, fill = .data$dataset,
                                                      color = .data$dataset)) +
      ggplot2::geom_density(alpha = alpha, na.rm = TRUE),
    histogram = ggplot2::ggplot(plot_data, ggplot2::aes(x = .data$value, fill = .data$dataset)) +
      ggplot2::geom_histogram(alpha = alpha, bins = bins, position = "identity", na.rm = TRUE),
    stop("Tipo di plot non supportato. Usare: 'density', 'histogram', o 'boxplot'.", call. = FALSE))
  if (has_strata) p <- p + ggplot2::facet_wrap(~strat_group, scales = scales)

  # Personalizza il plot
  p <- p +
    ggplot2::labs(
      title = paste("Confronto distribuzioni:", variable),
      subtitle = "Originale vs Resampled",
      x = variable,
      y = if (plot_type == "density") "Densit\u00e0" else if (plot_type == "histogram") "Frequenza" else variable,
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
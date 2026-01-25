#' Diagnose Sampling Issues
#'
#' Identifica gruppi con problemi nei dati che potrebbero causare warning durante il campionamento.
#'
#' @param data Input data frame
#' @param variable Variable to analyze
#' @param stratifications Stratification variables
#' @param min_group_size Minimum group size to consider valid
#' @return Data frame with diagnostic information (invisibly)
#'
#' @examples
#' \dontrun{
#' data(mtcars)
#' diagnostics <- diagnose_sampling_issues(mtcars, "mpg", c("cyl", "gear"))
#' }
#'
#' @export
diagnose_sampling_issues <- function(data, variable, stratifications, min_group_size = 2) {

  if (!is.data.frame(data)) {
    stop("Il parametro 'data' deve essere un data frame.")
  }

  if (!variable %in% names(data)) {
    stop(paste("Variabile", variable, "non trovata."))
  }

  for (strat in stratifications) {
    if (!strat %in% names(data)) {
      stop(paste("Variabile di stratificazione", strat, "non trovata."))
    }
  }

  # Analizza ogni gruppo usando REFRAME
  diagnostics <- data %>%
    dplyr::group_by(dplyr::across(dplyr::all_of(stratifications))) %>%
    dplyr::reframe(
      n_total = dplyr::n(),
      n_non_na = sum(!is.na(.data[[variable]])),
      mean_val = mean(.data[[variable]], na.rm = TRUE),
      sd_val = stats::sd(.data[[variable]], na.rm = TRUE),
      min_val = min(.data[[variable]], na.rm = TRUE),
      max_val = max(.data[[variable]], na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    dplyr::distinct() %>%
    dplyr::mutate(
      zero_sd = sd_val == 0 | is.na(sd_val),
      insufficient_data = n_non_na < min_group_size,
      min_eq_max = min_val == max_val & n_non_na > 0,
      issues = dplyr::case_when(
        insufficient_data & n_non_na == 0 ~ "Solo valori NA",
        insufficient_data ~ paste("Dati insufficienti (n =", n_non_na, ")"),
        zero_sd ~ "Deviazione standard zero o NA",
        min_eq_max ~ "min == max (problema per uniforme)",
        TRUE ~ "Nessun problema"
      ),
      recommendation = dplyr::case_when(
        insufficient_data & n_non_na == 0 ~ "Gruppo senza dati validi",
        insufficient_data ~ "Aumenta min_group_size o usa handle_small_groups = 'global'/'pool'",
        zero_sd ~ "Usa min_sd nei parametri o cambia distribuzione",
        min_eq_max ~ "Usa distribuzione normale invece di uniforme",
        TRUE ~ "OK"
      )
    )

  # Riepilogo
  cat("=== DIAGNOSTICA PROBLEMI CAMPIONAMENTO ===\n")
  cat(sprintf("Variabile analizzata: %s\n", variable))
  cat(sprintf("Stratificazioni: %s\n", paste(stratifications, collapse = ", ")))
  cat(sprintf("Minimo osservazioni per gruppo: %d\n", min_group_size))
  cat(sprintf("Numero gruppi totali: %d\n", nrow(diagnostics)))

  problem_groups <- diagnostics %>%
    dplyr::filter(issues != "Nessun problema")

  if (nrow(problem_groups) > 0) {
    cat(sprintf("\nGRUPPI CON PROBLEMI (%d):\n", nrow(problem_groups)))
    
    # Mostra i gruppi problematici in formato tabellare
    problem_display <- problem_groups %>%
      dplyr::select(dplyr::all_of(stratifications), 
                    n_total, n_non_na, issues, recommendation)
    
    print(problem_display)
    
    cat("\nRIEPILOGO PROBLEMI:\n")
    issue_summary <- problem_groups %>%
      dplyr::count(issues) %>%
      dplyr::arrange(dplyr::desc(n))
    
    print(issue_summary)
    
    # Suggerimenti generali
    cat("\nSUGGERIMENTI:\n")
    if (any(grepl("Dati insufficienti", problem_groups$issues))) {
      cat("- Considera di aumentare il parametro min_group_size\n")
      cat("- Usa handle_small_groups = 'global' o 'pool' nelle funzioni di campionamento\n")
      cat("- Valida se le stratificazioni sono troppo granulari\n")
    }
    if (any(grepl("Deviazione standard zero", problem_groups$issues))) {
      cat("- Usa il parametro min_sd (es: params = list(min_sd = 0.1))\n")
      cat("- Cambia distribuzione in 'uniforme' per evitare problemi con sd\n")
    }
    if (any(grepl("min == max", problem_groups$issues))) {
      cat("- Evita la distribuzione uniforme per questi gruppi\n")
      cat("- Usa distribuzione normale o t-student\n")
    }
    if (any(grepl("Solo valori NA", problem_groups$issues))) {
      cat("- Questi gruppi non hanno dati validi\n")
      cat("- Considera di rimuovere questi gruppi o usarli solo con handle_small_groups\n")
    }
  } else {
    cat("\n✅ Nessun problema rilevato in nessun gruppo.\n")
    cat("I dati sono adatti per il campionamento stratificato.\n")
  }

  cat("========================================\n")

  return(invisible(diagnostics))
}

#' Print Method for Sampling Diagnostics
#'
#' @param x Diagnostics object
#' @param ... Additional arguments
#' @export
print.dfResample_diagnostics <- function(x, ...) {
  cat("Diagnostica problemi campionamento\n")
  cat("==================================\n")
  
  # Conta problemi
  n_problems <- sum(x$issues != "Nessun problema")
  n_groups <- nrow(x)
  
  cat(sprintf("Gruppi totali: %d\n", n_groups))
  cat(sprintf("Gruppi con problemi: %d (%.1f%%)\n", 
              n_problems, n_problems/n_groups * 100))
  
  if (n_problems > 0) {
    cat("\nDistribuzione problemi:\n")
    issue_table <- table(x$issues)
    for (i in seq_along(issue_table)) {
      cat(sprintf("  %-30s: %d gruppi\n", 
                  names(issue_table)[i], issue_table[i]))
    }
  }
  
  invisible(x)
}

#' Summary Method for Sampling Diagnostics
#'
#' @param object Diagnostics object
#' @param ... Additional arguments
#' @export
summary.dfResample_diagnostics <- function(object, ...) {
  list(
    n_groups = nrow(object),
    n_problems = sum(object$issues != "Nessun problema"),
    problem_types = table(object$issues),
    mean_observations = mean(object$n_non_na, na.rm = TRUE),
    sd_observations = stats::sd(object$n_non_na, na.rm = TRUE),
    groups_with_issues = object[object$issues != "Nessun problema", ]
  )
}
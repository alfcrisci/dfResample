#' Diagnose Sampling Issues
#'
#' Identifica gruppi con problemi nei dati che potrebbero causare warning durante il campionamento.
#'
#' @param data Input data frame
#' @param variable Variable to analyze
#' @param stratifications Stratification variables
#' @param min_group_size Minimum group size to consider valid
#' @return Data frame of class `dfResample_diagnostics` with one row per
#'   group (invisibly); it has `print()` and `summary()` methods.
#'
#' @examples
#' diagnostics <- diagnose_sampling_issues(mtcars, "mpg", c("cyl", "gear"))
#' summary(diagnostics)$n_problems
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

  # Statistiche per gruppo (gruppi con soli NA senza warning)
  gr <- .make_groups(data, stratifications)
  st <- t(vapply(gr$rows, function(r) {
    x <- data[[variable]][r]; x <- x[!is.na(x)]
    c(length(r), length(x),
      if (length(x)) c(mean(x), if (length(x) > 1) stats::sd(x) else NA, min(x), max(x))
      else rep(NA_real_, 4))
  }, numeric(6)))
  diagnostics <- cbind(gr$keys, data.frame(n_total = as.integer(st[, 1]), n_non_na = as.integer(st[, 2]),
                                           mean_val = st[, 3], sd_val = st[, 4],
                                           min_val = st[, 5], max_val = st[, 6]))
  diagnostics$zero_sd <- is.na(diagnostics$sd_val) | diagnostics$sd_val == 0
  diagnostics$insufficient_data <- diagnostics$n_non_na < min_group_size
  diagnostics$min_eq_max <- !is.na(diagnostics$min_val) & diagnostics$min_val == diagnostics$max_val
  diagnostics$issues <- with(diagnostics, ifelse(
    insufficient_data & n_non_na == 0, "Solo valori NA",
    ifelse(insufficient_data, paste0("Dati insufficienti (n = ", n_non_na, ")"),
           ifelse(zero_sd, "Deviazione standard zero o NA",
                  ifelse(min_eq_max, "min == max (problema per uniforme)", "Nessun problema")))))
  diagnostics$recommendation <- with(diagnostics, ifelse(
    insufficient_data & n_non_na == 0, "Gruppo senza dati validi",
    ifelse(insufficient_data, "Aumenta min_group_size o usa handle_small_groups = 'global'/'pool'",
           ifelse(zero_sd, "Usa min_sd nei parametri o cambia distribuzione",
                  ifelse(min_eq_max, "Usa distribuzione normale invece di uniforme", "OK")))))

  # Riepilogo
  cat("=== DIAGNOSTICA PROBLEMI CAMPIONAMENTO ===\n")
  cat(sprintf("Variabile analizzata: %s\n", variable))
  cat(sprintf("Stratificazioni: %s\n", paste(stratifications, collapse = ", ")))
  cat(sprintf("Minimo osservazioni per gruppo: %d\n", min_group_size))
  cat(sprintf("Numero gruppi totali: %d\n", nrow(diagnostics)))

  problem_groups <- diagnostics[diagnostics$issues != "Nessun problema", , drop = FALSE]

  if (nrow(problem_groups) > 0) {
    cat(sprintf("\nGRUPPI CON PROBLEMI (%d):\n", nrow(problem_groups)))
    
    # Mostra i gruppi problematici in formato tabellare
    print(problem_groups[, c(stratifications, "n_total", "n_non_na", "issues",
                             "recommendation")], row.names = FALSE)
    
    cat("\nRIEPILOGO PROBLEMI:\n")
    print(sort(table(problem_groups$issues), decreasing = TRUE))
    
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
    cat("\nNessun problema rilevato in nessun gruppo.\n")
    cat("I dati sono adatti per il campionamento stratificato.\n")
  }

  cat("========================================\n")

  class(diagnostics) <- c("dfResample_diagnostics", "data.frame")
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
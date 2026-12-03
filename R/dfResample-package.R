#' dfResample: Advanced Stratified Resampling for Data Frames
#'
#' The dfResample package provides stratified resampling methods for data
#' frames with several probability distributions (normal, Student t,
#' uniform), multivariate sampling that keeps the correlation between
#' variables, maximum-likelihood fitting and bootstrap.
#'
#' @section Main Functions:
#' \itemize{
#'   \item \code{\link{campionamento_stratificato}}: stratified resampling of a single variable
#'   \item \code{\link{campionamento_multivariato}}: multivariate stratified resampling
#'   \item \code{\link{campionamento_avanzato}}: moments, maximum likelihood or bootstrap
#'   \item \code{\link{campionamento_stratificato_semplice}}, \code{\link{bootstrap_stratificato}}: stratified bootstrap of rows
#'   \item \code{\link{visualizza_distribuzioni}}: original vs resampled distributions
#'   \item \code{\link{campionamento_gerarchico}}: hierarchical Bayesian resampling (empirical Bayes or Stan)
#'   \item \code{\link{diagnose_sampling_issues}}: groups that cannot be resampled well
#' }
#'
#' @seealso \url{https://github.com/alfcrisci/dfResample}
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data
#' @importFrom MASS mvrnorm fitdistr
#' @importFrom stats complete.cases median rnorm rt runif sd
NULL

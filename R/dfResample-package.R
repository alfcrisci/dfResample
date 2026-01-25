#' dfResample: Advanced Stratified Resampling for Data Frames
#'
#' The dfResample package provides advanced stratified resampling methods
#' for data frames with support for multiple probability distributions
#' (normal, t-student, uniform). It includes multivariate sampling with
#' correlation preservation and bootstrap techniques.
#'
#' @section Main Functions:
#' \itemize{
#'   \item \code{\link{campionamento_stratificato}}: Stratified resampling of a single variable
#'   \item \code{\link{campionamento_multivariato}}: Multivariate stratified resampling
#'   \item \code{\link{campionamento_avanzato}}: Advanced resampling with parametric fitting
#'   \item \code{\link{visualizza_distribuzioni}}: Visualization of original vs resampled distributions
#'   \item \code{\link{diagnose_sampling_issues}}: Diagnose potential sampling issues
#' }
#'
#' @section Authors:
#' \itemize{
#'   \item Alfonso Crisci
#'   \item Stefania Truschi
#' }
#'
#' @seealso
#' Useful links:
#' \itemize{
#'   \item \url{https://github.com/your-username/dfResample}
#'   \item Report bugs at \url{https://github.com/your-username/dfResample/issues}
#' }
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom dplyr across all_of group_by group_modify mutate select summarise ungroup reframe
#' @importFrom tidyr unnest
#' @importFrom purrr map
#' @importFrom MASS mvrnorm
#' @importFrom ggplot2 aes facet_grid geom_density ggplot labs theme_minimal
#' @importFrom stats complete.cases median rnorm rt runif sd
#' @importFrom moments kurtosis
#' @importFrom fitdistrplus fitdist
NULL
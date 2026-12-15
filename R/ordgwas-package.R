#' @keywords internal
"_PACKAGE"

#' @useDynLib ordgwas, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom MASS polr
#' @importFrom stats lm.fit median p.adjust plogis pnorm qchisq qlogis reformulate rnorm runif sd
NULL

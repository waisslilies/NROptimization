#' Newton-Raphson Optimization
#'
#' @description Implements the Newton-Raphson method to find the root of a function.
#'
#' @param f A function for which the root is to be found.
#' @param f_prime The derivative of the function.
#' @param x0 Initial guess.
#' @param tol Tolerance level for convergence (default: 1e-6).
#' @param max_iter Maximum number of iterations (default: 100).
#'
#' @return Returns the estimated root of the function.
#' @export
#'
#' @examples
#' f <- function(x) x^2 - 4
#' f_prime <- function(x) 2 * x
#' newton_raphson(f, f_prime, x0 = 1)

newton_raphson <- function(f, f_prime, x0, tol = 1e-6, max_iter = 100) {
  x <- x0
  for (i in 1:max_iter) {
    fx  <- f(x)
    dfx <- f_prime(x)
    if (abs(dfx) < tol) {
      stop("Derivative is too small, method fails.")
    }
    x_new <- x - fx / dfx
    if (abs(x_new - x) < tol) {
      return(x_new)
    }
    x <- x_new
  }
  stop("Maximum iterations reached without convergence.")
}

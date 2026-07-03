#' Simulate Survival Data
#'
#' Generates synthetic survival data from the data-generating process described
#' in Section 7 of Xu et al. (2026). Supports both low- and high-dimensional
#' covariate settings under covariance cases (C1) and (C2), using the default
#' parameter values from the original implementation.
#'
#' @param n Integer. Number of observations.
#' @param p Integer. Total number of covariates. The first 10 covariates are
#'   active (non-zero coefficients); the remainder are noise.
#' @param case Character. Covariance case: \code{"c1"} (equal variances,
#'   correctly specified propensity score model) or \code{"c2"} (unequal
#'   variances, misspecified propensity score model). Default \code{"c1"}.
#' @param seed Integer or \code{NULL}. Random seed passed to \code{set.seed()}
#'   before data generation. Default \code{NULL} (no seed set).
#'
#' @return A data frame with \code{n} rows and \code{p + 3} columns:
#'   \describe{
#'     \item{Y}{Observed time on the discretized scale used in Section 7 of
#'     Xu et al. (2026). Let \eqn{\tilde U} and \eqn{\tilde C} denote the
#'     continuous latent event and censoring times, and let
#'     \eqn{\tilde Y = \min(\tilde U, \tilde C)}. For events
#'     (\code{Delta = 1}), \code{Y} is
#'     \eqn{\lceil 100\tilde Y\rceil}. Because \eqn{\tilde Y} is continuous,
#'     the ceiling operator maps \eqn{100\tilde Y} to an integer-valued interval
#'     index corresponding to intervals of length 0.01. For censored
#'     observations (\code{Delta = 0}), \code{Y} is
#'     \eqn{\lceil 100\tilde Y\rceil + 0.5}. The \eqn{+0.5} shift distinguishes
#'     censored times from event times at the same discretized integer value.}
#'     \item{Delta}{Non-censoring indicator (1 = event observed, 0 = censored).}
#'     \item{A}{Binary treatment indicator (1 = treated, 0 = control).}
#'     \item{\code{X1}, \ldots, \code{Xp}}{Covariate columns (\eqn{p} total;
#'     the first 10 are active with nonzero outcome regression coefficients).}
#'   }
#'
#' @details
#' The first 10 active covariates follow a truncated multivariate normal
#' distribution with treatment-dependent mean (\eqn{\pm 0.25/10}) and
#' covariance structure depending on \code{case}:
#' \describe{
#'   \item{(C1)}{Equal covariances for both groups:
#'     \eqn{\Sigma_0 = \Sigma_1 = \frac{1}{10}(0.5^{|i-j|})_{i,j=1,\ldots,10}}.
#'     The propensity score model with linear covariates is correctly specified.}
#'   \item{(C2)}{Unequal covariances:
#'     \eqn{\Sigma_1 = \frac{2}{30}(0.5^{|i-j|})} for the treated group and
#'     \eqn{\Sigma_0 = \frac{4}{30}(0.5^{|i-j|})} for the control group.
#'     The propensity score model with linear covariates is misspecified.}
#' }
#' Covariates are truncated element-wise to
#' \eqn{(-2.5/\sqrt{10},\, 2.5/\sqrt{10})}. The remaining \eqn{p - 10}
#' covariates are independent standard normal noise. The outcome regression
#' coefficient vector \eqn{b} has first 10 entries equal to 0.5 and remaining
#' entries equal to 0.
#'
#' Let \eqn{\eta = X^\top b}. The continuous latent event time
#' \eqn{\tilde U} is generated from a Weibull distribution with scale
#' \eqn{\exp(\eta)} and treatment-specific shape: shape 1 for treated
#' observations (\code{A = 1}) and shape 2 for control observations
#' (\code{A = 0}). The continuous censoring time \eqn{\tilde C} is generated as
#' \eqn{\mathrm{Uniform}(0,4)} for treated observations and as
#' \eqn{4B}, where \eqn{B \sim \mathrm{Beta}(2,2)}, for control observations.
#' Then \eqn{\tilde Y = \min(\tilde U, \tilde C)}, and \code{Delta} is the
#' indicator \eqn{1\{\tilde U \le \tilde C\}}.
#'
#' The dataset \code{\link{simdata}} included in this package was generated
#' with:
#' \preformatted{
#'   simu.data(n = 1000, p = 200, case = "c1", seed = 456)  # simdata
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @examples
#' dat <- simu.data(n = 200, p = 10, case = "c1", seed = 1)
#' dim(dat)
#' head(dat[, 1:5])
#'
#' @importFrom mvtnorm rmvnorm
#' @importFrom tmvtnorm rtmvnorm
#' @importFrom stats rbinom rweibull runif rbeta setNames
#' @export
simu.data <- function(n, p, case = "c1", seed = NULL) {
  if (p < 10) stop("p should be no less than 10.")
  case <- match.arg(case, c("c1", "c2"))
  if (!is.null(seed)) set.seed(seed)
  np <- 10 # active covariates
  b <- c(rep(0.5, np), rep(0, p - np)) # outcome regression coefficients
  a <- 2.5 / sqrt(np) # element-wise truncated interval[-a, a]
  mu <- 1 / 4 # mean shift parameter

  meanx  <- mu / np # conditional mean of X given A
  sig <- 1 # scale parameter under (C1)
  sig    <- sig / sqrt(np)
  sigma1 <- sqrt(2/3); sigma0 <- sqrt(4/3) # scales under (C2)
  sigma1 <- sigma1 / sqrt(np)
  sigma0 <- sigma0 / sqrt(np)

  if (case == "c1") {
    Sigma1 <- matrix(NA, np, np)
    for (i in 1:np) Sigma1[i, ] <- sig^2 * (0.5^abs(i - 1:np))
    Sigma0 <- Sigma1
  } else {
    Sigma1 <- matrix(NA, np, np)
    for (i in 1:np) Sigma1[i, ] <- sigma1^2 * (0.5^abs(i - 1:np))
    Sigma0 <- matrix(NA, np, np)
    for (i in 1:np) Sigma0[i, ] <- sigma0^2 * (0.5^abs(i - 1:np))
  }

  d  <- rbinom(n, size = 1, prob = 0.5)
  n1 <- sum(d);  n0 <- n - n1
  x  <- matrix(NA, n, p)
  x[d == 1, 1:np] <- rtmvnorm(n1, mean = rep( meanx, np), sigma = Sigma1,
                              lower = rep(-a, np), upper = rep(a, np))
  x[d == 0, 1:np] <- rtmvnorm(n0, mean = rep(-meanx, np), sigma = Sigma0,
                              lower = rep(-a, np), upper = rep(a, np))
  eta <- drop(x[, 1:np] %*% b[1:np])
  if (p > np) x[, (np + 1):p] <- rmvnorm(n, mean = rep(0, p - np))

  y <- rep(NA, n) # continuous event time, i.e., \tilde{U}
  y[d == 1]  <- rweibull(n1, shape = 1, scale = exp(eta[d == 1]))
  y[d == 0]  <- rweibull(n0, shape = 2, scale = exp(eta[d == 0]))
  ci <- rep(NA, n) # continuous censoring variable
  ci[d == 1] <- runif(n1, min = 0, max = 4)
  ci[d == 0] <- 4 * rbeta(n0, shape1 = 2, shape2 = 2)
  # continuous observed Y
  yc <- pmin(y, ci)
  # non-censoring indicator, i.e., Delta.
  yb <- y <= ci
  # yc2 is discretized observed Y
  yc <- ceiling(100 *yc)
  yc2 <- yc + 0.5 * (1 - yb) # censored time shifted up by .5

  out <- data.frame(Y = yc2, Delta = as.integer(yb), A = as.integer(d))
  out <- cbind(out, setNames(as.data.frame(x), paste0("X", seq_len(p))))
  return(out)
}

#' Non-Regularized Generalized Linear Model
#'
#' Fits a weighted generalized linear model (GLM) without regularization,
#' using either a Gaussian loss (linear regression), maximum likelihood
#' logistic loss, or calibrated loss.
#' 
#' @details
#' Least squares estimation is implemented by calling lm for continuous responses (loss="gaus"). 
#' For binary responses, maximum likelihood estimation (loss="ml") or calibrated estimation (loss="cal") 
#' are implemented by using a trust-region algorithm in the R package trust to minimize the likelihood loss or calibration loss.
#' This differs from the \pkg{RCAL} implementation, where \code{loss = "ml"} was fit using \code{glm()}.
#'
#' @param y A numeric response vector of length \eqn{n}. Binary (0/1) for
#'   logistic regression, or continuous for linear regression.
#' @param x A numeric matrix of covariates with dimensions \eqn{n \times p}
#'   (excluding intercept).
#' @param iw A numeric vector of positive weights of length \eqn{n}.
#'   If \code{NULL}, equal weights are used. Otherwise, the weights are
#'   normalized to have mean 1.
#' @param loss A character string specifying the loss function: \code{"gaus"}
#'   for linear regression, \code{"ml"} for logistic MLE, or \code{"cal"} for
#'   calibrated logistic loss. Default \code{"cal"}.
#' @param init Optional initial coefficient vector (including intercept).
#'   If \code{NULL}, initialized via weighted least squares.
#'
#' @return A list with components:
#' \describe{
#'   \item{coef}{Estimated coefficient vector (intercept first), length \eqn{p+1}.}
#'   \item{fit}{Fitted values: on the linear scale for \code{loss = "gaus"}, or on the probability scale for \code{loss = "ml"} or \code{loss = "cal"}.}
#'   \item{conv}{Convergence indicator from the \code{\link[trust]{trust}} optimizer.}
#' }
#'
#' @examples
#' data(simdata)
#' x <- simdata[, paste0("X", 1:10)]
#' x <- scale(x)
#' tr <- simdata[, "A"]
#' out <- glm.nreg(tr, x, loss="cal")
#' out
#'
#' @references
#' Tan, Z. (2020). Regularized calibrated estimation of propensity scores with
#' model misspecification and high-dimensional data. \emph{Biometrika}, 107,
#' 137--158.
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#' 
#' @export
glm.nreg <- function(y, x, iw = NULL, loss="cal", init=NULL) {

  if (is.null(iw)) {
    iw <- rep(1, length(y))
  } else {
    iw <- iw / mean(iw)
  }

  x <- cbind(rep(1, length(y)), x)

  if (is.null(init))
    init <- lm(y ~ -1 + x, weights = iw)$coef

  if (loss == "gaus") {
    solv <- lm(y ~ -1 + x, weights = iw)
    coef <- solv$coef
    solv$conv <- 1
  } else if (loss == "ml") {
    solv <- trust(loss.logit, parinit = init, rinit = 1, rmax = 100,
                  iterlim = 10000, y = y, x = x, iw = iw)
    coef <- solv$argument
  } else {
    solv <- trust(loss.cal, parinit = init, rinit = 1, rmax = 100,
                  iterlim = 10000, tr = y, x = x, iw = iw)
    coef <- solv$argument
  }

  fit <- if (loss == "gaus") as.vector(x %*% coef) else expit(as.vector(x %*% coef))

  list(coef = coef, fit = fit, conv = solv$conv)
}

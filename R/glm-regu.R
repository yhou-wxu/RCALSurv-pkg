################################################################################
# Regularized GLM fitting - unified wrappers with speed_up option
################################################################################

# Internal helpers ported from \pkg{RCAL}

#' Round Up to a Given Number of Significant Digits
#'
#' Internal helper that rounds a numeric value upward rather than using the
#' default behavior of \code{signif()}, which may round down.
#'
#' @param x A numeric vector.
#' @param digits Integer. Number of significant digits. Default \code{3}.
#'
#' @return A numeric vector of rounded values.
#'
#' @keywords internal
#' @noRd
my.signif <- function(x, digits = 3) {
  y <- signif(x, digits)
  ifelse(x <= y, y, y + 10^n.signif(abs(x - y)))
}

#' Determine the Order of Magnitude of a Positive Number
#'
#' Internal helper used by \code{my.signif()} to determine the decimal scale of
#' a positive number.
#'
#' @param x A positive numeric value.
#'
#' @return An integer giving the order of magnitude of \code{x}.
#'
#' @keywords internal
#' @noRd
n.signif <- function(x) {
  if (x >= 1) {
    i <- 1
    while (x >= 10^i) i <- i + 1
  } else {
    i <- 0
    while (x < 10^(i - 1)) i <- i - 1
  }
  i
}

#' Construct a Regularization Sequence
#'
#' Internal helper that constructs a geometric sequence of regularization
#' parameters for regularized GLM fitting.
#'
#' @param y A numeric response vector.
#' @param x A numeric covariate matrix.
#' @param iw A numeric vector of observation weights.
#' @param nrho Integer. Number of regularization parameters.
#' @param loss Character. Loss function name: \code{"gaus"}, \code{"ml"}, or
#'   \code{"cal"}.
#' @param tune.fac Numeric. Geometric decay factor. Default \code{0.5}.
#'
#' @return A numeric vector of regularization parameters.
#'
#' @keywords internal
#' @noRd
rhoseq <- function(y, x, iw, nrho, loss, tune.fac = 0.5) {
  ybar <- mean(iw * y)
  if (loss == "gaus" || loss == "ml") {
    rho.max <- abs(apply(iw * (y - ybar) * x, 2, mean))
  } else {
    rho.max <- abs(apply(iw * (y / ybar - 1) * x, 2, mean))
  }
  rho.max0 <- my.signif(max(rho.max), digits = 3)
  rho.seq <- tune.fac^seq(nrho - 1, 0, -1) * rho.max0
  signif(rho.seq, digits = 3)
}

#' Fit a Regularized Generalized Linear Model
#'
#' Internal helper that fits a regularized GLM at a fixed
#' regularization level. The algorithm is similar as in \pkg{RCAL}, in which
#' the active set algorithm is used to solve regularized weighted least square,
#' which is time-consuming. To reduce time, this function use the 
#' \pkg{glmnet} coordinate-descent solver.
#'
#' @param y A numeric response vector.
#' @param x A numeric covariate matrix without an intercept column.
#' @param iw Optional numeric vector of observation weights.
#' @param loss Character. Loss function name: \code{"gaus"}, \code{"ml"}, or
#'   \code{"cal"}.
#' @param init Optional initial coefficient vector including intercept.
#' @param rhos Numeric scalar regularization parameter.
#' @param test Optional integer index vector identifying test observations.
#' @param offs Optional numeric offset vector.
#' @param n.iter Integer. Maximum number of outer iterations. Default
#'   \code{100}.
#' @param eps Numeric. Convergence tolerance. Default \code{1e-6}.
#' @param bt.lim Integer. Maximum number of backtracking steps. Default
#'   \code{3}.
#'
#' @return A list containing fitted coefficients, fitted values, convergence
#'   information, objective values, and optional test-set quantities.
#'
#' @references
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @keywords internal
#' @noRd
glm.regu.new.internal <- function(y, x, iw = NULL, loss = "cal", init = NULL,
                                   rhos, test = NULL, offs = NULL,
                                   n.iter = 100, eps = 1e-6, bt.lim = 3) {
  n <- dim(x)[1]
  p <- dim(x)[2]


  if (is.null(iw)) {
    iw <- rep(1, n)
  } else {
    iw <- iw / mean(iw)
  }
  if (is.null(offs)) offs <- rep(0, n)

  if (!is.null(test)) {
    y.test <- y[test]
    x.test <- x[test, ]
    offs.test <- offs[test]
    iw.test <- iw[test]
    y <- y[-test]
    x <- x[-test, ]
    offs <- offs[-test]
    iw <- iw[-test] / mean(iw[-test])
    n <- dim(x)[1]
  }
  obj.test <- NULL
  fit.test <- NULL
  eta.test <- NULL

  xbar <- apply(iw * x, 2, mean)
  x.til <- x - rep(xbar, each = n)
  if (!is.null(test))
    x.til.test <- x.test - rep(xbar, each = length(test))

  if (loss == "gaus") {
    if (is.null(init)) {
      bets <- rep(0, p)
    } else {
      bets <- init[-1]
    }
    y.til <- y - offs
    ybar <- mean(iw * y.til)
    y.til <- y.til - ybar
    out.asd <- glmnet::glmnet(x.til, y.til, family = "gaussian",
                              weights = iw, lambda = rhos,
                              intercept = FALSE, standardize = FALSE)
    bets <- out.asd$beta[, 1]
    inter0 <- sum(xbar * bets)
    inter <- ybar - inter0
    eta.til <- c(x.til %*% bets)
    eta <- offs + ybar + eta.til
    fit <- eta
    obj.train <- mean(iw * (y - fit)^2) / 2
    pen <- sum(rhos * abs(bets))
    obj <- obj.train + pen
    if (!is.null(test)) {
      eta.test <- offs.test + ybar + c(x.til.test %*% bets)
      fit.test <- eta.test
      obj.test <- mean(iw.test * (y.test - fit.test)^2) / 2
    }
    taus <- apply(iw * (y - fit) * x.til, 2, mean)
    list(iter = 1, conv = 1, inter = inter, bet = bets, fit = fit, eta = eta,
         tau = ifelse(rhos > 0, taus / rhos, taus), obj.train = obj.train,
         pen = pen, obj = obj, fit.test = fit.test, eta.test = eta.test,
         obj.test = obj.test)

  } else if (loss == "ml") {
    ybar <- mean(iw * y)
    if (is.null(init)) {
      bets <- rep(0, p)
      inter <- log(ybar / (1 - ybar))
    } else {
      inter <- init[1]
      bets <- init[-1]
    }
    bt <- 0
    w0 <- 1 / 4
    inter0 <- sum(xbar * bets)
    inter <- inter + inter0
    eta.til <- c(x.til %*% bets)
    eta <- offs + inter + eta.til
    fit <- expit(eta)
    obj.train <- mean(iw * (-log(fit) + eta * (1 - y)))
    pen <- sum(rhos * abs(bets))
    obj <- obj.train + pen
    conv <- 0
    i <- 2
    while (i <= n.iter && conv <= 0 && bt <= bt.lim) {
      bets.old <- bets
      eta.old <- eta
      fit.old <- fit
      if (conv >= 0) wt <- rep(w0, n)
      y.til <- eta + (y - fit) / wt - offs
      ywbar <- mean(iw * y.til * wt) / mean(iw * wt)
      y.til <- y.til - ywbar
      out.asd <- glmnet::glmnet(x.til, y.til, family = "gaussian",
                                weights = iw, lambda = rhos / wt[1],
                                intercept = FALSE, standardize = FALSE)
      bets <- out.asd$beta[, 1]
      inter0 <- sum(xbar * bets)
      inter <- ywbar - inter0
      eta.til <- c(x.til %*% bets)
      eta <- offs + ywbar + eta.til
      fit <- expit(eta)
      obj.train <- mean(iw * (-log(fit) + eta * (1 - y)))
      pen <- sum(rhos * abs(bets))
      obj <- c(obj, obj.train + pen)
      taus <- apply(iw * (y - fit) * x.til, 2, mean)
      if (obj[i - 1] - obj[i] < -1e-6) {
        conv <- -1
        wt <- wt * 2
        bt <- bt + 1
        if (i + 1 <= n.iter && bt <= bt.lim) {
          obj <- c(obj[-i], obj[i - 1])
          bets <- bets.old
          eta <- eta.old
          fit <- fit.old
        }
      } else {
        conv <- 0
        if (obj[i - 1] - obj[i] < eps) conv <- 1
      }
      i <- i + 1
    }
    if (!is.null(test)) {
      eta.test <- offs.test + ywbar + c(x.til.test %*% bets)
      fit.test <- expit(eta.test)
      obj.test <- mean(iw.test * (-log(fit.test) + eta.test * (1 - y.test)))
    }
    list(iter = i - 1, conv = conv, inter = inter, bet = bets, fit = fit, eta = eta,
         tau = ifelse(rhos > 0, taus / rhos, taus), obj.train = obj.train,
         pen = pen, obj = obj[i - 1], fit.test = fit.test, eta.test = eta.test,
         obj.test = obj.test)

  } else {
    # calibration loss
    ybar <- mean(iw * y)
    if (is.null(init)) {
      bets <- rep(0, p)
      inter <- log(ybar / (1 - ybar))
    } else {
      inter <- init[1]
      bets <- init[-1]
    }
    bt <- 0
    w0 <- 1
    inter0 <- sum(xbar * bets)
    inter <- inter + inter0
    eta.til <- c(x.til %*% bets)
    eta <- offs + inter + eta.til
    fit <- expit(eta)
    obj.train <- mean(iw * ifelse(y, exp(-eta), eta))
    pen <- sum(rhos * abs(bets))
    obj <- obj.train + pen
    conv <- 0
    i <- 2
    while (i <= n.iter && conv <= 0 && bt <= bt.lim) {
      bets.old <- bets
      eta.old <- eta
      fit.old <- fit
      if (conv >= 0) wt <- rep(w0, n)
      y.til <- eta + ifelse(y, 1 / fit - 1, -1) / wt - offs
      ywbar <- mean(iw * y.til * wt) / mean(iw * wt)
      y.til <- y.til - ywbar
      out.asd <- glmnet::glmnet(x.til, y.til, family = "gaussian",
                                weights = iw, lambda = rhos / wt[1],
                                intercept = FALSE, standardize = FALSE)
      bets <- out.asd$beta[, 1]
      inter0 <- sum(xbar * bets)
      inter <- ywbar - inter0
      eta.til <- c(x.til %*% bets)
      eta <- offs + ywbar + eta.til
      fit <- expit(eta)
      obj.train <- mean(iw * ifelse(y, exp(-eta), eta))
      pen <- sum(rhos * abs(bets))
      obj <- c(obj, obj.train + pen)
      taus <- apply(iw * (y / fit - 1) * x.til, 2, mean)
      if (obj[i - 1] - obj[i] < -1e-6) {
        conv <- -1
        wt <- wt * 2
        bt <- bt + 1
        if (i + 1 <= n.iter && bt <= bt.lim) {
          obj <- c(obj[-i], obj[i - 1])
          bets <- bets.old
          eta <- eta.old
          fit <- fit.old
        }
      } else {
        conv <- 0
        if (obj[i - 1] - obj[i] < eps) conv <- 1
      }
      i <- i + 1
    }
    if (!is.null(test)) {
      eta.test <- offs.test + ywbar + c(x.til.test %*% bets)
      fit.test <- expit(eta.test)
      obj.test <- mean(iw.test * ifelse(y.test, exp(-eta.test), eta.test))
    }
    list(iter = i - 1, conv = conv, inter = inter, bet = bets, fit = fit, eta = eta,
         tau = ifelse(rhos > 0, taus / rhos, taus), obj.train = obj.train,
         pen = pen, obj = obj[i - 1], fit.test = fit.test, eta.test = eta.test,
         obj.test = obj.test)
  }
}


#' Cross-Validate a Regularized Generalized Linear Model
#'
#' Internal helper that performs cross-validation over a sequence
#' of regularization parameters using \code{glm.regu.new.internal()}.
#'
#' @param fold Integer. Number of folds.
#' @param nrho Optional integer. Number of regularization parameters when
#'   \code{rho.seq} is not supplied.
#' @param rho.seq Optional numeric vector of regularization parameters.
#' @param y A numeric response vector.
#' @param x A numeric covariate matrix without an intercept column.
#' @param iw Optional numeric vector of observation weights.
#' @param loss Character. Loss function name: \code{"gaus"}, \code{"ml"}, or
#'   \code{"cal"}.
#' @param n.iter Integer. Maximum number of outer iterations. Default
#'   \code{100}.
#' @param eps Numeric. Convergence tolerance. Default \code{1e-6}.
#' @param tune.fac Numeric. Geometric decay factor used when constructing
#'   \code{rho.seq}. Default \code{0.5}.
#' @param tune.cut Logical. Whether to stop smaller-\code{rho} fits after
#'   non-convergence. Default \code{TRUE}.
#' @param permut Optional integer permutation vector for fold assignment.
#'
#' @return A list containing the cross-validation permutation, regularization
#'   sequence, convergence indicators, average/standard-error CV loss, selected
#'   regularization parameters, and fitted coefficients and values for the
#'   selected models.
#'
#' @references
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @keywords internal
#' @noRd
glm.regu.cv.new.internal <- function(fold, nrho = NULL, rho.seq = NULL, y, x,
                                      iw = NULL, loss = "cal", n.iter = 100,
                                      eps = 1e-6, tune.fac = 0.5,
                                      tune.cut = TRUE, permut = NULL) {
  n <- dim(x)[1]
  p <- dim(x)[2]

  if (is.null(iw)) {
    iw <- rep(1, n)
  } else {
    iw <- iw / mean(iw)
  }
  ybar <- mean(iw * y)
  if (loss == "gaus" || loss == "ml") {
    rho.max <- abs(apply(iw * (y - ybar) * x, 2, mean))
  } else {
    rho.max <- abs(apply(iw * (y / ybar - 1) * x, 2, mean))
  }
  cyc.seq <- order(rho.max, decreasing = TRUE)
  if (is.null(rho.seq)) {
    if (is.null(nrho)) stop("Error: nrho needs to be specified when rho.seq is not!")
    rho.max0 <- my.signif(rho.max[cyc.seq[1]], digits = 3)
    rho.seq <- tune.fac^seq(nrho - 1, 0, -1) * rho.max0
    rho.seq <- signif(rho.seq, digits = 3)
  }
  nrho <- length(rho.seq)
  if (is.null(permut)) permut <- sample(1:n)
  n.test <- n / fold
  err <- matrix(NA, nrow = nrho, ncol = fold)
  iter <- matrix(NA, nrow = nrho, ncol = fold)
  nz <- matrix(NA, nrow = nrho, ncol = fold)
  non.conv <- rep(0, nrho)

  for (j in 1:fold) {
    id.test <- (j - 1) * n.test + 1:n.test
    test <- permut[id.test]
    wi.fits.i1 <- NULL
    for (i1 in nrho:1) {
      if (!non.conv[i1]) {
        rhos <- rho.seq[i1]
        if (is.null(wi.fits.i1)) {
          out.regu <- glm.regu.new.internal(y, x, iw, loss, init = NULL,
                                            rhos, test, n.iter = n.iter, eps = eps)
        } else {
          out.regu <- glm.regu.new.internal(y, x, iw, loss,
                                            init = c(wi.fits.i1$inter, wi.fits.i1$bet),
                                            rhos, test, n.iter = n.iter, eps = eps)
        }
        if (out.regu$conv <= 0) {
          if (tune.cut == 1) {
            non.conv[1:i1] <- 1 - out.regu$conv
          } else {
            non.conv[i1] <- 1 - out.regu$conv
          }
        } else {
          wi.fits.i1 <- out.regu
          err[i1, j] <- out.regu$obj.test
          iter[i1, j] <- out.regu$iter
          nz[i1, j] <- sum(out.regu$bet != 0)
        }
      }
    }
  }

  err.ave <- apply(err, 1, mean)
  err.sd <- apply(err, 1, sd) / sqrt(fold)
  nz.all <- rep(NA, nrho)
  sel <- which.min(err.ave)
  sel <- c(sel, max(which(err.ave <= err.ave[sel] + err.sd[sel])))
  n.sel <- 2
  sel.bet.all <- matrix(NA, 1 + p, n.sel)
  sel.fit.all <- matrix(NA, n, n.sel)
  wi.fits.i1 <- NULL

  for (i1 in nrho:1) {
    sel.lab <- i1 - sel == 0
    if (any(sel.lab)) {
      rhos <- rho.seq[i1]
      if (is.null(wi.fits.i1)) {
        out.regu <- glm.regu.new.internal(y, x, iw, loss, init = NULL,
                                          rhos, test = NULL, n.iter = n.iter, eps = eps)
      } else {
        out.regu <- glm.regu.new.internal(y, x, iw, loss,
                                          init = c(wi.fits.i1$inter, wi.fits.i1$bet),
                                          rhos, test = NULL, n.iter = n.iter, eps = eps)
      }
      if (out.regu$conv <= 0) {
        warning("Warning: conv<=0 for selected rho with the entire data")
      } else {
        wi.fits.i1 <- out.regu
        nz.all[i1] <- sum(out.regu$bet != 0)
        sel.bet.all[, sel.lab] <- c(out.regu$inter, out.regu$bet)
        sel.fit.all[, sel.lab] <- out.regu$fit
      }
    }
  }

  list(permut = permut, rho = rho.seq, non.conv = non.conv,
       err.ave = err.ave, err.sd = err.sd, sel.rho = rho.seq[sel],
       sel.nz = nz.all[sel], sel.bet = sel.bet.all, sel.fit = sel.fit.all)
}


# ---- Exported wrappers -------------------------------------------------------

#' Regularized Generalized Linear Model
#'
#' Fits a regularized (Lasso-penalized) generalized linear model using either
#' the original active set algorithm from the \pkg{RCAL} package or a faster
#' coordinate descent implementation via \pkg{glmnet}.
#'
#' @details
#' When \code{loss = "cal"}, the regularized calibrated estimation algorithm is
#' based on Tan (2020, Section 4.2). The calibration loss is first approximated
#' quadratically, and Fisher scoring together with MM is then used to convert
#' the problem into a regularized weighted least squares problem. In the
#' original \pkg{RCAL} implementation, this regularized weighted least squares
#' problem is solved by an active set algorithm, which can be time-consuming.
#' If \code{speed_up = TRUE}, this package instead uses \pkg{glmnet}, which
#' applies coordinate descent to solve the same regularized weighted least
#' squares problem.
#'
#' @param y Numeric response vector of length \eqn{n}.
#' @param x Numeric covariate matrix of dimensions \eqn{n \times p} (no intercept).
#' @param iw Optional positive weight vector of length \eqn{n}. Normalized to
#'   mean 1 if supplied.
#' @param loss Character; loss function: \code{"gaus"} (Gaussian), \code{"ml"}
#'   (logistic MLE), or \code{"cal"} (calibrated logistic). Default \code{"cal"}.
#' @param init Optional initial coefficient vector (intercept + \eqn{p} slopes).
#'   If \code{NULL}, initialized at zero slopes.
#' @param rhos Positive scalar or vector of regularization parameter(s).
#' @param test Optional integer index vector for test observations (used in
#'   cross-validation to compute hold-out loss). If \code{NULL}, the full
#'   data are used for fitting.
#' @param offs Optional offset vector of length \eqn{n}. Default zero.
#' @param n.iter Maximum number of outer iterations. Default 100.
#' @param eps Convergence tolerance. Default \code{1e-6}.
#' @param bt.lim Maximum number of back-tracking steps. Default 3.
#' @param speed_up Logical. If \code{TRUE}, uses coordinate descent via
#'   \pkg{glmnet} instead of the active set algorithm from \pkg{RCAL}
#'   (approximately 8.5x faster with numerically equivalent results).
#'   Default \code{FALSE}. Note: \code{speed_up = FALSE} with a scalar
#'   \code{rhos} may fail in \pkg{RCAL}'s active set solver when the solution
#'   is non-sparse; use \code{speed_up = TRUE} for fixed-rho fitting, or
#'   \code{\link{glm.regu.cv}} to select \code{rhos} by cross-validation.
#'
#' @return A list with components (same as \code{RCAL::glm.regu}):
#' \describe{
#'   \item{iter}{Number of outer iterations.}
#'   \item{conv}{Convergence indicator (1 = converged).}
#'   \item{inter}{Estimated intercept.}
#'   \item{bet}{Estimated coefficient vector (length \eqn{p}, no intercept).}
#'   \item{fit}{Fitted values on the natural scale.}
#'   \item{eta}{Linear predictor.}
#'   \item{tau}{Standardized subgradient.}
#'   \item{obj.train}{Training objective value.}
#'   \item{pen}{Penalty term.}
#'   \item{obj}{Total objective (training + penalty).}
#'   \item{fit.test}{Fitted values on test set (if \code{test} supplied).}
#'   \item{eta.test}{Linear predictor on test set.}
#'   \item{obj.test}{Test objective value.}
#' }
#'
#' @references
#' Tan, Z. (2020). Regularized calibrated estimation of propensity scores with
#' model misspecification and high-dimensional data. \emph{Biometrika}, 107,
#' 137--158.
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [glm.regu.cv()] for tuning parameter selection via cross-validation.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:200)]))
#' tr <- simdata[, "A"]
#' out <- glm.regu(tr, x, rhos = 0.05, loss = "cal", speed_up = TRUE)
#' sum(out$bet != 0)   # number of nonzero coefficients
#' }
#'
#' @export
glm.regu <- function(y, x, iw = NULL, loss = "cal", init = NULL, rhos,
                     test = NULL, offs = NULL, n.iter = 100, eps = 1e-6,
                     bt.lim = 3, speed_up = FALSE) {
  if (speed_up) {
    glm.regu.new.internal(y, x, iw, loss, init, rhos, test, offs,
                          n.iter, eps, bt.lim)
  } else {
    RCAL::glm.regu(y = y, x = x, iw = iw, loss = loss, init = init,
                   rhos = rhos, test = test, offs = offs,
                   n.iter = n.iter, eps = eps, bt.lim = bt.lim)
  }
}


#' Cross-Validated Regularized Generalized Linear Model
#'
#' Selects the regularization parameter for a Lasso-penalized GLM using
#' \code{fold}-fold cross-validation, then re-fits on the full data at the
#' selected value(s). Optionally uses a faster glmnet-based solver.
#'
#' @param fold Integer; number of cross-validation folds. Typically 5.
#' @param nrho Integer; number of candidate regularization values on the
#'   automatically constructed grid. Ignored if \code{rho.seq} is supplied.
#' @param rho.seq Optional numeric vector of candidate regularization values.
#'   If \code{NULL}, a grid of length \code{nrho} is constructed automatically.
#' @param y Numeric response vector of length \eqn{n}.
#' @param x Numeric covariate matrix of dimensions \eqn{n \times p} (no intercept).
#' @param iw Optional positive weight vector of length \eqn{n}.
#' @param loss Character; loss function: \code{"gaus"}, \code{"ml"}, or
#'   \code{"cal"}. Default \code{"cal"}.
#' @param n.iter Maximum number of outer iterations per fit. Default 100.
#' @param eps Convergence tolerance. Default \code{1e-6}.
#' @param tune.fac Geometric ratio between consecutive regularization values.
#'   Default 0.5.
#' @param tune.cut Logical. If \code{TRUE}, stop evaluating smaller
#'   regularization values once non-convergence is detected.
#' @param permut Optional integer permutation vector specifying the fold
#'   assignments. If \code{NULL}, a random permutation is drawn.
#' @param speed_up Logical. If \code{TRUE}, uses the \pkg{glmnet}-based solver
#'   (approximately 8.5x faster). Default \code{FALSE}. See the Details section
#'   of \code{\link{glm.regu}} for the algorithmic motivation.
#'
#' @return A list with components (same as \code{RCAL::glm.regu.cv}):
#' \describe{
#'   \item{permut}{Permutation vector used for fold assignment.}
#'   \item{rho}{Full regularization sequence.}
#'   \item{non.conv}{Indicator of non-convergence at each regularization value.}
#'   \item{err.ave}{Average cross-validation error at each regularization value.}
#'   \item{err.sd}{Standard error of CV error.}
#'   \item{sel.rho}{Selected regularization value(s) (minimum and 1-SE rule).}
#'   \item{sel.nz}{Number of nonzero coefficients at selected value(s).}
#'   \item{sel.bet}{Estimated coefficient matrix at selected value(s);
#'     rows are intercept then \eqn{p} slopes, columns correspond to selected
#'     regularization values.}
#'   \item{sel.fit}{Fitted value matrix at selected value(s); rows are
#'     observations, columns are selected values.}
#' }
#'
#' @references
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [glm.regu()] for fitting at a fixed regularization value.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:200)]))
#' tr <- simdata[, "A"]
#' out <- glm.regu.cv(fold = 5, nrho = 10, y = tr, x = x,
#'                    loss = "cal", speed_up = TRUE)
#' out$sel.rho                        # selected regularization values
#' out$sel.nz                         # number of nonzero coefficients
#' }
#'
#' @export
glm.regu.cv <- function(fold, nrho = NULL, rho.seq = NULL, y, x, iw = NULL,
                        loss = "cal", n.iter = 100, eps = 1e-6,
                        tune.fac = 0.5, tune.cut = TRUE, permut = NULL,
                        speed_up = FALSE) {
  if (speed_up) {
    glm.regu.cv.new.internal(fold, nrho, rho.seq, y, x, iw, loss,
                             n.iter, eps, tune.fac, tune.cut, permut)
  } else {
    RCAL::glm.regu.cv(fold = fold, nrho = nrho, rho.seq = rho.seq,
                      y = y, x = x, iw = iw, loss = loss,
                      n.iter = n.iter, eps = eps, tune.fac = tune.fac,
                      tune.cut = tune.cut, permut = permut)
  }
}

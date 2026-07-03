################################################################################
# Internal outcome regression helper
################################################################################

#' Fit the Outcome Regression for \eqn{\nu_{1k}(X)}
#'
#' Internal helper used in log-hazard ratio estimation to fit the outcome
#' regression for the binary pseudo-outcome
#' \eqn{I(Y \ge u_k)} in the treated group and then obtain fitted values for
#' all observations.
#'
#' @param yc A numeric vector of observed event or censoring times.
#' @param tr A binary treatment indicator vector.
#' @param x A numeric covariate matrix without an intercept column.
#' @param out.km A weighted Kaplan-Meier result from \code{sv.km()}.
#' @param out.ps A fitted propensity score object from either
#'   \code{glm.nreg()} or \code{glm.regu.cv()}.
#' @param k Integer. Time-point index in \code{out.km$tab}.
#' @param ploss Character. Loss function used for the propensity score model.
#' @param yloss Character. Loss function used for the outcome regression model.
#' @param penalty Logical. If \code{TRUE}, fit the regularized outcome
#'   regression; otherwise fit the non-regularized version.
#' @param speed_up Logical. If \code{TRUE} and \code{penalty = TRUE}, use the
#'   \pkg{glmnet}-based solver. See the Details section of
#'   \code{\link{glm.regu}} for the algorithmic motivation.
#'
#' @return A numeric vector of fitted outcome regression values for all
#'   observations.
#'
#' @keywords internal
#' @noRd
or.nu <- function(yc, tr, x, out.km, out.ps, k, ploss = "cal", yloss = "ml",
                  penalty = FALSE, speed_up = FALSE) {
  if (penalty) {
    fp <- out.ps$sel.fit[, 1]
  } else {
    fp <- out.ps$fit
  }
  iw.or <- if (ploss == "ml") NULL else 1 / fp[tr == 1] - 1

  y <- rep(NA, length(yc))
  y[tr == 1] <- yc[tr == 1] >= out.km$tab[k, "time"]

  if (penalty) {
    or.regu <- glm.regu.cv(fold = 5, nrho = 21, y = y[tr == 1],
                           x = x[tr == 1, ], iw = iw.or, loss = yloss,
                           speed_up = speed_up)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1])
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1]))
    }
  } else {
    or.nreg <- glm.nreg(y[tr == 1], x[tr == 1, ], iw = iw.or, loss = yloss)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef)
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef))
    }
  }
  return(fo)
}

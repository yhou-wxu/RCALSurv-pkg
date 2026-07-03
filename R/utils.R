################################################################################
# Internal utility functions
################################################################################

#' Logistic Function
#'
#' Computes the logistic transformation of a numeric input.
#'
#' @param x A numeric value or vector.
#'
#' @return A numeric value or vector of the same length as \code{x}, with values
#' between 0 and 1.
#'
#' @keywords internal
#' @noRd
expit <- function(x) {
  1 / (1 + exp(-x))
}

#' Find the Index of the First Element No Less Than a Given Value
#'
#' Given a sorted ascending numeric vector and a threshold value, this function
#' returns the index of the smallest element in the vector that is greater than
#' or equal to the specified value.
#'
#' @param v A numeric vector in ascending order.
#' @param a A numeric value to compare against elements in \code{v}.
#'
#' @return An integer giving the index of the first element in \code{v} that is
#' greater than or equal to \code{a}. Returns \code{NA} if no such element exists.
#'
#' @keywords internal
#' @noRd
findIndex <- function(v, a) {
  indexs <- which(v >= a)
  return(indexs[1])
}

#' Inverse Probability Weighted Estimation of Population Means
#'
#' Implements inverse probability weighted estimation of population means with
#' missing data, given fitted propensity scores.
#'
#' @param y An \eqn{n\times 1} vector of outcomes with missing data.
#' @param tr An \eqn{n\times 1} vector of non-missing indicators, equal to 1 if \code{y} is
#' observed and 0 otherwise.
#' @param fp An \eqn{n\times 1} vector of fitted propensity scores.
#'
#' @return A list with the following elements:
#' \item{influ}, influence function values;
#' \item{est}, the IPW estimator;
#' \item{var}, the estimated variance of the IPW estimator.
#'
#' @keywords internal
#' @noRd
mn.ipw2 <- function(y, tr, fp) {
  n <- length(tr)
  influ <- ifelse(tr == 1, y / fp, 0)
  est <- mean(influ)
  var <- mean((influ - est)^2) / n
  list(influ = influ, est = est, var = var)
}

#' Compute the Working Response for the AIPW Log-Hazard Ratio Estimator
#'
#' Computes the working responses `B1` and `B0` used by the augmented inverse
#' probability weighted estimator of the log-hazard ratio in Xu et al. (2026).
#'
#' @param bet An initial value of the log-hazard ratio.
#' @param W A \eqn{K\times 2} matrix of the IPW estimates for `W1` and `W0`.
#' @param S A \eqn{K\times 2} matrix of the IPW estimates for `S1` and `S0`.
#' @param U1 An \eqn{n\times K} matrix of responses in the IPW estimator for `S1`.
#' @param U0 An \eqn{n\times K} matrix of responses in the IPW estimator for `S0`.
#' @param V1 An \eqn{n\times K} matrix of responses in the IPW estimator for `W1`.
#' @param V0 An \eqn{n\times K} matrix of responses in the IPW estimator for `W0`.
#' @param tr A binary treatment indicator vector, with 1 for treated and 0 for
#' untreated.
#'
#' @return A list with the following elements:
#' \item{B1}{An \eqn{n_1 \times 1} vector of working responses for the treated group.}
#' \item{B0}{An \eqn{n_0 \times 1} vector of working responses for the untreated group.}
#' \item{B1.grad}{An \eqn{n_1 \times 1} vector of gradients of \code{B1} with respect to \eqn{\theta}.}
#' \item{B0.grad}{An \eqn{n_0 \times 1} vector of gradients of \code{B0} with respect to \eqn{\theta}.}
#'
#' @keywords internal
#' @noRd
workingY <- function(bet, W, S, U1, U0, V1, V0, tr) {
  # note that B1 and B0 are not length of n, they are length of n1 and n0
  U1.shift <- cbind(1, U1[tr == 1, -dim(U1)[2]]) # shift U1 by 1 column
  U0.shift <- cbind(1, U0[tr == 0, -dim(U0)[2]]) # shift U0 by 1 column
  S.shift <- rbind(1, S[-dim(S)[1], ])
  q <- 1 - S / S.shift
  betE <- exp(bet)
  theo <- W[, 2] + betE * W[, 1]
  rho2 <- W[, 1] * W[, 2] / theo
  rho3 <- (q[, 1] - betE * q[, 2]) / (theo^2)
  rho4 <- W[, 1] * betE / theo
  rho5 <- betE * q[, 2] / (theo^2)
  
  # working Y for treatment 1
  tmp1 <- (rho2 / S.shift[, 1]) * ((1 - q[, 1]) * t(U1.shift) - t(U1[tr == 1, ]))
  tmp2 <- rho3 * (W[, 2]^2) * t(V1[tr == 1, ])
  B1 <- apply(tmp1 + tmp2, 2, sum)
  # gradient of working Y for treatment 1 w.r.t. beta
  tmp1 <- -tmp1 * rho4
  tmp2 <- -2 * tmp2 * rho4 - rho5 * (W[, 2]^2) * t(V1[tr == 1, ])
  B1.grad <- apply(tmp1 + tmp2, 2, sum)
  # working Y for treatment 0
  tmp1 <- (rho2 / S.shift[, 2]) * ((1 - q[, 2]) * t(U0.shift) - t(U0[tr == 0, ]))
  tmp2 <- rho3 * (W[, 1]^2) * t(V0[tr == 0, ])
  B0 <- apply(tmp1 - tmp2, 2, sum)
  B0 <- betE * B0
  # gradient of working Y for treatment 0 w.r.t. beta
  tmp1 <- -tmp1 * rho4
  tmp2 <- -2 * tmp2 * rho4 - rho5 * (W[, 1]^2) * t(V0[tr == 0, ])
  B0.grad <- apply(tmp1 - tmp2, 2, sum)
  B0.grad <- B0 + betE * B0.grad

  list(B1 = B1, B0 = B0, B1.grad = B1.grad, B0.grad = B0.grad)
}

#' Objective Function for the Weighted Breslow-Peto Estimator
#'
#' Defines the objective function whose gradient corresponds to the estimating
#' equation for the weighted Breslow-Peto estimator of the log-hazard ratio.
#' Augmentation terms can be incorporated for generalized calibration.
#'
#' @param bet An initial value of the log-hazard ratio.
#' @param prH A matrix with two columns of estimated discrete hazard
#'   probabilities at each time point: \code{prH[,1]} for the treated group and
#'   \code{prH[,2} for the control group.
#' @param ns A matrix with two columns: \code{ns[, 1]} contains estimated
#'   \eqn{W_{1k}} values and \code{ns[, 2]} contains estimated \eqn{W_{0k}}
#'   values.
#' @param aug1 An \eqn{n \times 1} vector of augmentation terms for the treated group.
#' @param aug0 An \eqn{n \times 1} vector of augmentation terms for the untreated group.
#'
#' @return A list with:
#' \item{value}{The objective function.}
#' \item{gradient}{The gradient.}
#' \item{hessian}{The hessian.}
#'
#' @keywords internal
#' @noRd
bp.obj <- function(bet, prH, ns, aug1 = 0, aug0 = 0) {
  betE <- exp(bet)
  obs <- ns[, 2] * prH[, 2] + ns[, 1] * prH[, 1]
  theo <- ns[, 2] + betE * ns[, 1]
  theo <- ifelse(theo == 0, NA, theo)

  val <- sum(ns[, 1] * prH[, 1] * bet - obs * log(theo), na.rm = TRUE) - aug1 * bet + aug0 * bet
  grad <- sum(-ns[, 2] * prH[, 2] + obs * (ns[, 2] / theo), na.rm = TRUE) - aug1 + aug0
  hess <- -sum(obs * (ns[, 1] * ns[, 2] * betE / theo^2), na.rm = TRUE)

  list(value = -val, gradient = -grad, hessian = cbind(-hess))
}

#' Construct a Risk Set and Event Table at Discrete Time Points
#'
#' Summarizes the number at risk and number of observed events at each discrete
#' time point based on observed survival data.
#'
#' @param yc A numeric vector of observed event or censoring times, \eqn{Y = \min(U, C)},
#' for the set of individuals being analyzed (e.g., treated group if estimating \eqn{S_{1k}}, untreated group if estimating \eqn{S_{0k}}, or both).
#' @param yb A binary event indicator vector for the same set of individuals as \code{yc},
#' where 1 denotes an observed event (i.e., \eqn{\Delta = 1\{U \leq C\}}), and 0 denotes censoring.
#' @param ti An optional numeric vector specifying the discrete time grid at
#'   which to construct the table. If \code{NULL}, the table is constructed at all
#'   observed event times.
#'
#' @return A matrix with three columns: the discrete time point \eqn{u_k}, 
#' Number of individuals at risk at time \eqn{u_k}, i.e., with \eqn{Y \ge u_k},
#' and Number of observed events (i.e., \eqn{\Delta = 1}) occurring exactly 
#' at time \eqn{u_k}.
#'
#' @keywords internal
#' @noRd
sv.tab <- function(yc, yb, ti = NULL) {
  if (is.null(ti)) {
    tm <- max(yc[yb == 1])
  } else {
    tm <- max(ti)
  }

  tab <- matrix(0, tm, 2)

  for (j in 1:tm) {
    rset <- yc >= j
    rdea <- (yc == j & yb == 1)[rset]
    tab[j, 1] <- sum(rset)
    tab[j, 2] <- sum(rdea)
  }

  tab <- cbind(1:tm, tab)
  colnames(tab) <- c("time", "risk", "death")

  if (is.null(ti)) {
    tab <- tab[tab[, "death"] > 0, ]
  } else {
    tab <- tab[match(ti, tab[, "time"]), ]
  }
  tab
}

#' Weighted Logistic Loss Function
#'
#' Computes the weighted logistic loss, its gradient, and its Hessian.
#'
#' @param gam A numeric vector of coefficients to be optimized.
#' @param y A binary response vector.
#' @param x A numeric matrix of covariates.
#' @param iw A numeric vector of positive observation weights.
#'
#' @return A list containing 
#' \item{value}{The value of the loss function.}
#' \item{gradient}{The gradient.}
#' \item{hessian}{The Hessian matrix.}
#' 
#' @keywords internal
#' @noRd
loss.logit <- function(gam, y, x, iw) {
  n <- dim(x)[1]
  k <- dim(x)[2]

  if (!any(is.na(gam))) {
    w <- as.vector(x %*% gam)
    ew <- exp(-w)
    val <- mean(((1 - y) * w + log(1 + ew)) * iw)
    grad <- apply(-(y - 1 / (1 + ew)) * iw * x, 2, mean)
    hess <- t(x) %*% (1 / ((1 + ew) * (1 + exp(w))) * iw * x) / n
  } else {
    val <- Inf
    grad <- rep(NA, k)
    hess <- matrix(NA, k, k)
  }
  list(value = val, gradient = grad, hessian = hess)
}

#' Calibration Loss Function
#'
#' Computes the calibration loss, its gradient, and its Hessian.
#'
#' @param gam A numeric vector of coefficients to be optimized.
#' @param tr A binary response vector.
#' @param x A numeric matrix of covariates.
#' @param iw A numeric vector of positive observation weights.
#'
#' @return A list containing:
#' \item{value}{The value of the loss function.}
#' \item{gradient}{The gradient.}
#' \item{hessian}{The Hessian matrix.}
#'
#' @keywords internal
#' @noRd
loss.cal <- function(gam, tr, x, iw) {
  n <- dim(x)[1]
  k <- dim(x)[2]

  if (!any(is.na(gam))) {
    w <- as.vector(x %*% gam)
    ew <- exp(-w)
    val <- mean(ifelse(tr, ew, w) * iw)
    grad <- apply(ifelse(tr, -ew, 1) * iw * x, 2, mean)
    hess <- t(x) %*% (ifelse(tr, ew, 0) * iw * x) / n
  } else {
    val <- Inf
    grad <- rep(NA, k)
    hess <- matrix(NA, k, k)
  }
  list(value = val, gradient = grad, hessian = hess)
}

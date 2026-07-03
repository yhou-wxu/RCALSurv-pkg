#' Draw Covariates for Monte Carlo True-Value Computation
#'
#' Internal helper used by \code{simu.true.values()} to generate covariates
#' under the default simulation settings from the original implementation.
#'
#' @param n Integer. Number of observations.
#' @param case Character. Covariance case: \code{"c1"} or \code{"c2"}.
#' @param treatment Integer. Treatment arm indicator, either 0 or 1.
#'
#' @return A list with elements \code{x} and \code{b}.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @keywords internal
#' @noRd
draw_true_covariates <- function(n, case, treatment) {
  np <- 10
  b <- rep(0.5, np)
  a <- 2.5 / sqrt(np)
  mu <- 1 / 4
  meanx <- mu / np
  sig <- 1 / sqrt(np)
  sigma1 <- sqrt(2 / 3) / sqrt(np)
  sigma0 <- sqrt(4 / 3) / sqrt(np)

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

  if (treatment == 1) {
    x <- rtmvnorm(n, mean = rep(meanx, np), sigma = Sigma1,
                  lower = rep(-a, np), upper = rep(a, np))
  } else {
    x <- rtmvnorm(n, mean = rep(-meanx, np), sigma = Sigma0,
                  lower = rep(-a, np), upper = rep(a, np))
  }

  list(x = x, b = b)
}

#' Compute Marginal Survival Probabilities at One Time Point
#'
#' Internal helper used by \code{simu.true.values()}.
#'
#' @param n Integer. Monte Carlo sample size.
#' @param u Numeric. Evaluation time on the continuous scale.
#' @param case Character. Covariance case: \code{"c1"} or \code{"c2"}.
#'
#' @return Numeric vector of length 2 containing \eqn{S_0(u)} and \eqn{S_1(u)}.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @keywords internal
#' @noRd
compute_marginal_surv <- function(n, u, case) {
  pr <- rep(NA, 2)
  for (tr in 0:1) {
    shape <- ifelse(tr == 1, 1, 2)
    xd1 <- draw_true_covariates(n = n, case = case, treatment = 1)
    eta1 <- drop(xd1$x %*% xd1$b)
    xd0 <- draw_true_covariates(n = n, case = case, treatment = 0)
    eta0 <- drop(xd0$x %*% xd0$b)
    E1 <- mean(1 - pweibull(q = u, shape = shape, scale = exp(eta1)))
    E0 <- mean(1 - pweibull(q = u, shape = shape, scale = exp(eta0)))
    pr[tr + 1] <- (E1 + E0) / 2
  }
  pr
}

#' Compute True Survival Probabilities Over Evaluation Times
#'
#' Internal helper used by \code{simu.true.values()}.
#'
#' @param eval.ti Integer vector. Evaluation times on the discretized scale.
#' @param n_surv Integer. Monte Carlo sample size for survival probabilities.
#' @param case Character. Covariance case: \code{"c1"} or \code{"c2"}.
#'
#' @return A list with elements \code{surv1} and \code{surv0}.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @keywords internal
#' @noRd
compute_true_survival <- function(eval.ti, n_surv, case) {
  surv1 <- numeric(length(eval.ti))
  surv0 <- numeric(length(eval.ti))

  for (i in seq_along(eval.ti)) {
    tmp <- compute_marginal_surv(n_surv, eval.ti[i] / 100, case)
    surv0[i] <- tmp[1]
    surv1[i] <- tmp[2]
  }

  list(surv1 = surv1, surv0 = surv0)
}

#' Compute Marginal Survival Under the Observed Covariate Mixture
#'
#' Internal helper used by \code{simu.true.values()} for the log-hazard ratio.
#' Unlike \code{compute_marginal_surv()}, this function does not generate a new
#' Monte Carlo sample. Instead, it evaluates the survival probabilities at time
#' \code{u} using an already constructed sample summarized by
#' \code{eta_vec} and \code{tr_vec}.
#'
#' @param eta_vec Numeric vector of linear predictors.
#' @param tr_vec Binary treatment vector.
#' @param u Numeric. Evaluation time on the continuous scale.
#'
#' @return Numeric vector of length 2 containing \eqn{S_0(u)} and \eqn{S_1(u)}.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @keywords internal
#' @noRd
surv_true_fn <- function(eta_vec, tr_vec, u) {
  pr <- numeric(2)
  for (a in 0:1) {
    shape <- ifelse(a == 1, 1, 2)
    pr[a + 1] <- (mean(1 - pweibull(q = u, shape = shape,
                                    scale = exp(eta_vec[tr_vec == 1]))) +
                  mean(1 - pweibull(q = u, shape = shape,
                                    scale = exp(eta_vec[tr_vec == 0])))) / 2
  }
  pr
}

#' Compute the True Log-Hazard Ratio
#'
#' Internal helper used by \code{simu.true.values()}.
#'
#' @param n Integer. Monte Carlo sample size for the log-hazard ratio.
#' @param case Character. Covariance case: \code{"c1"} or \code{"c2"}.
#'
#' @return Numeric scalar. The true log-hazard ratio.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @keywords internal
#' @noRd
compute_true_hz <- function(n, case) {
  raw <- simu.data(n = n, p = 10, case = case)
  yc <- raw$Y
  yb <- raw$Delta == 1
  tr <- raw$A
  eta <- drop(as.matrix(raw[, paste0("X", 1:10)]) %*% rep(0.5, 10))

  tab.pre <- sv.tab(yc, yb, ti = NULL)
  ti <- tab.pre[, "time"]
  km1 <- sv.km(yc[tr == 1], yb[tr == 1], iw = NULL, ti = ti)
  km0 <- sv.km(yc[tr == 0], yb[tr == 0], iw = NULL, ti = ti)

  tab1 <- km1$tab
  tab0 <- km0$tab
  sel <- tab1[, "risk"] > 0 & tab0[, "risk"] > 0
  tab1 <- tab1[sel, ]
  tab0 <- tab0[sel, ]
  m <- nrow(tab1)

  pr1 <- numeric(m)
  pr0 <- numeric(m)
  w1 <- numeric(m)
  w0 <- numeric(m)
  for (j in 1:m) {
    u_cont <- tab1[j, "time"] / 100
    sv <- surv_true_fn(eta, tr, u_cont)
    pr1[j] <- sv[2]
    pr0[j] <- sv[1]
    w1[j] <- sv[2] * (1 - punif(u_cont, min = 0, max = 4))
    w0[j] <- sv[1] * (1 - pbeta(u_cont / 4, shape1 = 2, shape2 = 2))
  }

  prH <- cbind(1 - pr1 / c(1, pr1[-m]), 1 - pr0 / c(1, pr0[-m]))
  ns <- cbind(w1, w0)
  out <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                      prH = prH, ns = ns)
  out$argument
}

#' Compute True Parameter Values via Monte Carlo
#'
#' Computes the true marginal survival probabilities and log-hazard ratio for
#' the simulation data-generating process of Section 7 of Xu et al. (2026)
#' via Monte Carlo integration.
#'
#' @param eval.ti Integer vector. Evaluation times on the discretized scale
#'   (multiplied by 100). Default \code{c(60, 90, 120)}.
#' @param case Character. Covariance case: \code{"c1"} or \code{"c2"}.
#'   Default \code{"c1"}.
#' @param n_surv Integer. Monte Carlo sample size for survival probabilities.
#'   Default \code{1e6}.
#' @param n_hz Integer. Monte Carlo sample size for the log-hazard ratio.
#'   Default \code{2e6}.
#' @param seed Integer or \code{NULL}. Random seed. Default \code{123}.
#'
#' @return A list with elements:
#'   \describe{
#'     \item{surv1}{Numeric vector. True marginal survival probabilities for
#'       the treated group at each evaluation time.}
#'     \item{surv0}{Numeric vector. True marginal survival probabilities for
#'       the control group at each evaluation time.}
#'     \item{eval_times}{Integer vector. Evaluation times (same as
#'       \code{eval.ti}).}
#'     \item{hz}{Numeric scalar. True log-hazard ratio.}
#'   }
#'
#' @details
#' This function returns a single Monte Carlo approximation based on one run
#' with the specified sample sizes. In Xu et al. (2026), the reported "true values"
#' are based on averaging over 20 replications as described in Supplement
#' Section V.2.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @examples
#' # Quick check with small sample sizes (not accurate)
#' tv <- simu.true.values(n_surv = 1e4, n_hz = 2e4, seed = 1)
#' tv$surv1
#' tv$hz
#'
#' @importFrom stats pweibull punif pbeta
#' @importFrom trust trust
#' @export
simu.true.values <- function(eval.ti = c(60L, 90L, 120L), case = "c1",
                             n_surv = 1e6, n_hz = 2e6, seed = 123) {
  if (!is.null(seed)) set.seed(seed)

  surv <- compute_true_survival(eval.ti = eval.ti, n_surv = n_surv, case = case)
  hz <- compute_true_hz(n = n_hz, case = case)

  list(
    surv1 = surv$surv1,
    surv0 = surv$surv0,
    eval_times = as.integer(eval.ti),
    hz = hz
  )
}

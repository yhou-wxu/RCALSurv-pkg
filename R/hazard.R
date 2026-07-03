################################################################################
# Estimation of log-hazard ratio
################################################################################

#' Weighted Breslow-Peto Estimator for Log Hazard Ratio
#'
#' Estimates the log hazard ratio between treated and untreated groups in
#' discrete-time survival analysis using the (inverse-probability weighted)
#' Breslow-Peto method. Both model-based and model-robust variance estimates
#' are provided. Corresponds to the BP and wBP estimators in Xu et al. (2026).
#'
#' @param yc An \eqn{n \times 1} vector of observed event or censoring times,
#'   \eqn{Y = \min(U, C)}.
#' @param yb An \eqn{n \times 1} binary event indicator (1 = event, 0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator (1 = treated,
#'   0 = untreated).
#' @param iw Optional vector of positive inverse probability weights. If
#'   \code{NULL}, equal weights are used (BP); otherwise weighted BP (wBP).
#' @param ti Optional discrete time grid. If \code{NULL}, all event times used.
#' @param renorm Logical. If \code{TRUE}, weights are renormalized within
#'   treatment groups.
#'
#' @return A list with components:
#' \describe{
#'   \item{km1}{Weighted KM result (from [sv.km()]) for the treated group.}
#'   \item{km0}{Weighted KM result (from [sv.km()]) for the untreated group.}
#'   \item{est}{Estimated log hazard ratio.}
#'   \item{evar}{Model-robust variance estimate.}
#'   \item{evar.b}{Model-based variance estimate.}
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @examples
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:10)]))
#' out <- hz.bp(simdata$Y, simdata$Delta, simdata$A)
#' cat("BP estimate:", out$est, "  SE:", sqrt(out$evar), "\n")
#'
#' @export
hz.bp <- function(yc, yb, tr, iw = NULL, ti = NULL, renorm = FALSE) {
  tab.pre <- sv.tab(yc, yb, ti)
  ti <- tab.pre[, "time"]
  out.km1 <- sv.km(yc[tr == 1], yb[tr == 1], iw = iw[tr == 1], ti = ti, renorm = renorm)
  out.km0 <- sv.km(yc[tr == 0], yb[tr == 0], iw = iw[tr == 0], ti = ti, renorm = renorm)

  n <- length(yc)

  if (is.null(iw))
    iw <- rep(1, n)

  iw[tr == 1] <- out.km1$iw
  iw[tr == 0] <- out.km0$iw

  tab1    <- out.km1$tab
  tab1.pr <- out.km1$tab.pr
  tab0    <- out.km0$tab
  tab0.pr <- out.km0$tab.pr

  sel <- tab1[, "risk"] > 0 & tab0[, "risk"] > 0
  tab1    <- tab1[sel, ]
  tab1.pr <- tab1.pr[sel, ]
  tab0    <- tab0[sel, ]
  tab0.pr <- tab0.pr[sel, ]

  prH <- cbind(1 - tab1.pr[, 3], 1 - tab0.pr[, 3])
  ns  <- cbind(tab1[, "risk"], tab0[, "risk"])

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns)
  bet  <- out.trust$arg
  H    <- as.vector(out.trust$hess)
  betE <- exp(bet)

  rho2 <- ns[, 1] * ns[, 2] / (ns[, 2] + betE * ns[, 1])

  ti <- tab1[, "time"]
  m  <- length(ti)

  ind.influ <- matrix(NA, n, length(ti))

  for (j in 1:length(ti)) {
    hz.influ <- matrix(0, n, 2)
    ns.influ <- matrix(0, n, 2)

    unc <- (yb == 1 & yc == ti[j]) | yc > ti[j]
    ns.influ[unc & tr == 1, 1] <- iw[unc & tr == 1]
    ns.influ[unc & tr == 0, 2] <- iw[unc & tr == 0]

    dea <- yb == 1 & yc == ti[j]
    hz.influ[dea & tr == 1, 1] <- iw[dea & tr == 1]
    hz.influ[dea & tr == 0, 2] <- iw[dea & tr == 0]

    ind.influ[, j] <-
      rho2[j] * (hz.influ[, 1] - prH[j, 1] * ns.influ[, 1]) / ns[j, 1] -
      rho2[j] * betE * (hz.influ[, 2] - prH[j, 2] * ns.influ[, 2]) / ns[j, 2] +
      (prH[j, 1] - betE * prH[j, 2]) * rho2[j]^2 *
        ((ns.influ[, 1] - ns[j, 1] / n) / ns[j, 1]^2 +
           betE * (ns.influ[, 2] - ns[j, 2] / n) / ns[j, 2]^2)
  }

  agg.influ <- apply(ind.influ, 1, sum)
  G    <- sum((agg.influ - mean(agg.influ))^2)
  HG   <- G / H
  evar <- HG / H

  list(km1 = out.km1, km0 = out.km0, est = bet, evar = evar, evar.b = 1 / H)
}


#' Calibrated Estimator for Log Hazard Ratio (Low-Dimensional)
#'
#' Estimates the log hazard ratio between treated and untreated groups using
#' non-regularized calibrated estimation for both the propensity score and
#' outcome regression models. Corresponds to the CAL and CAL.lin estimators
#' for the log-hazard ratio in Xu et al. (2026).
#'
#' @param yc An \eqn{n \times 1} vector of observed event or censoring times.
#' @param yb An \eqn{n \times 1} binary event indicator (1 = event, 0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator.
#' @param x An \eqn{n \times p} covariate matrix (no intercept).
#' @param ploss Loss for propensity score estimation: \code{"ml"} or \code{"cal"}.
#'   Default \code{"cal"}.
#' @param yloss Loss for outcome regression: \code{"gaus"} (linear) or
#'   \code{"ml"} (logistic). Default \code{"ml"}.
#' @param ti Optional discrete time grid. If \code{NULL}, all event times used.
#' @param ps1.prev Optional numeric vector of pre-fitted propensity scores
#'   \eqn{\hat\pi(X_i)} for the treated group (\code{tr = 1}), i.e., the
#'   \code{$fp} component from a prior \code{\link{glm.nreg}()} call. Avoids
#'   refitting the PS model when multiple \code{hz.*} functions share the same
#'   PS estimates.
#' @param ps0.prev Same as \code{ps1.prev} but for the untreated group
#'   (\code{tr = 0}).
#'
#' @details
#' When \code{yloss = "ml"} (logistic OR, default), the function returns the
#' CAL estimator with model-assisted variance. When \code{yloss = "gaus"}
#' (linear OR), it returns the CAL.lin estimator with doubly robust variance.
#'
#' @return A list with components:
#' \describe{
#'   \item{mn1}{Treated survival probability results from [sv.nreg()].}
#'   \item{mn0}{Untreated survival probability results from [sv.nreg()].}
#'   \item{est}{Estimated log hazard ratio.}
#'   \item{evar}{Model-robust variance estimate.}
#'   \item{evar.b}{Model-based variance estimate.}
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [hz.regu()] for the high-dimensional regularized version;
#'   [hz.aipw.nreg()] for the AIPW estimator.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:10)]))
#' out <- hz.nreg(simdata$Y, simdata$Delta, simdata$A, x,
#'                ploss = "cal", yloss = "ml")
#' cat("CAL estimate:", out$est, "  SE:", sqrt(out$evar), "\n")
#' }
#'
#' @export
hz.nreg <- function(yc, yb, tr, x, ploss = "cal", yloss = "ml", ti = NULL,
                    ps1.prev = NULL, ps0.prev = NULL) {
  x <- cbind(x)
  tab.pre <- sv.tab(yc, yb, ti)
  ti <- tab.pre[, "time"]

  out.mn1 <- sv.nreg(yc, yb, tr,     x, ploss = ploss, yloss = yloss, ti = ti, ps.prev = ps1.prev)
  out.mn0 <- sv.nreg(yc, yb, 1 - tr, x, ploss = ploss, yloss = yloss, ti = ti, ps.prev = ps0.prev)

  n <- length(yc)

  tab1    <- out.mn1$km$tab
  tab1.pr <- out.mn1$tab.pr
  fp1     <- out.mn1$fp
  iw.or1  <- out.mn1$iw.or

  tab0    <- out.mn0$km$tab
  tab0.pr <- out.mn0$tab.pr
  fp0     <- out.mn0$fp
  iw.or0  <- out.mn0$iw.or

  sel <- tab1[, "risk"] > 0 & tab0[, "risk"] > 0
  tab1    <- tab1[sel, ]
  tab1.pr <- tab1.pr[sel, ]
  tab0    <- tab0[sel, ]
  tab0.pr <- tab0.pr[sel, ]

  influ1.pr <- out.mn1$influ[, sel]
  influ0.pr <- out.mn0$influ[, sel]

  m <- dim(tab1)[1]
  w.est1  <- rep(NA, m)
  w.est0  <- rep(NA, m)
  influ1.w <- matrix(NA, n, m)
  influ0.w <- matrix(NA, n, m)

  for (j in 1:m) {
    yj <- rep(NA, length(yc))
    yj[tr == 1] <- yc[tr == 1] >= tab1[j, "time"]
    or.nreg <- glm.nreg(yj[tr == 1], x[tr == 1, ], iw = iw.or1, loss = yloss)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef)
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef))
    }
    out.aipw <- RCAL::mn.aipw(yj, tr, fp = fp1, fo = fo)
    w.est1[j] <- out.aipw$est
    influ1.w[, j] <- fo
    influ1.w[tr == 1, j] <- influ1.w[tr == 1, j] +
      (yj[tr == 1] - fo[tr == 1]) / fp1[tr == 1]

    yj <- rep(NA, length(yc))
    yj[tr == 0] <- yc[tr == 0] >= tab0[j, "time"]
    or.nreg <- glm.nreg(yj[tr == 0], x[tr == 0, ], iw = iw.or0, loss = yloss)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef)
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef))
    }
    out.aipw <- RCAL::mn.aipw(yj, 1 - tr, fp = fp0, fo = fo)
    w.est0[j] <- out.aipw$est
    influ0.w[, j] <- fo
    influ0.w[tr == 0, j] <- influ0.w[tr == 0, j] +
      (yj[tr == 0] - fo[tr == 0]) / fp0[tr == 0]
  }

  prH <- cbind(1 - tab1.pr[, "est"] / c(1, tab1.pr[-m, "est"]),
               1 - tab0.pr[, "est"] / c(1, tab0.pr[-m, "est"]))
  ns  <- cbind(w.est1, w.est0)

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns)
  bet  <- out.trust$arg
  H    <- n * as.vector(out.trust$hess)
  betE <- exp(bet)
  rho2 <- ns[, 1] * ns[, 2] / (ns[, 2] + betE * ns[, 1])

  ti <- tab1[, "time"]
  m  <- length(ti)
  ind.influ <- matrix(NA, n, length(ti))

  for (j in 1:length(ti)) {
    ns.influ <- cbind(influ1.w[, j], influ0.w[, j])
    hz.influ <- matrix(0, n, 2)
    if (j == 1) {
      hz.influ[, 1] <- -influ1.pr[, j] + (1 - prH[j, 1])
      hz.influ[, 2] <- -influ0.pr[, j] + (1 - prH[j, 2])
    } else {
      hz.influ[, 1] <- (-influ1.pr[, j] + (1 - prH[j, 1]) * influ1.pr[, j - 1]) / tab1.pr[j - 1, "est"]
      hz.influ[, 2] <- (-influ0.pr[, j] + (1 - prH[j, 2]) * influ0.pr[, j - 1]) / tab0.pr[j - 1, "est"]
    }
    ind.influ[, j] <-
      rho2[j] * hz.influ[, 1] -
      rho2[j] * betE * hz.influ[, 2] +
      (prH[j, 1] - betE * prH[j, 2]) * rho2[j]^2 *
        ((ns.influ[, 1] - ns[j, 1]) / ns[j, 1]^2 +
           betE * (ns.influ[, 2] - ns[j, 2]) / ns[j, 2]^2)
  }

  agg.influ <- apply(ind.influ, 1, sum)
  G    <- sum((agg.influ - mean(agg.influ))^2)
  HG   <- G / H
  evar <- HG / H

  list(mn1 = out.mn1, mn0 = out.mn0, est = bet, evar = evar, evar.b = 1 / H)
}


#' Weighted-Only and Augmented Calibrated Estimators for Log Hazard Ratio (Low-Dimensional)
#'
#' Returns both the weighted-only estimate (\code{est0}, corresponding to wBP
#' with calibrated propensity scores) and the augmented AIPW estimate
#' (\code{est}, corresponding to CAL.lin for the log hazard-ratio) using
#' non-regularized calibrated estimation in the low-dimensional setting.
#' The preferred method is \code{ploss = "cal"} (calibrated PS);
#' \code{ploss = "ml"} (ML logistic PS with equal-weight OR fitting) is also
#' supported. See Xu et al. (2026), Section 5.2.
#'
#' @param yc An \eqn{n \times 1} vector of observed times.
#' @param yb An \eqn{n \times 1} binary event indicator (1 = event, 0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator.
#' @param x An \eqn{n \times p} covariate matrix (no intercept).
#' @param ploss Loss for propensity score estimation: \code{"ml"} (maximum likelihood) or
#'   \code{"cal"} (calibrated, preferred). Default \code{"cal"}.
#' @param yloss Loss for outcome regression: \code{"gaus"} (linear, default,
#'   giving CAL.lin with doubly robust variance) or \code{"ml"} (logistic,
#'   giving CAL with model-assisted variance).
#' @param ti Optional discrete time grid.
#' @param ps1.prev Optional numeric vector of pre-fitted propensity scores
#'   \eqn{\hat\pi(X_i)} for the treated group (\code{tr = 1}), i.e., the
#'   \code{$fp} component from a prior \code{\link{glm.nreg}()} call. Avoids
#'   refitting the PS model when multiple \code{hz.*} functions share the same
#'   PS estimates.
#' @param ps0.prev Same as \code{ps1.prev} but for the untreated group
#'   (\code{tr = 0}).
#'
#' @return A list with components:
#' \describe{
#'   \item{mn1}{Weighted-only (IPW) survival results for the treated group
#'     from [sv.ipw()].}
#'   \item{mn0}{Weighted-only (IPW) survival results for the untreated group
#'     from [sv.ipw()].}
#'   \item{est0}{Weighted-only log hazard-ratio estimate (wBP with calibrated
#'     propensity scores).}
#'   \item{est}{Augmented (AIPW) log hazard-ratio estimate (CAL.lin for the
#'     log hazard-ratio when \code{yloss = "gaus"}).}
#'   \item{evar0}{Variance estimate of the weighted-only estimator.}
#'   \item{evar}{Variance estimate of the augmented estimator.}
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [hz.aipw.regu()] for the high-dimensional regularized version.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:10)]))
#' out <- hz.aipw.nreg(simdata$Y, simdata$Delta, simdata$A, x)
#' cat("AIPW estimate:", out$est, "  SE:", sqrt(out$evar), "\n")
#' }
#'
#' @export
hz.aipw.nreg <- function(yc, yb, tr, x, ploss = "cal", yloss = "gaus",
                          ti = NULL, ps1.prev = NULL, ps0.prev = NULL) {
  x <- cbind(x)
  tab.pre <- sv.tab(yc, yb, ti)
  ti <- tab.pre[, "time"]

  out.mn1 <- sv.ipw(yc, yb, tr,     x, ploss = ploss, ti = ti, ps.prev = ps1.prev, is.penalty = FALSE)
  out.mn0 <- sv.ipw(yc, yb, 1 - tr, x, ploss = ploss, ti = ti, ps.prev = ps0.prev, is.penalty = FALSE)

  n <- length(yc)

  tab1    <- out.mn1$km$tab
  tab1.pr <- out.mn1$tab.pr
  fp1     <- out.mn1$fp
  iw.or1     <- 1 / fp1[tr == 1] - 1
  iw.or1.fit <- if (ploss == "ml") NULL else iw.or1

  tab0    <- out.mn0$km$tab
  tab0.pr <- out.mn0$tab.pr
  fp0     <- out.mn0$fp
  iw.or0     <- 1 / fp0[tr == 0] - 1
  iw.or0.fit <- if (ploss == "ml") NULL else iw.or0

  sel <- tab1[, "risk"] > 0 & tab0[, "risk"] > 0
  tab1    <- tab1[sel, ]
  tab1.pr <- tab1.pr[sel, ]
  tab0    <- tab0[sel, ]
  tab0.pr <- tab0.pr[sel, ]

  influ1.pr <- out.mn1$influ[, sel]
  U1        <- out.mn1$U[, sel]
  influ0.pr <- out.mn0$influ[, sel]
  U0        <- out.mn0$U[, sel]

  m <- dim(tab1)[1]
  w.est1  <- rep(NA, m)
  w.est0  <- rep(NA, m)
  V1      <- matrix(NA, n, m)
  V0      <- matrix(NA, n, m)
  influ1.w <- matrix(NA, n, m)
  influ0.w <- matrix(NA, n, m)

  for (j in 1:m) {
    V1[tr == 1, j] <- yc[tr == 1] >= tab1[j, "time"]
    out.ipw <- mn.ipw2(V1[, j], tr, fp = fp1)
    w.est1[j]     <- out.ipw$est
    influ1.w[, j] <- out.ipw$influ

    V0[tr == 0, j] <- yc[tr == 0] >= tab0[j, "time"]
    out.ipw <- mn.ipw2(V0[, j], 1 - tr, fp = fp0)
    w.est0[j]     <- out.ipw$est
    influ0.w[, j] <- out.ipw$influ
  }

  prH <- cbind(1 - tab1.pr[, "est"] / c(1, tab1.pr[-m, "est"]),
               1 - tab0.pr[, "est"] / c(1, tab0.pr[-m, "est"]))
  ns  <- cbind(w.est1, w.est0)

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns)
  bet0 <- out.trust$arg

  S  <- cbind(tab1.pr[, "est"], tab0.pr[, "est"])
  B  <- workingY(bet0, ns, S, U1, U0, V1, V0, tr)

  or1.nreg <- glm.nreg(B$B1, x[tr == 1, ], iw = iw.or1.fit, loss = yloss)
  or0.nreg <- glm.nreg(B$B0, x[tr == 0, ], iw = iw.or0.fit, loss = yloss)
  if (yloss == "gaus") {
    eta1 <- drop(cbind(1, x) %*% or1.nreg$coef)
    eta0 <- drop(cbind(1, x) %*% or0.nreg$coef)
  } else {
    eta1 <- expit(drop(cbind(1, x) %*% or1.nreg$coef))
    eta0 <- expit(drop(cbind(1, x) %*% or0.nreg$coef))
  }

  aug1 <- rep(NA, n)
  aug1[tr == 1] <- iw.or1 * eta1[tr == 1]
  aug1[tr == 0] <- -eta1[tr == 0]
  aug0 <- rep(NA, n)
  aug0[tr == 0] <- iw.or0 * eta0[tr == 0]
  aug0[tr == 1] <- -eta0[tr == 1]

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns,
                            aug1 = mean(aug1), aug0 = mean(aug0))
  bet <- out.trust$arg

  # IPW variance
  B    <- workingY(bet0, ns, S, U1, U0, V1, V0, tr)
  phi1 <- rep(NA, n); phi1[tr == 1] <- (iw.or1 + 1) * B$B1; phi1[tr == 0] <- 0
  phi0 <- rep(NA, n); phi0[tr == 0] <- (iw.or0 + 1) * B$B0; phi0[tr == 1] <- 0
  psi  <- phi1 - phi0
  H1   <- rep(0, n); H1[tr == 1] <- (iw.or1 + 1) * B$B1.grad
  H2   <- rep(0, n); H2[tr == 0] <- (iw.or0 + 1) * B$B0.grad
  H    <- H1 - H2
  evar0 <- sum(psi^2) / (sum(H)^2)

  # AIPW variance
  B    <- workingY(bet, ns, S, U1, U0, V1, V0, tr)
  phi1 <- rep(NA, n)
  phi1[tr == 1] <- (iw.or1 + 1) * B$B1 - aug1[tr == 1]
  phi1[tr == 0] <- 0 - aug1[tr == 0]
  phi0 <- rep(NA, n)
  phi0[tr == 0] <- (iw.or0 + 1) * B$B0 - aug0[tr == 0]
  phi0[tr == 1] <- 0 - aug0[tr == 1]
  psi  <- phi1 - phi0
  H1   <- rep(0, n); H1[tr == 1] <- (iw.or1 + 1) * B$B1.grad
  H2   <- rep(0, n); H2[tr == 0] <- (iw.or0 + 1) * B$B0.grad
  H    <- H1 - H2
  evar <- sum(psi^2) / (sum(H)^2)

  list(mn1 = out.mn1, mn0 = out.mn0, est0 = bet0, est = bet,
       evar0 = evar0, evar = evar)
}


#' Regularized Calibrated Estimator for Log Hazard Ratio (High-Dimensional)
#'
#' Estimates the log hazard-ratio parameter using the first regularized
#' calibrated method in Section 6 of Xu et al. (2026). This method applies
#' regularization at each time period and is computationally expensive in
#' high-dimensional settings. It is distinct from the second, more efficient
#' method implemented in \code{\link{hz.aipw.regu}()}, which avoids per-period
#' regularization and returns both the weighted-only (RCw) and augmented (RCa)
#' estimators.
#'
#' @param yc An \eqn{n \times 1} vector of observed times.
#' @param yb An \eqn{n \times 1} binary event indicator (1 = event, 0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator.
#' @param x An \eqn{n \times p} covariate matrix (no intercept).
#' @param ploss Loss for propensity score estimation: \code{"ml"} or \code{"cal"}.
#'   Default \code{"cal"}.
#' @param yloss Loss for outcome regression: \code{"gaus"} or \code{"ml"}.
#'   Default \code{"ml"}.
#' @param ti Optional discrete time grid.
#' @param ps1.prev Optional numeric vector of pre-fitted propensity scores
#'   \eqn{\hat\pi(X_i)} for the treated group (\code{tr = 1}), i.e., the
#'   \code{$fp} component from a prior \code{\link{glm.regu.cv}()} call.
#' @param ps0.prev Same as \code{ps1.prev} but for the untreated group
#'   (\code{tr = 0}).
#' @param speed_up Logical. Use the \pkg{glmnet}-based solver for speed.
#'   Default \code{FALSE}. See the Details section of \code{\link{glm.regu}}
#'   for the algorithmic motivation.
#'
#' @return A list with components:
#' \describe{
#'   \item{mn1}{Regularized AIPW survival results from [sv.regu()].}
#'   \item{mn0}{Regularized AIPW survival results from [sv.regu()].}
#'   \item{est}{Estimated log hazard ratio.}
#'   \item{evar}{Model-robust variance estimate.}
#'   \item{evar.b}{Model-based variance estimate.}
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [hz.nreg()] for the low-dimensional non-regularized version;
#'   [hz.aipw.regu()] for the weighted-only RCw estimator and the augmented
#'   RCa estimator from the second high-dimensional method.
#'
#' @examples
#' \dontrun{
#' data(simdata)
#' set.seed(123)
#' x <- scale(as.matrix(simdata[, -(1:3)]))
#' out <- hz.regu(simdata$Y, simdata$Delta, simdata$A, x,
#'                ploss = "cal", yloss = "gaus", speed_up = TRUE)
#' cat("Regularized calibrated estimate:", out$est,
#'     "  SE:", sqrt(out$evar), "\n")
#' }
#'
#' @export
hz.regu <- function(yc, yb, tr, x, ploss = "cal", yloss = "ml", ti = NULL,
                    ps1.prev = NULL, ps0.prev = NULL, speed_up = FALSE) {
  x <- cbind(x)
  tab.pre <- sv.tab(yc, yb, ti)
  ti <- tab.pre[, "time"]

  out.mn1 <- sv.regu(yc, yb, tr,     x, ploss = ploss, yloss = yloss,
                     ti = ti, ps.prev = ps1.prev, eval.ti = NULL,
                     speed_up = speed_up)
  out.mn0 <- sv.regu(yc, yb, 1 - tr, x, ploss = ploss, yloss = yloss,
                     ti = ti, ps.prev = ps0.prev, eval.ti = NULL,
                     speed_up = speed_up)

  n <- length(yc)

  tab1    <- out.mn1$km$tab
  tab1.pr <- out.mn1$tab.pr
  fp1     <- out.mn1$fp
  iw.or1  <- out.mn1$iw.or

  tab0    <- out.mn0$km$tab
  tab0.pr <- out.mn0$tab.pr
  fp0     <- out.mn0$fp
  iw.or0  <- out.mn0$iw.or

  sel <- tab1[, "risk"] > 0 & tab0[, "risk"] > 0
  tab1    <- tab1[sel, ]
  tab1.pr <- tab1.pr[sel, ]
  tab0    <- tab0[sel, ]
  tab0.pr <- tab0.pr[sel, ]

  influ1.pr <- out.mn1$influ[, sel]
  influ0.pr <- out.mn0$influ[, sel]

  m <- dim(tab1)[1]
  w.est1  <- rep(NA, m)
  w.est0  <- rep(NA, m)
  influ1.w <- matrix(NA, n, m)
  influ0.w <- matrix(NA, n, m)

  for (j in 1:m) {
    yj <- rep(NA, length(yc))
    yj[tr == 1] <- yc[tr == 1] >= tab1[j, "time"]
    or.regu <- glm.regu.cv(fold = 5, nrho = 21, y = yj[tr == 1],
                           x = x[tr == 1, ], iw = iw.or1, loss = yloss,
                           speed_up = speed_up)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1])
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1]))
    }
    out.aipw <- RCAL::mn.aipw(yj, tr, fp = fp1, fo = fo)
    w.est1[j] <- out.aipw$est
    influ1.w[, j] <- fo
    influ1.w[tr == 1, j] <- influ1.w[tr == 1, j] +
      (yj[tr == 1] - fo[tr == 1]) / fp1[tr == 1]

    yj <- rep(NA, length(yc))
    yj[tr == 0] <- yc[tr == 0] >= tab0[j, "time"]
    or.regu <- glm.regu.cv(fold = 5, nrho = 21, y = yj[tr == 0],
                           x = x[tr == 0, ], iw = iw.or0, loss = yloss,
                           speed_up = speed_up)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1])
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1]))
    }
    out.aipw <- RCAL::mn.aipw(yj, 1 - tr, fp = fp0, fo = fo)
    w.est0[j] <- out.aipw$est
    influ0.w[, j] <- fo
    influ0.w[tr == 0, j] <- influ0.w[tr == 0, j] +
      (yj[tr == 0] - fo[tr == 0]) / fp0[tr == 0]
  }

  prH <- cbind(1 - tab1.pr[, "est"] / c(1, tab1.pr[-m, "est"]),
               1 - tab0.pr[, "est"] / c(1, tab0.pr[-m, "est"]))
  ns  <- cbind(w.est1, w.est0)

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns)
  bet  <- out.trust$arg
  H    <- n * as.vector(out.trust$hess)
  betE <- exp(bet)
  rho2 <- ns[, 1] * ns[, 2] / (ns[, 2] + betE * ns[, 1])

  ti <- tab1[, "time"]
  m  <- length(ti)
  ind.influ <- matrix(NA, n, length(ti))

  for (j in 1:length(ti)) {
    ns.influ <- cbind(influ1.w[, j], influ0.w[, j])
    hz.influ <- matrix(0, n, 2)
    if (j == 1) {
      hz.influ[, 1] <- -influ1.pr[, j] + (1 - prH[j, 1])
      hz.influ[, 2] <- -influ0.pr[, j] + (1 - prH[j, 2])
    } else {
      hz.influ[, 1] <- (-influ1.pr[, j] + (1 - prH[j, 1]) * influ1.pr[, j - 1]) / tab1.pr[j - 1, "est"]
      hz.influ[, 2] <- (-influ0.pr[, j] + (1 - prH[j, 2]) * influ0.pr[, j - 1]) / tab0.pr[j - 1, "est"]
    }
    ind.influ[, j] <-
      rho2[j] * hz.influ[, 1] -
      rho2[j] * betE * hz.influ[, 2] +
      (prH[j, 1] - betE * prH[j, 2]) * rho2[j]^2 *
        ((ns.influ[, 1] - ns[j, 1]) / ns[j, 1]^2 +
           betE * (ns.influ[, 2] - ns[j, 2]) / ns[j, 2]^2)
  }

  agg.influ <- apply(ind.influ, 1, sum)
  G    <- sum((agg.influ - mean(agg.influ))^2)
  HG   <- G / H
  evar <- HG / H

  list(mn1 = out.mn1, mn0 = out.mn0, est = bet, evar = evar, evar.b = 1 / H)
}


#' Weighted-Only and Augmented Regularized Calibrated Estimators for Log Hazard Ratio
#'
#' Implements the second high-dimensional method in Section 6 of Xu et al. (2026).
#' Returns both the weighted-only regularized calibrated estimator RCw
#' (\code{est0}) and the augmented regularized calibrated estimator RCa
#' (\code{est}), with 5-fold cross-validation for tuning. The preferred method
#' is \code{ploss = "cal"} (calibrated PS); \code{ploss = "ml"} (ML logistic
#' PS with equal-weight OR fitting) is also supported.
#'
#' @param yc An \eqn{n \times 1} vector of observed times.
#' @param yb An \eqn{n \times 1} binary event indicator (1 = event, 0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator.
#' @param x An \eqn{n \times p} covariate matrix (no intercept).
#' @param ploss Loss for propensity score estimation: \code{"ml"} (maximum likelihood) or \code{"cal"}
#'   (calibrated, preferred). Default \code{"cal"}.
#' @param yloss Loss for outcome regression: \code{"gaus"} (linear, default,
#'   giving the RCa estimator with doubly robust variance) or \code{"ml"}
#'   (logistic, giving the regularized augmented estimator with
#'   model-assisted variance).
#' @param ti Optional discrete time grid.
#' @param ps1.prev Optional numeric vector of pre-fitted propensity scores
#'   \eqn{\hat\pi(X_i)} for the treated group (\code{tr = 1}), i.e., the
#'   \code{$fp} component from a prior \code{\link{glm.regu.cv}()} call. Avoids
#'   refitting the PS model when multiple \code{hz.*} functions share the same
#'   PS estimates.
#' @param ps0.prev Same as \code{ps1.prev} but for the untreated group
#'   (\code{tr = 0}).
#' @param speed_up Logical. Use the \pkg{glmnet}-based solver. Default
#'   \code{FALSE}. See the Details section of \code{\link{glm.regu}} for the
#'   algorithmic motivation.
#'
#' @return A list with components:
#' \describe{
#'   \item{mn1}{Regularized IPW survival results from [sv.ipw()].}
#'   \item{mn0}{Regularized IPW survival results from [sv.ipw()].}
#'   \item{est0}{Weighted-only regularized calibrated estimate RCw.}
#'   \item{est}{Augmented regularized calibrated estimate RCa.}
#'   \item{evar0}{Variance estimate for RCw.}
#'   \item{evar}{Variance estimate for RCa.}
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [hz.aipw.nreg()] for the low-dimensional non-regularized version;
#'   [hz.regu()] for the first, more time-consuming high-dimensional
#'   regularized calibrated hazard-ratio method.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:200)]))
#' out <- hz.aipw.regu(simdata$Y, simdata$Delta, simdata$A, x, speed_up = TRUE)
#' cat("RCw estimate:", out$est0, "  SE:", sqrt(out$evar0), "\n")
#' cat("RCa estimate:", out$est,  "  SE:", sqrt(out$evar),  "\n")
#' }
#'
#' @export
hz.aipw.regu <- function(yc, yb, tr, x, ploss = "cal", yloss = "gaus",
                          ti = NULL, ps1.prev = NULL, ps0.prev = NULL,
                          speed_up = FALSE) {
  x <- cbind(x)
  tab.pre <- sv.tab(yc, yb, ti)
  ti <- tab.pre[, "time"]

  out.mn1 <- sv.ipw(yc, yb, tr,     x, ploss = ploss, ti = ti,
                    ps.prev = ps1.prev, is.penalty = TRUE, speed_up = speed_up)
  out.mn0 <- sv.ipw(yc, yb, 1 - tr, x, ploss = ploss, ti = ti,
                    ps.prev = ps0.prev, is.penalty = TRUE, speed_up = speed_up)

  n <- length(yc)

  tab1    <- out.mn1$km$tab
  tab1.pr <- out.mn1$tab.pr
  fp1     <- out.mn1$fp
  iw.or1     <- 1 / fp1[tr == 1] - 1
  iw.or1.fit <- if (ploss == "ml") NULL else iw.or1

  tab0    <- out.mn0$km$tab
  tab0.pr <- out.mn0$tab.pr
  fp0     <- out.mn0$fp
  iw.or0     <- 1 / fp0[tr == 0] - 1
  iw.or0.fit <- if (ploss == "ml") NULL else iw.or0

  sel <- tab1[, "risk"] > 0 & tab0[, "risk"] > 0
  tab1    <- tab1[sel, ]
  tab1.pr <- tab1.pr[sel, ]
  tab0    <- tab0[sel, ]
  tab0.pr <- tab0.pr[sel, ]

  influ1.pr <- out.mn1$influ[, sel]
  U1        <- out.mn1$U[, sel]
  influ0.pr <- out.mn0$influ[, sel]
  U0        <- out.mn0$U[, sel]

  m <- dim(tab1)[1]
  w.est1   <- rep(NA, m)
  w.est0   <- rep(NA, m)
  V1       <- matrix(NA, n, m)
  V0       <- matrix(NA, n, m)
  influ1.w <- matrix(NA, n, m)
  influ0.w <- matrix(NA, n, m)

  for (j in 1:m) {
    V1[tr == 1, j] <- yc[tr == 1] >= tab1[j, "time"]
    out.ipw <- mn.ipw2(V1[, j], tr, fp = fp1)
    w.est1[j]     <- out.ipw$est
    influ1.w[, j] <- out.ipw$influ

    V0[tr == 0, j] <- yc[tr == 0] >= tab0[j, "time"]
    out.ipw <- mn.ipw2(V0[, j], 1 - tr, fp = fp0)
    w.est0[j]     <- out.ipw$est
    influ0.w[, j] <- out.ipw$influ
  }

  prH <- cbind(1 - tab1.pr[, "est"] / c(1, tab1.pr[-m, "est"]),
               1 - tab0.pr[, "est"] / c(1, tab0.pr[-m, "est"]))
  ns  <- cbind(w.est1, w.est0)

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns)
  bet0 <- out.trust$arg

  S  <- cbind(tab1.pr[, "est"], tab0.pr[, "est"])
  B  <- workingY(bet0, ns, S, U1, U0, V1, V0, tr)

  or1.regu <- glm.regu.cv(fold = 5, nrho = 21, y = B$B1, x = x[tr == 1, ],
                          iw = iw.or1.fit, loss = yloss, speed_up = speed_up)
  or0.regu <- glm.regu.cv(fold = 5, nrho = 21, y = B$B0, x = x[tr == 0, ],
                          iw = iw.or0.fit, loss = yloss, speed_up = speed_up)

  if (yloss == "gaus") {
    eta1 <- drop(cbind(1, x) %*% or1.regu$sel.bet[, 1])
    eta0 <- drop(cbind(1, x) %*% or0.regu$sel.bet[, 1])
  } else {
    eta1 <- expit(drop(cbind(1, x) %*% or1.regu$sel.bet[, 1]))
    eta0 <- expit(drop(cbind(1, x) %*% or0.regu$sel.bet[, 1]))
  }

  aug1 <- rep(NA, n)
  aug1[tr == 1] <- iw.or1 * eta1[tr == 1]
  aug1[tr == 0] <- -eta1[tr == 0]
  aug0 <- rep(NA, n)
  aug0[tr == 0] <- iw.or0 * eta0[tr == 0]
  aug0[tr == 1] <- -eta0[tr == 1]

  out.trust <- trust::trust(bp.obj, parinit = 0, rinit = 1, rmax = 100,
                            prH = prH, ns = ns,
                            aug1 = mean(aug1), aug0 = mean(aug0))
  bet <- out.trust$arg

  # IPW variance
  B    <- workingY(bet0, ns, S, U1, U0, V1, V0, tr)
  phi1 <- rep(NA, n); phi1[tr == 1] <- (iw.or1 + 1) * B$B1; phi1[tr == 0] <- 0
  phi0 <- rep(NA, n); phi0[tr == 0] <- (iw.or0 + 1) * B$B0; phi0[tr == 1] <- 0
  psi  <- phi1 - phi0
  H1   <- rep(0, n); H1[tr == 1] <- (iw.or1 + 1) * B$B1.grad
  H2   <- rep(0, n); H2[tr == 0] <- (iw.or0 + 1) * B$B0.grad
  H    <- H1 - H2
  evar0 <- sum(psi^2) / (sum(H)^2)

  # AIPW variance
  B    <- workingY(bet, ns, S, U1, U0, V1, V0, tr)
  phi1 <- rep(NA, n)
  phi1[tr == 1] <- (iw.or1 + 1) * B$B1 - aug1[tr == 1]
  phi1[tr == 0] <- 0 - aug1[tr == 0]
  phi0 <- rep(NA, n)
  phi0[tr == 0] <- (iw.or0 + 1) * B$B0 - aug0[tr == 0]
  phi0[tr == 1] <- 0 - aug0[tr == 1]
  psi  <- phi1 - phi0
  H1   <- rep(0, n); H1[tr == 1] <- (iw.or1 + 1) * B$B1.grad
  H2   <- rep(0, n); H2[tr == 0] <- (iw.or0 + 1) * B$B0.grad
  H    <- H1 - H2
  evar <- sum(psi^2) / (sum(H)^2)

  list(mn1 = out.mn1, mn0 = out.mn0, est0 = bet0, est = bet,
       evar0 = evar0, evar = evar)
}

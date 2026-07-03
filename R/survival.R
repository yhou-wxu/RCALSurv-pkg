################################################################################
# Estimation of survival probabilities
################################################################################

#' Estimate Weighted Kaplan-Meier Survival Probabilities in Discrete Time
#'
#' Computes survival probabilities using a weighted Kaplan-Meier estimator.
#' Both model-based and model-robust variance estimates are provided.
#'
#' @param yc A numeric vector of observed event or censoring times,
#'   \eqn{Y = \min(U, C)}, for the subset of individuals being analyzed
#'   (e.g., treated group if estimating \eqn{S_{1k}}).
#' @param yb A binary event indicator vector for the same subset as \code{yc},
#'   where 1 denotes an observed event (\eqn{\Delta = 1\{U \leq C\}}) and
#'   0 denotes censoring.
#' @param iw Optional vector of positive inverse probability weights. If
#'   \code{NULL}, equal weights are used.
#' @param ti Optional numeric vector specifying the discrete time grid
#'   \eqn{(u_k)} at which to evaluate survival. If \code{NULL}, survival is
#'   evaluated at all observed event times.
#' @param renorm Logical. If \code{TRUE}, normalizes weights so that their sum
#'   equals \code{length(yc)}.
#'
#' @return A list with components:
#' \describe{
#'   \item{iw}{Final weight vector used (after optional normalization).}
#'   \item{tab}{A matrix with one row per distinct event time and three columns:
#'     \code{time} (the event time \eqn{u_k}),
#'     \code{risk} (the weighted at-risk count at \eqn{u_k}),
#'     \code{surv} (the product-limit survival estimate \eqn{\hat{P}(U > u_k)}).}
#'   \item{tab.pr}{Matrix with rows for each time point and columns:
#'     \code{nmis.pr} (estimated conditional non-censoring probability at
#'       \eqn{u_k} given at risk),
#'     \code{ncen.pr} (cumulative non-censoring probability up to \eqn{u_k}),
#'     \code{nhaz.pr} (conditional survival probability given at risk,
#'       i.e., one minus the hazard probability at \eqn{u_k}),
#'     \code{surv.pr} (estimated marginal survival probability \eqn{\hat{P}(U > u_k)}),
#'     \code{surv.evar.b} (model-based variance of \eqn{\hat{S}_k}, Xie and
#'       Liu 2005),
#'     \code{surv.evar.r} (model-robust variance of \eqn{\hat{S}_k}),
#'     \code{surv.evar.b0} (model-based variance matching the
#'       \pkg{survival} package).}
#'   \item{influ}{Matrix of influence functions (\eqn{n \times K}) for the
#'     estimated survival probabilities.}
#' }
#'
#' @references
#' Xie, J. and Liu, C. (2005). Adjusted Kaplan-Meier estimator and log-rank
#' test with inverse probability of treatment weighting for survival data.
#' \emph{Statistics in Medicine}, 24, 3089--3110.
#'
#' @examples
#' data(simdata)
#' out <- sv.km(simdata$Y[simdata$A == 1],
#'              simdata$Delta[simdata$A == 1])
#' head(out$tab.pr)
#'
#' @export
sv.km <- function(yc, yb, iw = NULL, ti = NULL, renorm = FALSE) {

  n <- length(yc)

  if (is.null(iw))
    iw <- rep(1, n)

  if (renorm)
    iw <- n * iw / sum(iw)

  tab.pre <- sv.tab(yc, yb, ti)

  dea.ti <- tab.pre[, "time"]
  m <- length(dea.ti)

  tab <- matrix(0, m, 3)
  colnames(tab) <- c("time", "risk", "surv")
  tab[, "time"] <- dea.ti

  nhaz.pr     <- rep(NA, m)
  nmis.pr     <- rep(NA, m)
  surv.pr     <- rep(NA, m)
  ncen.pr     <- rep(NA, m)
  nhaz.evar.b  <- rep(NA, m)
  surv.evar.b  <- rep(NA, m)
  nhaz.evar.b0 <- rep(NA, m)
  surv.evar.b0 <- rep(NA, m)
  surv.evar.r  <- rep(NA, m)

  sset0 <- rep(TRUE, n)
  influ <- matrix(NA, n, m)

  for (j in 1:m) {
    rset <- yc >= dea.ti[j]
    sset <- (yc == dea.ti[j] & yb == 0) | (yc > dea.ti[j])

    tab[j, "risk"] <- sum(iw[rset])
    tab[j, "surv"] <- sum(iw[sset])

    if (sum(iw[sset0]) > 0) {
      nmis.pr[j] <- sum(iw[rset]) / sum(iw[sset0])
    } else {
      nmis.pr[j] <- 1.0
    }

    if (sum(iw[rset]) > 0) {
      nhaz.pr[j] <- sum(iw[sset]) / sum(iw[rset])
    } else {
      nhaz.pr[j] <- 0.0
    }

    if (nhaz.pr[j] > 0) {
      nhaz.evar.b[j]  <- sum(iw[rset]^2) / sum(iw[rset])^2 * ((1 - nhaz.pr[j]) / nhaz.pr[j])
      nhaz.evar.b0[j] <- ((1 - nhaz.pr[j]) / nhaz.pr[j]) / sum(iw[rset])
    } else {
      nhaz.evar.b[j]  <- 0.0
      nhaz.evar.b0[j] <- 0.0
    }

    if (j == 1) {
      ncen.pr[1]    <- nmis.pr[1]
      surv.pr[1]    <- nhaz.pr[1]
      surv.evar.b[j]  <- nhaz.evar.b[1]
      surv.evar.b0[j] <- nhaz.evar.b0[1]
      if (all(rset == FALSE)) {
        influ[, 1] <- 0
      } else {
        influ[, 1] <- rset / nmis.pr[1] * (sset - nhaz.pr[1]) + nhaz.pr[1]
      }
    } else {
      ncen.pr[j]    <- ncen.pr[j - 1] * nmis.pr[j]
      surv.pr[j]    <- surv.pr[j - 1] * nhaz.pr[j]
      surv.evar.b[j]  <- surv.evar.b[j - 1]  + nhaz.evar.b[j]
      surv.evar.b0[j] <- surv.evar.b0[j - 1] + nhaz.evar.b0[j]
      if (all(rset == FALSE)) {
        influ[, j] <- 0
      } else {
        influ[, j] <- rset / ncen.pr[j] * (sset - nhaz.pr[j]) + influ[, j - 1] * nhaz.pr[j]
      }
    }

    surv.evar.r[j] <- sum(iw^2 * (influ[, j] - surv.pr[j])^2) / sum(iw)^2

    sset0 <- sset
  }

  surv.evar.b  <- surv.evar.b  * surv.pr^2
  surv.evar.b0 <- surv.evar.b0 * surv.pr^2

  tab.pr <- cbind(nmis.pr, ncen.pr, nhaz.pr, surv.pr,
                  surv.evar.b, surv.evar.r, surv.evar.b0)

  list(iw = iw, tab = tab, tab.pr = tab.pr, influ = influ)
}


#' Calibrated AIPW Estimator for Survival Probabilities (Low-Dimensional)
#'
#' Implements a calibrated augmented inverse probability weighting (AIPW)
#' estimator for discrete-time survival probabilities using non-regularized
#' estimation. Corresponds to the CAL and CAL.lin estimators in Xu et al. (2026).
#'
#' @param yc An \eqn{n \times 1} vector of observed event or censoring times,
#'   \eqn{Y = \min(U, C)}.
#' @param yb An \eqn{n \times 1} binary event indicator vector (1 = event,
#'   0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator (1 = treated,
#'   0 = untreated).
#' @param x An \eqn{n \times p} covariate matrix (no intercept column).
#' @param ploss Loss function for propensity score estimation: \code{"ml"}
#'   (logistic MLE) or \code{"cal"} (calibrated). Default \code{"cal"}.
#' @param yloss Loss function for the outcome regression model: \code{"gaus"}
#'   (linear, giving CAL.lin with doubly robust variance) or \code{"ml"}
#'   (logistic, default, giving CAL with model-assisted variance).
#' @param ti Optional vector of discrete event times \eqn{(u_k)}. If
#'   \code{NULL}, all observed event times are used.
#' @param ps.prev Optional pre-fitted propensity score result from
#'   \code{\link{glm.nreg}()}. If \code{NULL}, the PS model is fitted
#'   internally.
#' @param eval.ti Optional vector of time points at which to return survival
#'   probability estimates. If \code{NULL}, all time points in \code{ti} are
#'   returned.
#' @param km.prev Optional pre-fitted weighted KM result from [sv.km()].
#'
#' @return A list with components:
#' \describe{
#'   \item{fp}{Fitted propensity scores (length \eqn{n}).}
#'   \item{iw.or}{Weights used for the outcome regression model.}
#'   \item{km}{Weighted KM result from [sv.km()].}
#'   \item{tab.pr}{Matrix with one row per time point in \code{eval.ti} (or
#'     all event times if \code{eval.ti = NULL}) and three columns:
#'     \code{est0} (IPW estimate), \code{est} (AIPW estimate), \code{evar}
#'     (variance of the AIPW estimator). Access as \code{out$tab.pr}.}
#'   \item{influ0}{Influence function matrix for the IPW estimator
#'     (\eqn{n \times K}).}
#'   \item{influ}{Influence function matrix for the AIPW estimator
#'     (\eqn{n \times K}).}
#' }
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' @seealso [sv.regu()] for the high-dimensional (regularized) version.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:10)]))
#' out <- sv.nreg(simdata$Y, simdata$Delta, simdata$A, x,
#'                ploss = "cal", yloss = "ml", eval.ti = c(60, 90, 120))
#' out$tab.pr
#' }
#'
#' @export
sv.nreg <- function(yc, yb, tr, x, ploss = "cal", yloss = "ml", ti = NULL,
                    ps.prev = NULL, eval.ti = NULL, km.prev = NULL) {
  x <- cbind(x)
  if (is.null(ps.prev)) {
    ps.nreg <- glm.nreg(y = tr, x = x, iw = NULL, loss = ploss)
  } else {
    ps.nreg <- ps.prev
  }
  fp <- ps.nreg$fit
  if (ploss == "ml") {
    iw.or <- NULL
  } else {
    iw.or <- 1 / fp[tr == 1] - 1
  }

  if (is.null(km.prev)) {
    out.km <- sv.km(yc[tr == 1], yb[tr == 1], iw = 1 / fp[tr == 1], ti = ti)
  } else {
    out.km <- km.prev
  }
  if (is.null(eval.ti)) {
    m <- dim(out.km$tab)[1]
    indexs <- 1:m
  } else {
    m <- length(eval.ti)
    indexs <- sapply(eval.ti, findIndex, v = out.km$tab[, "time"])
  }

  n <- length(tr)
  est0   <- rep(NA, m)
  est    <- rep(NA, m)
  evar   <- rep(NA, m)
  influ0 <- matrix(NA, n, m)
  influ  <- matrix(NA, n, m)

  for (j in 1:m) {
    yj <- rep(NA, length(yc))
    yj[tr == 1] <- out.km$influ[, indexs[j]]

    or.nreg <- glm.nreg(yj[tr == 1], x[tr == 1, ], iw = iw.or, loss = yloss)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef)
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.nreg$coef))
    }
    out.aipw <- RCAL::mn.aipw(yj, tr, fp = fp, fo = fo)

    est0[j] <- out.aipw$ipw
    influ0[, j] <- est0[j]
    influ0[tr == 1, j] <- influ0[tr == 1, j] +
      (yj[tr == 1] - est0[j]) / fp[tr == 1] / out.aipw$one

    est[j]  <- out.aipw$est
    evar[j] <- out.aipw$var

    influ[, j] <- fo
    influ[tr == 1, j] <- influ[tr == 1, j] +
      (yj[tr == 1] - fo[tr == 1]) / fp[tr == 1]
  }

  tab.pr <- cbind(est0, est, evar)
  colnames(tab.pr) <- c("est0", "est", "evar")

  list(fp = fp, iw.or = iw.or, km = out.km,
       tab.pr = tab.pr, influ0 = influ0, influ = influ)
}


#' Regularized Calibrated AIPW Estimator for Survival Probabilities (High-Dimensional)
#'
#' Implements a regularized calibrated augmented inverse probability weighting (AIPW) for discrete-time
#' survival probabilities, using Lasso-penalized calibrated estimation with
#' 5-fold cross-validation for tuning parameter selection. Corresponds to the
#' RCAL and RCAL.lin estimators in Xu et al. (2026).
#'
#' @param yc An \eqn{n \times 1} vector of observed event or censoring times,
#'   \eqn{Y = \min(U, C)}.
#' @param yb An \eqn{n \times 1} binary event indicator vector (1 = event,
#'   0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator (1 = treated,
#'   0 = untreated).
#' @param x An \eqn{n \times p} covariate matrix (no intercept column).
#' @param ploss Loss function for propensity score estimation: \code{"ml"} or
#'   \code{"cal"}. Default \code{"cal"}.
#' @param yloss Loss function for outcome regression: \code{"gaus"} (linear,
#'   giving RCAL.lin with doubly robust variance) or \code{"ml"} (logistic,
#'   default, giving RCAL with model-assisted variance).
#' @param ti Optional vector of discrete event times. If \code{NULL}, all
#'   observed event times are used.
#' @param ps.prev Optional pre-fitted regularized PS result from
#'   \code{\link{glm.regu.cv}()}. If \code{NULL}, fitted internally.
#' @param eval.ti Optional vector of evaluation time points. If \code{NULL},
#'   all time points in \code{ti} are returned.
#' @param speed_up Logical. If \code{TRUE}, uses the \pkg{glmnet}-based solver
#'   for faster computation (recommended for high-dimensional data). Default
#'   \code{FALSE}. See the Details section of \code{\link{glm.regu}} for the
#'   algorithmic motivation.
#'
#' @return A list with the same structure as \code{\link{sv.nreg}()}: components
#'   \code{fp}, \code{iw.or}, \code{km}, \code{tab.pr} (matrix with one row per
#'   evaluation time and columns \code{est0}, \code{est}, \code{evar}),
#'   \code{influ0}, and \code{influ}.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @seealso [sv.nreg()] for the low-dimensional (non-regularized) version.
#'
#' @examples
#' \donttest{
#' data(simdata)
#' set.seed(123)
#' x <- scale(as.matrix(simdata[, -(1:3)]))
#' out <- sv.regu(simdata$Y, simdata$Delta, simdata$A, x,
#'                ploss = "cal", yloss = "ml", eval.ti = c(60, 90, 120),
#'                speed_up = TRUE)
#' out$tab.pr
#' }
#'
#' @export
sv.regu <- function(yc, yb, tr, x, ploss = "cal", yloss = "ml", ti = NULL,
                    ps.prev = NULL, eval.ti = NULL, speed_up = FALSE) {
  x <- cbind(x)
  if (is.null(ps.prev)) {
    ps.regu <- glm.regu.cv(fold = 5, nrho = 21, y = tr, x = x, iw = NULL,
                           loss = ploss, speed_up = speed_up)
  } else {
    ps.regu <- ps.prev
  }
  fp <- ps.regu$sel.fit[, 1]

  if (ploss == "ml") {
    iw.or <- NULL
  } else {
    iw.or <- 1 / fp[tr == 1] - 1
  }

  out.km <- sv.km(yc[tr == 1], yb[tr == 1], iw = 1 / fp[tr == 1], ti = ti)
  if (is.null(eval.ti)) {
    m <- dim(out.km$tab)[1]
    indexs <- 1:m
  } else {
    m <- length(eval.ti)
    indexs <- sapply(eval.ti, findIndex, v = out.km$tab[, "time"])
  }

  n <- length(tr)
  est0   <- rep(NA, m)
  est    <- rep(NA, m)
  evar   <- rep(NA, m)
  influ0 <- matrix(NA, n, m)
  influ  <- matrix(NA, n, m)

  for (j in 1:m) {
    yj <- rep(NA, length(yc))
    yj[tr == 1] <- out.km$influ[, indexs[j]]

    or.regu <- glm.regu.cv(fold = 5, nrho = 21, y = yj[tr == 1],
                           x = x[tr == 1, ], iw = iw.or, loss = yloss,
                           speed_up = speed_up)
    if (yloss == "gaus") {
      fo <- c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1])
    } else {
      fo <- expit(c(cbind(rep(1, length(yc)), x) %*% or.regu$sel.bet[, 1]))
    }

    out.aipw <- RCAL::mn.aipw(yj, tr, fp = fp, fo = fo)

    est0[j] <- out.aipw$ipw
    influ0[, j] <- est0[j]
    influ0[tr == 1, j] <- influ0[tr == 1, j] +
      (yj[tr == 1] - est0[j]) / fp[tr == 1] / out.aipw$one

    est[j]  <- out.aipw$est
    evar[j] <- out.aipw$var

    influ[, j] <- fo
    influ[tr == 1, j] <- influ[tr == 1, j] +
      (yj[tr == 1] - fo[tr == 1]) / fp[tr == 1]
  }

  tab.pr <- cbind(est0, est, evar)
  colnames(tab.pr) <- c("est0", "est", "evar")

  list(fp = fp, iw.or = iw.or, km = out.km,
       tab.pr = tab.pr, influ0 = influ0, influ = influ)
}


#' Calibrated IPW Estimator for Survival Probabilities
#'
#' Implements a calibrated inverse probability weighting (IPW) estimator
#' for discrete-time survival probabilities without augmentation. The pseudo-
#' outcomes \eqn{U} returned by this function are used internally by
#' [hz.aipw.nreg()] and [hz.aipw.regu()] for log-hazard ratio estimation.
#'
#' @param yc An \eqn{n \times 1} vector of observed times.
#' @param yb An \eqn{n \times 1} binary event indicator (1 = event, 0 = censored).
#' @param tr An \eqn{n \times 1} binary treatment indicator.
#' @param x An \eqn{n \times p} covariate matrix (no intercept).
#' @param ploss Loss function for propensity score estimation: \code{"ml"} or \code{"cal"}.
#'   Default \code{"cal"}.
#' @param ti Optional discrete time grid. If \code{NULL}, all event times used.
#' @param ps.prev Optional pre-fitted PS result from \code{\link{glm.nreg}()}
#'   (if \code{is.penalty = FALSE}) or \code{\link{glm.regu.cv}()} (if
#'   \code{is.penalty = TRUE}). If \code{NULL}, fitted internally.
#' @param is.penalty Logical. If \code{TRUE}, uses regularized (Lasso) PS
#'   estimation via \code{\link{glm.regu.cv}()}; otherwise uses non-regularized
#'   via \code{\link{glm.nreg}()}. Default \code{TRUE}.
#' @param speed_up Logical. If \code{TRUE} and \code{is.penalty = TRUE}, uses
#'   the \pkg{glmnet}-based solver. Default \code{FALSE}. See the Details
#'   section of \code{\link{glm.regu}} for the algorithmic motivation.
#'
#' @return A list with components:
#' \describe{
#'   \item{fp}{Fitted propensity scores (length \eqn{n}).}
#'   \item{km}{Weighted KM result from [sv.km()].}
#'   \item{tab.pr}{Matrix with one row per time point and columns \code{est}
#'     (IPW survival estimate) and \code{evar} (variance).}
#'   \item{influ}{Influence function matrix (\eqn{n \times K}).}
#'   \item{U}{Pseudo-outcome matrix (\eqn{n \times K}) used internally by
#'     \code{\link{hz.aipw.nreg}()} and \code{\link{hz.aipw.regu}()} for
#'     log-hazard ratio estimation.}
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
#' @examples
#' \donttest{
#' data(simdata)
#' x <- scale(as.matrix(simdata[, paste0("X", 1:10)]))
#' out <- sv.ipw(simdata$Y, simdata$Delta, simdata$A, x,
#'               ploss = "cal", is.penalty = FALSE)
#' head(out$fp)          # fitted propensity scores
#' head(out$tab.pr)      # IPW survival estimates
#' }
#'
#' @export
sv.ipw <- function(yc, yb, tr, x, ploss = "cal", ti = NULL,
                   ps.prev = NULL, is.penalty = TRUE, speed_up = FALSE) {
  x <- cbind(x)
  if (is.null(ps.prev)) {
    if (is.penalty) {
      ps <- glm.regu.cv(fold = 5, nrho = 21, y = tr, x = x, iw = NULL,
                        loss = ploss, speed_up = speed_up)
      fp <- ps$sel.fit[, 1]
    } else {
      ps <- glm.nreg(y = tr, x = x, iw = NULL, loss = ploss)
      fp <- ps$fit
    }
  } else {
    ps <- ps.prev
    if (is.penalty) {
      fp <- ps$sel.fit[, 1]
    } else {
      fp <- ps$fit
    }
  }

  out.km <- sv.km(yc[tr == 1], yb[tr == 1], iw = 1 / fp[tr == 1], ti = ti)
  m <- dim(out.km$tab)[1]
  n <- length(tr)
  est    <- rep(NA, m)
  evar   <- rep(NA, m)
  U      <- matrix(NA, n, m)
  influ  <- matrix(0, n, m)

  for (j in 1:m) {
    U[tr == 1, j] <- out.km$influ[, j]
    out.ipw <- mn.ipw2(U[, j], tr, fp = fp)
    est[j]    <- out.ipw$est
    evar[j]   <- out.ipw$var
    influ[, j] <- out.ipw$influ
  }

  tab.pr <- cbind(est, evar)
  colnames(tab.pr) <- c("est", "evar")
  list(fp = fp, km = out.km, tab.pr = tab.pr, influ = influ, U = U)
}

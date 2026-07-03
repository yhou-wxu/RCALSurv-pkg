#' RCALSurv: Regularized Calibrated Estimation for Causal Survival Analysis
#'
#' Regularized calibrated estimation for causal inference with time-to-event
#' outcomes in observational studies.
#'
#' @details
#' The R package RCALSurv can be used for two main tasks:
#'
#' - to estimate treatment-specific marginal survival probabilities
#'   \eqn{S_{ak} = P\{U^{(a)} > u_k\}} for \eqn{a = 0, 1}, where
#'   \eqn{U^{(a)}} is the potential event time under treatment \eqn{a} and
#'   \eqn{u_1 < \cdots < u_K} are discrete event times,
#' - to estimate a log hazard-ratio parameter
#'   \eqn{\breve{\theta}_{\mathrm{wBP}}} as defined in Xu et al. (2026),
#'   Section 3.
#'
#' There are three high-level functions for the first task:
#'
#' - [sv.km()]: Kaplan-Meier (KM) and weighted KM (wKM),
#' - [sv.nreg()]: calibrated AIPW estimators (CAL, CAL.lin),
#'   appropriate for low-dimensional settings,
#' - [sv.regu()]: regularized calibrated AIPW estimators (RCAL, RCAL.lin),
#'   designed for high-dimensional settings where the number of covariates is
#'   close to or exceeds the sample size.
#'
#' The function [sv.km()] provides the unadjusted (KM) and inverse-probability
#' weighted (wKM) baselines. The functions [sv.nreg()] and [sv.regu()] implement
#' calibrated augmented IPW estimators in the low- and high-dimensional settings
#' respectively.
#'
#' There are five high-level functions for the second task:
#'
#' - [hz.bp()]: Breslow-Peto (BP) and weighted Breslow-Peto (wBP),
#' - [hz.nreg()]: calibrated estimators (CAL, CAL.lin),
#'   appropriate for low-dimensional settings,
#' - [hz.aipw.nreg()]: weighted-only and augmented calibrated estimators,
#'   appropriate for low-dimensional settings (non-regularized counterpart
#'   of [hz.aipw.regu()]),
#' - [hz.regu()]: first regularized calibrated method for high-dimensional
#'   settings (computationally intensive),
#' - [hz.aipw.regu()]: second high-dimensional method, returning both the
#'   weighted-only regularized calibrated estimator (RCw) and the augmented
#'   regularized calibrated estimator (RCa).
#'
#' The package also provides lower-level functions for fitting propensity score
#' and outcome regression models:
#'
#' - [glm.nreg()]: non-regularized GLM with Gaussian, maximum-likelihood
#'   logistic, or calibrated loss,
#' - [glm.regu()]: Lasso-regularized GLM,
#' - [glm.regu.cv()]: cross-validated tuning parameter selection for the
#'   regularized GLM.
#'
#' See the vignette for details on the above functions.
#'
#' Two utility functions support simulation studies based on the
#' data-generating process of Section 7 of Xu et al. (2026):
#'
#' - [simu.data()]: generate synthetic survival data,
#' - [simu.true.values()]: compute true marginal survival probabilities and
#'   log-hazard ratio via Monte Carlo integration.
#'
#' @references
#' Xu, W., Zhang, Y., Gerhard, T., and Tan, Z. (2026). Re-examining and
#' calibrating weighted survival analysis for causal inference.
#' \url{https://arxiv.org/abs/2605.15702}
#'
#' Tan, Z. (2020). Regularized calibrated estimation of propensity scores with
#' model misspecification and high-dimensional data. \emph{Biometrika}, 107,
#' 137--158.
#'
#' Tan, Z. and Sun, B. (2020). \emph{RCAL: Regularized Calibrated Estimation}.
#' R package version 2.0. \url{https://CRAN.R-project.org/package=RCAL}.
#'
#' @importFrom trust trust
#' @importFrom glmnet glmnet
#' @importFrom stats lm sd
#'
#' @docType package
#' @name RCALSurv-package
#' @aliases RCALSurv
"_PACKAGE"

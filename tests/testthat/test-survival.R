## All tests use the package dataset simdata.

# Shared setup: load and prepare low-dimensional inputs from simdata once
local_data <- local({
  data(simdata)
  list(
    yc = simdata$Y,
    yb = simdata$Delta,
    tr = simdata$A,
    x  = scale(as.matrix(simdata[, paste0("X", 1:10)]))
  )
})

test_that("sv.km returns valid survival probabilities", {
  out <- sv.km(local_data$yc[local_data$tr == 1],
               local_data$yb[local_data$tr == 1])
  expect_type(out, "list")
  expect_named(out, c("iw", "tab", "tab.pr", "influ"))
  expect_true(all(out$tab.pr[, "surv.pr"] >= 0))
  expect_true(all(out$tab.pr[, "surv.pr"] <= 1))
  expect_equal(ncol(out$tab), 3)
  expect_equal(colnames(out$tab), c("time", "risk", "surv"))
})

test_that("sv.km with weights returns valid results", {
  n1  <- sum(local_data$tr == 1)
  out <- sv.km(local_data$yc[local_data$tr == 1],
               local_data$yb[local_data$tr == 1],
               iw = rep(2, n1))
  expect_true(all(out$tab.pr[, "surv.pr"] >= 0))
  expect_true(all(out$tab.pr[, "surv.pr"] <= 1))
})

test_that("glm.nreg converges with cal loss", {
  out <- glm.nreg(local_data$tr, local_data$x, loss = "cal")
  expect_named(out, c("coef", "fit", "conv"))
  expect_length(out$coef, ncol(local_data$x) + 1)
  expect_true(all(out$fit > 0 & out$fit < 1))
})

test_that("glm.nreg converges with ml loss", {
  out <- glm.nreg(local_data$tr, local_data$x, loss = "ml")
  expect_named(out, c("coef", "fit", "conv"))
  expect_true(all(out$fit > 0 & out$fit < 1))
})

test_that("glm.nreg converges with gaus loss", {
  out <- glm.nreg(local_data$yc, local_data$x, loss = "gaus")
  expect_named(out, c("coef", "fit", "conv"))
})

test_that("hz.bp returns expected structure", {
  out <- hz.bp(local_data$yc, local_data$yb, local_data$tr)
  expect_named(out, c("km1", "km0", "est", "evar", "evar.b"))
  expect_length(out$est, 1)
  expect_true(out$evar > 0)
  expect_true(out$evar.b > 0)
})

test_that("glm.regu speed_up=TRUE produces valid fit", {
  out <- glm.regu(local_data$tr, local_data$x,
                  loss = "cal", rhos = 0.05, speed_up = TRUE)
  expect_named(out, c("iter", "conv", "inter", "bet", "fit", "eta",
                      "tau", "obj.train", "pen", "obj",
                      "fit.test", "eta.test", "obj.test"))
  expect_length(out$bet, ncol(local_data$x))
  expect_true(all(out$fit > 0 & out$fit < 1))
})

# Note: glm.regu(speed_up=FALSE) delegates to RCAL::glm.regu. RCAL's internal
# asd() algorithm indexes rho[nz+j] out of bounds when rhos is a scalar and
# the active set grows, so direct unit tests with a single rho value are not
# feasible. The named-argument fix is verified via glm.regu.cv below.

test_that("glm.regu.cv speed_up=FALSE (RCAL default path) produces valid fit", {
  out <- glm.regu.cv(fold = 5, nrho = 10,
                     y = local_data$tr, x = local_data$x,
                     loss = "cal", speed_up = FALSE)
  expect_true(is.list(out))
  expect_true(!is.null(out$sel.bet))
  expect_true(!is.null(out$sel.fit))
})

test_that("sv.nreg returns requested evaluation times with expected columns", {
  out <- sv.nreg(local_data$yc, local_data$yb, local_data$tr, local_data$x,
                 ploss = "cal", yloss = "ml", eval.ti = c(60, 90, 120))
  expect_named(out, c("fp", "iw.or", "km", "tab.pr", "influ0", "influ"))
  expect_equal(dim(out$tab.pr), c(3, 3))
  expect_equal(colnames(out$tab.pr), c("est0", "est", "evar"))
  expect_true(all(out$tab.pr[, "est"] >= 0))
  expect_true(all(out$tab.pr[, "est"] <= 1))
})

test_that("hz.aipw.nreg returns IPW and AIPW estimates", {
  out <- hz.aipw.nreg(local_data$yc, local_data$yb, local_data$tr, local_data$x,
                      ploss = "cal", yloss = "gaus")
  expect_named(out, c("mn1", "mn0", "est0", "est", "evar0", "evar"))
  expect_length(out$est0, 1)
  expect_length(out$est, 1)
  expect_true(out$evar0 > 0)
  expect_true(out$evar > 0)
})

test_that("simdata has the documented structure", {
  data(simdata)
  expect_s3_class(simdata, "data.frame")
  expect_equal(dim(simdata), c(1000, 203))
  expect_equal(names(simdata)[1:3], c("Y", "Delta", "A"))
})

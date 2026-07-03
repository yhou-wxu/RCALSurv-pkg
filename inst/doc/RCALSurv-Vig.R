## ----setup-data, cache=TRUE---------------------------------------------------
library(RCALSurv)
data(simdata)
dim(simdata)
head(simdata[, 1:6])

## ----prep-low, cache=TRUE-----------------------------------------------------
yc <- simdata$Y
yb <- simdata$Delta
tr <- simdata$A
x.low <- scale(as.matrix(simdata[, paste0("X", 1:10)]))
# Evaluation times used for reporting survival probabilities
eval.ti <- c(60, 90, 120)

## ----km-low, cache=TRUE-------------------------------------------------------
km1 <- sv.km(yc[tr == 1], yb[tr == 1])
km0 <- sv.km(yc[tr == 0], yb[tr == 0])

## ----wkm-low, cache=TRUE, message=FALSE---------------------------------------
ps.low <- glm.nreg(tr, x.low, loss = "ml")
iw.low <- ifelse(tr == 1, 1 / ps.low$fit, 1 / (1 - ps.low$fit))

wkm1 <- sv.km(yc[tr == 1], yb[tr == 1], iw = iw.low[tr == 1])
wkm0 <- sv.km(yc[tr == 0], yb[tr == 0], iw = iw.low[tr == 0])

## ----callin-low, cache=TRUE, message=FALSE------------------------------------
callin1 <- sv.nreg(yc, yb, tr, x.low, ploss = "cal", yloss = "gaus",
                   eval.ti = eval.ti)
callin0 <- sv.nreg(yc, yb, 1 - tr, x.low, ploss = "cal", yloss = "gaus",
                   eval.ti = eval.ti)

## ----surv-table-low, cache=TRUE-----------------------------------------------
pick_surv <- function(out, times) {
  idx <- sapply(times, function(t) which(out$tab[, "time"] >= t)[1])
  out$tab.pr[idx, "surv.pr"]
}
pick_surv_evar <- function(out, times) {
  idx <- sapply(times, function(t) which(out$tab[, "time"] >= t)[1])
  out$tab.pr[idx, "surv.evar.r"]
}
make_ci <- function(est, evar) {
  paste0("(", round(est - z * sqrt(evar), 3), ", ",
         round(est + z * sqrt(evar), 3), ")")
}

z <- qnorm(0.975)
surv_low <- data.frame(
  Time     = rep(eval.ti, 3),
  Method   = rep(c("KM", "wKM", "CAL.lin"), each = length(eval.ti)),
  Estimate = round(c(
    pick_surv(km1, eval.ti),
    pick_surv(wkm1, eval.ti),
    callin1$tab.pr[, "est"]
  ), 3),
  CI_95 = c(
    make_ci(pick_surv(km1, eval.ti),   pick_surv_evar(km1, eval.ti)),
    make_ci(pick_surv(wkm1, eval.ti),  pick_surv_evar(wkm1, eval.ti)),
    make_ci(callin1$tab.pr[, "est"],   callin1$tab.pr[, "evar"])
  )
)
print(surv_low, row.names = FALSE)

## ----hz-low, cache=TRUE, message=FALSE----------------------------------------
bp.low <- hz.bp(yc, yb, tr)
wbp.low <- hz.bp(yc, yb, tr, iw = iw.low)

## ----callin-hz-low, cache=TRUE, message=FALSE---------------------------------
callin.hz.low <- hz.nreg(yc, yb, tr, x.low, ploss = "cal", yloss = "gaus")

## ----hz-table-low, cache=TRUE-------------------------------------------------
hz_low <- data.frame(
  Method = c("BP", "wBP", "CAL.lin"),
  Estimate = round(c(bp.low$est, wbp.low$est, callin.hz.low$est), 4),
  SE = round(sqrt(c(bp.low$evar, wbp.low$evar, callin.hz.low$evar)), 4),
  CI_95 = c(
    make_ci(bp.low$est, bp.low$evar),
    make_ci(wbp.low$est, wbp.low$evar),
    make_ci(callin.hz.low$est, callin.hz.low$evar)
  )
)
print(hz_low, row.names = FALSE)

## ----cal-hz-low, cache=TRUE, message=FALSE------------------------------------
cal.hz.low <- hz.nreg(yc, yb, tr, x.low, ploss = "cal", yloss = "ml")

## ----aipw-hz-low, cache=TRUE, message=FALSE-----------------------------------
out.aipw.low <- hz.aipw.nreg(yc, yb, tr, x.low, ploss = "cal",
                              yloss = "gaus")

## ----hz-table-low-all, cache=TRUE---------------------------------------------
hz_low_all <- data.frame(
  Method = c("BP", "wBP", "CAL.lin", "CAL", "RCw", "RCa"),
  Estimate = round(c(bp.low$est, wbp.low$est, callin.hz.low$est,
                     cal.hz.low$est,
                     out.aipw.low$est0, out.aipw.low$est), 4),
  SE = round(sqrt(c(bp.low$evar, wbp.low$evar, callin.hz.low$evar,
                    cal.hz.low$evar,
                    out.aipw.low$evar0, out.aipw.low$evar)), 4)
)
print(hz_low_all, row.names = FALSE)

## ----prep-high, cache=TRUE----------------------------------------------------
x.high <- scale(as.matrix(simdata[, paste0("X", 1:200)]))
set.seed(123)

## ----wkm-high, cache=TRUE, message=FALSE--------------------------------------
ps.high <- glm.regu.cv(5, nrho = 10, y = tr, x = x.high, loss = "cal")
iw.high <- ifelse(tr == 1, 1 / ps.high$sel.fit[, 1],
                  1 / (1 - ps.high$sel.fit[, 1]))

wkm1.high <- sv.km(yc[tr == 1], yb[tr == 1], iw = iw.high[tr == 1])
wkm0.high <- sv.km(yc[tr == 0], yb[tr == 0], iw = iw.high[tr == 0])

## ----rcallin-high, cache=TRUE, message=FALSE----------------------------------
rcallin1 <- sv.regu(yc, yb, tr, x.high, ploss = "cal", yloss = "gaus",
                    eval.ti = eval.ti)
rcallin0 <- sv.regu(yc, yb, 1 - tr, x.high, ploss = "cal", yloss = "gaus",
                    eval.ti = eval.ti)

## ----surv-table-high, cache=TRUE----------------------------------------------
surv_high <- data.frame(
  Time     = rep(eval.ti, 2),
  Method   = rep(c("wKM", "RCAL.lin"), each = length(eval.ti)),
  Estimate = round(c(
    pick_surv(wkm1.high, eval.ti),
    rcallin1$tab.pr[, "est"]
  ), 3),
  CI_95 = c(
    make_ci(pick_surv(wkm1.high, eval.ti), pick_surv_evar(wkm1.high, eval.ti)),
    make_ci(rcallin1$tab.pr[, "est"],      rcallin1$tab.pr[, "evar"])
  )
)
print(surv_high, row.names = FALSE)

## ----wbp-high, cache=TRUE, message=FALSE--------------------------------------
wbp.high <- hz.bp(yc, yb, tr, iw = iw.high)

## ----hz-rca-high, cache=TRUE, message=FALSE-----------------------------------
out.rcaipw <- hz.aipw.regu(yc, yb, tr, x.high, ploss = "cal",
                           yloss = "gaus")

## ----hz-table-high, cache=TRUE------------------------------------------------
hz_high <- data.frame(
  Method = c("wBP", "RCw", "RCa"),
  Estimate = round(c(wbp.high$est, out.rcaipw$est0, out.rcaipw$est), 4),
  SE = round(sqrt(c(wbp.high$evar, out.rcaipw$evar0, out.rcaipw$evar)), 4),
  CI_95 = c(
    make_ci(wbp.high$est, wbp.high$evar),
    make_ci(out.rcaipw$est0, out.rcaipw$evar0),
    make_ci(out.rcaipw$est, out.rcaipw$evar)
  )
)
print(hz_high, row.names = FALSE)


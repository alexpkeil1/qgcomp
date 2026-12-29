cat("# survival scoping test\n")
# Bare Surv() must work when the survival package is NOT attached.
# An earlier file sourced by runtests.R may have attached it, so detach first.
if ("package:survival" %in% search()) detach("package:survival")
library("qgcomp")
stopifnot(!"package:survival" %in% search())

set.seed(50)
N <- 100
dat <- data.frame(time = (tmg <- pmin(.1, rweibull(N, 10, 0.1))),
                  d = 1.0*(tmg < 0.1), x1 = runif(N), x2 = runif(N), w = 1)
X <- c("x1", "x2")

a <- qgcomp.cox.noboot(Surv(time, d) ~ x1 + x2, expnms = X, data = dat)
b <- qgcomp.cox.noboot(Surv(time, d) ~ x1 + x2, expnms = X, data = dat, weights = w)
stopifnot(all.equal(coef(a), coef(b)))

for (p in c(FALSE, TRUE)) {
  fit <- qgcomp.cox.boot(Surv(time, d) ~ x1 + x2, expnms = X, data = dat, weights = w,
                         B = 2, MCsize = 200, parallel = p, parplan = p)
  stopifnot(inherits(fit, "qgcompfit"))
}

qd <- quantize(dat, X)$data
m <- coxmsm_fit(Surv(time, d) ~ x1 + x2, qdata = qd, intvals = 0:3, expnms = X, MCsize = 200)
stopifnot(inherits(m$msmfit, "coxph"))
cat("done\n")

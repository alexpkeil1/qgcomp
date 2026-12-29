cat("# cox boot vs noboot test\n")
library("qgcomp")
# With no non-exposure covariates, the simulation-based MSM hazard ratio should
# be close to the sum of the conditional coefficients.
set.seed(50)
N <- 200
dat <- data.frame(time = (tmg <- pmin(.1, rweibull(N, 10, 0.1))),
                  d = 1.0*(tmg < 0.1), x1 = runif(N), x2 = runif(N))
X <- c("x1", "x2")
f <- survival::Surv(time, d) ~ x1 + x2

a <- qgcomp.cox.noboot(f, expnms = X, data = dat)
set.seed(123)
b <- qgcomp.cox.boot(f, expnms = X, data = dat, B = 2, MCsize = 5000, seed = 1)
cat("noboot:", coef(a), " boot:", coef(b), "\n")
stopifnot(abs(unname(coef(a)) - unname(coef(b))) < 0.1)
cat("done\n")

cat("# cox seed reproducibility test\n")
library("qgcomp")
# The same `seed` argument should give the same result, whatever the state of the
# global random number generator. 
set.seed(50)
N <- 60
dat <- data.frame(time = (tmg <- pmin(.1, rweibull(N, 10, 0.1))),
                  d = 1.0*(tmg < 0.1), x1 = runif(N), x2 = runif(N))
run <- function(bootseed) {
  set.seed(1)
  qgcomp.cox.boot(survival::Surv(time, d) ~ x1 + x2, expnms = c("x1", "x2"),
                  data = dat, B = 2, MCsize = 200, seed = bootseed)
}
a <- run(1)
b <- run(2)
# should be the same
stopifnot(all.equal(coef(a), coef(b)))



run2 <- function(bootseed) {
  set.seed(bootseed)
  qgcomp.cox.boot(survival::Surv(time, d) ~ x1 + x2, expnms = c("x1", "x2"),
                  data = dat, B = 2, MCsize = 200, seed = 1)
}
a <- run2(1)
b <- run2(2)
stopifnot(all.equal(a$var.psi, b$var.psi))
cat("done\n")

cat("# estimating equation model bounds test\n")
library("qgcomp")
set.seed(50)
N <- 200
dat <- data.frame(x1 = runif(N), x2 = runif(N), z = runif(N))
dat$y <- dat$x1 + dat$x2 + dat$z + rnorm(N)

obj <- qgcomp.glm.ee(y ~ x1 + x2 + z, expnms = c("x1", "x2"), data = dat,
                     q = 4, family = gaussian())
set.seed(1)
bnd <- modelbound.ee(obj)

stopifnot(nrow(bnd) == 4)
stopifnot(all(bnd$ll.pw < bnd$m), all(bnd$m < bnd$ul.pw))
stopifnot(all(bnd$ll.simul <= bnd$m), all(bnd$m <= bnd$ul.simul))
# at quantile 0 the standard error is that of the MSM intercept (Monte Carlo)
stopifnot(all.equal(bnd$se.pw[1], unname(sqrt(vcov(obj)[1, 1])), tolerance = 0.05))
cat("done\n")

cat("# estimating equation model bounds test: log and logit links\n")
library("qgcomp")
set.seed(50)
N <- 300
dat <- data.frame(x1 = runif(N), x2 = runif(N), z = runif(N))
dat$y <- rbinom(N, 1, plogis(-1 + dat$x1 + dat$x2 + dat$z))
dat$count <- rpois(N, exp(1 + 0.5 * dat$x1 + 0.3 * dat$z))
Xnm <- c("x1", "x2")

check <- function(f, family, rr, est) {
  args <- list(f, expnms = Xnm, data = dat, q = 4, family = family, rr = rr)
  ee <- do.call(qgcomp.glm.ee, args)
  boot <- do.call(qgcomp.glm.boot, c(args, B = 5, seed = 1))
  bnd <- modelbound.ee(ee)
  # linear predictor of the MSM, which is the same for the bootstrap version
  linpred <- as.numeric(coef(ee)[1] + coef(ee)[2] * 0:3)
  stopifnot(all.equal(bnd$linpred, linpred))
  stopifnot(all.equal(bnd[[est]], exp(linpred)))
  stopifnot(all.equal(bnd[[est]], modelbound.boot(boot)[[est]], tolerance = 1e-4))
  stopifnot(all(bnd$ll.pw < bnd[[est]]), all(bnd[[est]] < bnd$ul.pw))
  stopifnot(all(bnd$ll.simul <= bnd[[est]]), all(bnd[[est]] <= bnd$ul.simul))
}
check(y ~ x1 + x2 + z, "binomial", TRUE, "r")
check(y ~ x1 + x2 + z, "binomial", FALSE, "o")
check(count ~ x1 + x2 + z, "poisson", FALSE, "r")
cat("done\n")

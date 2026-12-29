cat("# weights test\n")
library("qgcomp")
set.seed(50)
N <- 100
dat <- data.frame(time = (tmg <- pmin(.1, rweibull(N, 10, 0.1))),
                  d = 1.0*(tmg < 0.1), x1 = runif(N), x2 = runif(N), z = runif(N))
dat$wt <- runif(N) * 40
dat$wt <- dat$wt / mean(dat$wt)
dat$wt2 <- 1
expnms <- c("x1", "x2")

##### binomial
f0 <- d ~ x1 + x2
obj0a <- qgcomp.noboot(f0, expnms = expnms, data = dat, family = binomial())
obj0b <- qgcomp.noboot(f0, expnms = expnms, data = dat, weights = wt2, family = binomial())
obj0c <- qgcomp.noboot(f0, expnms = expnms, data = dat, weights = wt, family = binomial())
stopifnot(all.equal(coef(obj0a), coef(obj0b), check.names = FALSE, tolerance = 1e-4))
stopifnot(!isTRUE(all.equal(coef(obj0a), coef(obj0c), check.names = FALSE, tolerance = 1e-4)))

##### survival: integer case weights must match replicated rows (Breslow ties)
qd <- quantize(dat, expnms)$data
qd$w <- sample(1:3, N, replace = TRUE)
rows <- qd[rep(seq_len(N), qd$w), ]
f1 <- survival::Surv(time, d) ~ x1 + x2
obj1a <- qgcomp.cox.noboot(f1, expnms = expnms, data = qd, q = NULL, weights = w, ties = "breslow")
obj1b <- qgcomp.cox.noboot(f1, expnms = expnms, data = rows, q = NULL, ties = "breslow")
stopifnot(all.equal(coef(obj1a), coef(obj1b), check.names = FALSE, tolerance = 1e-6))

##### zero inflated: unit weights must not change the fit
set.seed(51)
dat$y <- rbinom(N, 1, 0.7) * rpois(N, 2)
f2 <- y ~ x1 + x2 | x1 + x2
obj2a <- qgcomp.zi.noboot(f2, expnms = expnms, data = dat, dist = "poisson")
obj2b <- qgcomp.zi.noboot(f2, expnms = expnms, data = dat, dist = "poisson", weights = wt2)
stopifnot(all.equal(obj2a$coef, obj2b$coef, tolerance = 1e-4))
cat("done\n")

cat("# tobit test\n")
library("qgcomp")
set.seed(50)
N <- 200
dat <- data.frame(x1 = runif(N), x2 = runif(N), z = runif(N))
dat$y <- pmax(0, dat$x1 + dat$x2 + rnorm(N) - 1)   # left-censored at 0
X <- c("x1", "x2")

obj <- qgcomp.tobit.noboot(y ~ x1 + x2 + z, expnms = X, data = dat, left = 0)
ref <- AER::tobit(y ~ x1 + x2 + z, data = quantize(dat, X)$data, left = 0)
stopifnot(all.equal(unname(obj$psi["psi1"]), sum(coef(ref)[X]), tolerance = 1e-5))

# mice.impute.tobit is an alias; the imputation itself is tested in test_mice.R
stopifnot(identical(mice.impute.tobit, mice.impute.leftcenslognorm))
cat("done\n")

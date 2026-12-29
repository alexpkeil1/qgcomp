cat("# multinomial test\n")
library("qgcomp")
set.seed(50)
N <- 200
dat <- data.frame(x1 = runif(N), x2 = runif(N), z = runif(N))
dat$y <- factor(sample(c("a", "b", "c"), N, replace = TRUE))
X <- c("x1", "x2")

obj <- qgcomp.multinomial.noboot(y ~ x1 + x2 + z, expnms = X, data = dat)
ref <- nnet::multinom(y ~ x1 + x2 + z, data = quantize(dat, X)$data, trace = FALSE)
psi <- rowSums(coef(ref)[, X])
stopifnot(all.equal(unname(obj$psi), unname(psi), tolerance = 1e-4))

# variance of each psi is the sum of the matching block of the covariance matrix
V <- vcov(ref)
for (lev in c("b", "c")) {
  nm <- paste0(lev, ":", X)
  stopifnot(all.equal(unname(obj$var.psi[lev]), sum(V[nm, nm]), tolerance = 1e-4))
}

# Wald tests, recomputed by hand
S <- obj$covmat.psi
jt <- joint_test(obj)
stopifnot(jt$df == 2)
stopifnot(all.equal(jt$chisq, as.numeric(t(obj$psi) %*% solve(S) %*% obj$psi)))
ht <- homogeneity_test(obj)
stopifnot(ht$df == 1)
stopifnot(all.equal(ht$chisq,
                    unname(diff(obj$psi))^2 / (S[1, 1] + S[2, 2] - 2 * S[1, 2]),
                    check.attributes = FALSE))

# bootstrap version: smoke test only (B is far too small for inference)
boot <- qgcomp.multinomial.boot(y ~ x1 + x2 + z, expnms = X, data = dat,
                                B = 5, seed = 1)
stopifnot(inherits(boot, "qgcompmultfit"), length(boot$psi) == 2)
stopifnot(all(is.finite(boot$psi)), all(is.finite(boot$var.psi)))
cat("done\n")

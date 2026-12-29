cat("# bug fix tests\n")
library("qgcomp")
library("AER") # for the AER::tobit reference fit
X <- c("x1", "x2")

set.seed(50)
N <- 200
dat <- data.frame(x1 = runif(N), x2 = runif(N), z = runif(N))
dat$y <- dat$x1 + dat$x2 + dat$z + rnorm(N)
dat$ycens <- pmax(0, dat$y - 1)
dat$count <- rnbinom(N, size = 1, mu = 3) * rbinom(N, 1, 0.8)
dat$cat <- factor(sample(c("a", "b", "c"), N, replace = TRUE))
dat$time <- pmin(.1, rweibull(N, 10, 0.1))
dat$d <- 1.0 * (dat$time < 0.1)
dat$cl <- rep(1:40, each = 5)
qd <- quantize(dat, X)$data

cat("## split_data keeps clusters together\n")
cdat <- data.frame(id = rep(1:20, times = sample(1:5, 20, replace = TRUE)))
spl <- split_data(cdat, cluster = "id", prop.train = 0.6)
stopifnot(length(intersect(spl$traindata$id, spl$validdata$id)) == 0)
stopifnot(length(unique(spl$traindata$id)) == 12)
stopifnot(nrow(spl$traindata) + nrow(spl$validdata) == nrow(cdat))

cat("## zero-inflated pointwise bars\n")
zfit <- qgcomp.zi.boot(count ~ x1 + x2 | x1 + x2, expnms = X, data = dat,
                       dist = "poisson", B = 5, MCsize = 1000, seed = 1)
pw <- pointwisebound.boot(zfit, pointwiseref = 1)
bars <- qgcomp:::.plot.zi.pw.boot(zfit, alpha = 0.05, pointwiseref = 1)$errobar$data
stopifnot(all.equal(as.numeric(bars$ymin), as.numeric(pw$ey[1] * pw$ll.rr)))
stopifnot(all.equal(as.numeric(bars$ymax), as.numeric(pw$ey[1] * pw$ul.rr)))

cat("## predict with newdata, estimating equations\n")
efit <- qgcomp.glm.ee(y ~ x1 + x2 + z, expnms = X, data = dat, q = 4)
nd <- dat[1:10, c("x1", "x2", "z")]
qnd <- quantize(nd, X, q = NULL, breaks = efit$breaks)$data
truth <- as.numeric(model.matrix(~ x1 + x2 + z, qnd) %*% coef(efit$fit))
stopifnot(all.equal(as.numeric(predict(efit, newdata = nd)), truth))
stopifnot(all.equal(as.numeric(predict(efit$fit, newdata = nd)), truth))
# exposures that were not quantized when fitting
efit0 <- qgcomp.glm.ee(y ~ x1 + x2 + z, expnms = X, data = qd, q = NULL, verbose = FALSE)
p0 <- as.numeric(predict(efit0, newdata = qd[1:10, ]))
stopifnot(all.equal(p0, as.numeric(model.matrix(~ x1 + x2 + z, qd[1:10, ]) %*% coef(efit0$fit))))

cat("## tidy upper limit\n")
bfit <- qgcomp.glm.noboot(d ~ x1 + x2, expnms = X, data = dat, family = binomial())
td <- generics::tidy(bfit, exponentiate = TRUE)
ul <- exp(coef(bfit) + qnorm(0.975) * sqrt(bfit$var.coef))
stopifnot(all.equal(unname(td[["Upper CI"]]), unname(ul)))

cat("## multinomial print and summary columns\n")
mfit <- qgcomp.multinomial.noboot(cat ~ x1 + x2 + z, expnms = X, data = dat)
for (txt in list(capture.output(print(mfit)), capture.output(summary(mfit)))) {
  stopifnot(any(grepl("Lower CI", txt)), any(grepl("Z value", txt)),
            any(grepl("Pr(>|Z|)", txt, fixed = TRUE)))
}

cat("## tobit covariance and cluster\n")
tfit <- qgcomp.tobit.noboot(ycens ~ x1 + x2 + z, expnms = X, data = dat, left = 0)
stopifnot(identical(dim(vcov(tfit)), c(2L, 2L)), nrow(confint(tfit)) == 2)
stopifnot(all.equal(unname(sqrt(diag(vcov(tfit)))), unname(sqrt(tfit$var.coef))))
tcl <- qgcomp.tobit.noboot(ycens ~ x1 + x2 + z, expnms = X, data = dat, left = 0, cluster = cl)
ref <- AER::tobit(ycens ~ x1 + x2 + z, data = qd, left = 0, cluster = cl)
stopifnot(all.equal(unname(tcl$fit$var), unname(ref$var), tolerance = 1e-5))

cat("## case-cohort weights are refused\n")
nw <- survival::nwtco
nw$x1 <- runif(nrow(nw))
nw$x2 <- runif(nrow(nw))
sel <- nw$rel == 1 | nw$in.subcohort == 1
cc <- nw[sel, ]
cc$w <- 1
msg <- tryCatch({
  qgcomp.cch.noboot(survival::Surv(edrel, rel) ~ x1 + x2, expnms = X, data = cc,
                    subcoh = ~in.subcohort, id = ~seqno, cohort.size = nrow(nw), weights = w)
  "NO ERROR"
}, error = function(e) conditionMessage(e))
stopifnot(grepl("weights", msg))

cat("## summary without an intercept\n")
nfit <- qgcomp.glm.noboot(y ~ -1 + z + x1 + x2, expnms = X, data = dat)
stopifnot(identical(rownames(summary(nfit)$coefficients), "psi1"))

cat("## geometric zero-inflated, 'components' simulation\n")
gfit <- qgcomp.zi.boot(count ~ x1 + x2 | x1 + x2, expnms = X, data = dat,
                       dist = "geometric", B = 2, MCsize = 20000, seed = 1,
                       msmcontrol = zimsm_fit.control(predmethod = "components"))
simulated <- as.numeric(tapply(gfit$y.expected, gfit$index, mean))
expected <- sapply(0:3, function(v) {
  new <- qd
  new$x1 <- v
  new$x2 <- v
  mean(predict(gfit$fit, newdata = new, type = "response"))
})
stopifnot(all.equal(simulated, expected, tolerance = 0.1))

cat("## same seed, same result\n")
same_seed <- function(run) {
  set.seed(1)
  a <- run()
  set.seed(2)
  b <- run()
  stopifnot(all.equal(coef(a), coef(b)), all.equal(a$var.coef, b$var.coef))
}
same_seed(function() qgcomp.cox.boot(survival::Surv(time, d) ~ x1 + x2, expnms = X,
                                     data = dat, B = 2, MCsize = 200, seed = 1))
same_seed(function() qgcomp.zi.boot(count ~ x1 + x2 | x1 + x2, expnms = X, data = dat,
                                    dist = "poisson", B = 2, MCsize = 500, seed = 1))
same_seed(function() qgcomp.hurdle.boot(count ~ x1 + x2 | x1 + x2, expnms = X, data = dat,
                                        dist = "poisson", B = 2, MCsize = 500, seed = 1))
same_seed(function() qgcomp.multinomial.boot(cat ~ x1 + x2, expnms = X, data = dat,
                                             B = 2, seed = 1))
same_seed(function() qgcomp.glm.boot(y ~ x1 + x2, expnms = X, data = dat,
                                     B = 2, MCsize = 500, seed = 1))
cat("done\n")

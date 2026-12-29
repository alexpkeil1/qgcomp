cat("# case-cohort test\n")
library("qgcomp")
nw <- survival::nwtco
subcoh <- nw$in.subcohort
sel <- nw$rel == 1 | subcoh == 1
dat <- nw[sel, ]
dat$subcohort <- subcoh[sel]
set.seed(50)
dat$x1 <- runif(nrow(dat))
dat$x2 <- runif(nrow(dat))
X <- c("x1", "x2")
f <- survival::Surv(edrel, rel) ~ x1 + x2 + stage + histol

obj <- qgcomp.cch.noboot(f, expnms = X, data = dat, subcoh = ~subcohort,
                         id = ~seqno, cohort.size = nrow(nw))
ref <- survival::cch(f, data = quantize(dat, X)$data, subcoh = ~subcohort,
                     id = ~seqno, cohort.size = nrow(nw))

stopifnot(inherits(obj, "qgcompfit"))
stopifnot(all.equal(unname(obj$psi), sum(coef(ref)[X]), tolerance = 1e-6))
stopifnot(all.equal(unname(obj$var.psi), sum(ref$var[1:2, 1:2]), tolerance = 1e-6))
cat("done\n")

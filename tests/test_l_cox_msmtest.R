cat("# cox msm test\n")
library(qgcomp)
# does the simulation version of a MS cox model yield the same result as
# the sum-of-random-variables version when there are no non-exposure covariates
# THIS TEST TAKES A LONG TIME!
#set.seed(50)
#N=500
#dat <- data.frame(time=(tmg <- pmin(.1,rweibull(N, 10, 0.1))), 
#                d=1.0*(tmg<0.1), x1=runif(N), x2=runif(N), z=runif(N))
#expnms=paste0("x", 1:2)
#f = survival::Surv(time, d)~x1 + x2
#f2 = survival::Surv(time, d)~x1 + x2 + z
#f3 = survival::Surv(time, d)~x1 + x2 + I(z-mean(z))
#survival::coxph(f, data = dat)
#survival::coxph(f2, data = dat)
#(obj <- qgcomp.cox.noboot(f, expnms = expnms, data = dat))
#(obj2 <- qgcomp.cox.boot(f, expnms = expnms, data = dat, B=1000, MCiter=20000))
#(obj3 <- qgcomp.cox.boot(f2, expnms = expnms, data = dat, B=1000, MCiter=20000, parallel=TRUE))
#
#stopifnot(all.equal(obj$psi, obj2$psi, tolerance = .01))
#stopifnot(all.equal(obj$var.psi, obj2$var.psi, tolerance = .1))
#
##(r00 <- qgcomp.cox.noboot(f2, expnms = expnms, data = dat))
##system.time(r0 <- qgcomp.cox.boot(f2, expnms = expnms, data = dat, 
##                            B=16, MCiter=20000, parallel=FALSE))
###  Expected time to finish: 1.54 minutes 
###  user  system elapsed 
###  90.438  11.711 102.804 
##system.time(r1 <- qgcomp.cox.boot(f2, expnms = expnms, data = dat, 
##                            B=16, MCiter=20000, parallel=TRUE))
### fairly high overhead vs. mclapply (but works on windows)
### Expected time to finish: 3.75 minutes 
### user  system elapsed 
### 10.922   1.846  51.252 
#
#
#
##(obj4 <- qgcomp.cox.boot(survival::Surv(time, d)~factor(x1) + splines::bs(x2) + z, 
##                         expnms = expnms, data = dat, 
##                         B=10, MCiter=20000, parallel=FALSE, degree=2))
##
##lapply(1:5, mean)
##parallel::mclapply(1:5, mean)
### windows friendly version
##future.apply::future_sapply(1:5, mean)
#
## LATE ENTRY

set.seed(50)
N=50
dat <- data.frame(stop=(tmg <- pmin(.1,rweibull(N, 10, 0.1))), 
                  start = pmax(0, tmg-runif(N)),
                  d=1.0*(tmg<0.1), x1=runif(N), x2=runif(N), z=runif(N))
expnms=paste0("x", 1:2)
f = survival::Surv(start,stop, d)~x1 + x2
f = survival::Surv(start,stop, d)~x1 + x2
suppressWarnings(obj <- qgcomp.cox.boot(f, expnms = expnms, data = dat, B=2, MCsize=200, parallel=FALSE))
suppressWarnings(obj <- qgcomp.cox.boot(f, expnms = expnms, data = dat, deg=2, B=2, MCsize=200, q=NULL, parallel=FALSE))
#plot(obj)
summary(obj)

ymat = obj$fit$y
tval = grep("stop|time",colnames(ymat) , value=TRUE)
stop = as.numeric(ymat[,tval])
times = sort(-sort(-unique(stop))[-1])
datatimes = with(dat, sort(unique(stop*d))[-1])

stopifnot(all.equal(times, datatimes))

# regression tests for issue #14: missing values and unrelated columns in qgcomp.cox.boot
dat_unrel <- dat
dat_unrel$z <- c(NA, dat$z[-1])
dat_unrel$u_list <- I(as.list(seq_len(N)))
dat_unrel$u_list[1] <- NA
dat_unrel$w <- runif(N)
suppressWarnings(
  obj_unrel <- qgcomp.cox.boot(f, expnms = expnms, data = dat_unrel, weights = w, B = 2, MCsize = 50, parallel = FALSE)
)
stopifnot(inherits(obj_unrel, "survqgcompfit"))

dat_wmiss <- dat
dat_wmiss$w <- runif(N)
dat_wmiss$w[1:5] <- NA
err_wmiss <- tryCatch(
  qgcomp.cox.boot(f, expnms = expnms, data = dat_wmiss, weights = w, B = 2, MCsize = 50, parallel = FALSE),
  error = function(e) e
)
stopifnot(inherits(err_wmiss, "error"))
stopifnot(grepl("missing values are present in model variables", conditionMessage(err_wmiss), fixed = TRUE))

qdat_wmiss <- quantize(dat_wmiss, expnms = expnms)$data
err_msm <- tryCatch(
  coxmsm_fit(f, qdat_wmiss, intvals = 0:3, expnms = expnms, weights = w, MCsize = 50),
  error = function(e) e
)
stopifnot(inherits(err_msm, "error"))
stopifnot(grepl("complete case data", conditionMessage(err_msm), fixed = TRUE))

cat("done")

cat("# cox missing data errors test\n")
library("qgcomp")
set.seed(50)
N <- 60
dat <- data.frame(time = (tmg <- pmin(.1, rweibull(N, 10, 0.1))),
                  d = 1.0*(tmg < 0.1), x1 = runif(N), x2 = runif(N), z = runif(N),
                  pid = seq_len(N))

# one missing value at a time: outcome, exposure, covariate, id
for (v in c("time", "d", "x1", "z", "pid")) {
  bad <- dat
  bad[3, v] <- NA
  msg <- tryCatch({
    qgcomp.cox.boot(survival::Surv(time, d) ~ x1 + x2 + z, expnms = c("x1", "x2"),
                    data = bad, id = "pid", B = 2, MCsize = 100)
    "NO ERROR"
  }, error = function(e) conditionMessage(e))
  cat(v, ":", msg, "\n")
  stopifnot(grepl("missing", msg, ignore.case = TRUE))
}
cat("done\n")

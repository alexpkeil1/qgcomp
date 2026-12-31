cat("# anova for estimating equation fits: order of model terms\n")
library("qgcomp")
data("metals", package = "qgcomp")
Xnm <- c("calcium", "iron", "arsenic")
qdat <- quantize(metals, Xnm, q = 4)$data

small <- qgcomp.glm.ee(y ~ calcium + iron + arsenic + mage35, expnms = Xnm, data = metals)
last <- qgcomp.glm.ee(y ~ calcium + iron + arsenic + mage35 + I(iron^2) + I(calcium^2),
                      expnms = Xnm, data = metals)
middle <- qgcomp.glm.ee(y ~ calcium + iron + I(iron^2) + I(calcium^2) + arsenic + mage35,
                        expnms = Xnm, data = metals)

# Wald test of the two quadratic terms with a robust (HC0) variance
wald <- function(f, nms) {
  fit <- lm(f, data = qdat)
  X <- model.matrix(fit)
  V <- solve(crossprod(X)) %*% crossprod(X * residuals(fit)) %*% solve(crossprod(X))
  as.numeric(coef(fit)[nms] %*% solve(V[nms, nms]) %*% coef(fit)[nms])
}
X2 <- wald(y ~ calcium + iron + arsenic + mage35 + I(iron^2) + I(calcium^2),
           c("I(iron^2)", "I(calcium^2)"))
for (big in list(last, middle)) {
  print(a <- anova(big, small))
  stopifnot(all.equal(a$X2, X2, tolerance = 1e-5), a$Df == 2)
  stopifnot(all.equal(anova(small, big)$X2, X2, tolerance = 1e-5))
}
cat("done\n")

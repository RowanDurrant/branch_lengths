library(splines)
library(glmmTMB)
library(LaplacesDemon)
par(mfrow = c(2,2))
set.seed(1001)
n <- 1000
x <- sort(runif(n, min = 0.01, max = 0.7))
v <- 10/x

y <- rnormv(n, mean=1, var = v)
dd <- data.frame(x, y)

plot(y~x)

gtfit <- glmmTMB(y~ns(x, 3)
                 , dispformula = ~ns(x, 3)
                 , data = dd
)
summary(gtfit)

gtfit2 <- update(gtfit,
                 dispformula = ~s(x, bs = "tp", k = 10),
                 REML = TRUE)

ypp <- predict(gtfit, se.fit=TRUE)

plot(x, ypp$fit, type="l")
lines(x, ypp$fit-ypp$se.fit, lty=2)
lines(x, ypp$fit+ypp$se.fit, lty=2)
points(x, y)

pred_se <- predict(gtfit, type = "disp")
pred_se2 <- predict(gtfit2, type = "disp")
plot(x, pred_se, type = "l", lwd =2)
lines(x, sqrt(v), col = "red", lwd = 2)
points(x, abs(residuals(gtfit)),
       col = adjustcolor("black",  alpha.f = 0.2))
lines(x, pred_se2, col = "blue", lwd = 2)

plot(sqrt(v), 
     pred_se2, 
     ylab = "fitted variance",
     xlab = "input variance")
abline(coef = c(0,1), col = "red")

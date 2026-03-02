library(splines)
library(glmmTMB)
library(LaplacesDemon)
library(scam)
par(mfrow = c(2,2))
set.seed(1001)
n <- 1200
x <- sort(runif(n, min = 0.01, max = 0.99))
v <- 0.01/(x^1.01)

y <- rnormv(n, mean=0, var = v)
dd <- data.frame(x, y)

plot(y~x)

gtfit <- glmmTMB(y~bs(x, 3)
                 , dispformula = ~bs(x, 3)
                 , data = dd
)
summary(gtfit)

gtfit2 <- update(gtfit,
                 dispformula = ~s(x, bs = "mpd"),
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
lines(x, pred_se2, col = "blue", lwd = 2)

plot(sqrt(v), 
     pred_se, 
     ylab = "fitted variance",
     xlab = "input variance")
abline(coef = c(0,1), col = "red")

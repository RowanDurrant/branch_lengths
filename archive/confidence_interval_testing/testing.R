set.seed(384092834)

library(splines)
library(glmmTMB)
library(LaplacesDemon)
library(scam)

knots = 2:10
splines = c("bs", "ns")
smoothing_terms = c("mpd", "tp")

n <- 1200
x <- sort(runif(n, min = 0.01, max = 0.99))
v <- 0.01/(x^1.01)

y <- rnormv(n, mean=0, var = v)
dd <- data.frame(x, y)

spline = c()
knot = c()
smoothing = c()
fit1 = c()
fit2 = c()

for(i in splines){
  for(j in knots){
    for(k in smoothing_terms){
      if(i == "bs"){
        gtfit <- glmmTMB(y~bs(x, j)
                         , dispformula = ~bs(x, j)
                         , data = dd
        )
        gtfit2 <- update(gtfit,
                         dispformula = ~s(x, bs = k),
                         REML = TRUE)
        
        pred_se <- predict(gtfit, type = "disp")
        pred_se2 <- predict(gtfit2, type = "disp")
        
        spline = append(spline, i)
        knot = append(knot, j)
        smoothing = append(smoothing, k)
        fit1 = append(fit1, sqrt(mean(log(pred_se/sqrt(v))^2)))
        fit2 = append(fit2, sqrt(mean(log(pred_se2/sqrt(v))^2)))
      }
      if(i == "ns"){
        gtfit <- glmmTMB(y~ns(x, j)
                         , dispformula = ~ns(x, j)
                         , data = dd
        )
        gtfit2 <- update(gtfit,
                         dispformula = ~s(x, bs = k),
                         REML = TRUE)
        
        pred_se <- predict(gtfit, type = "disp")
        pred_se2 <- predict(gtfit2, type = "disp")
        
        spline = append(spline, i)
        knot = append(knot, j)
        smoothing = append(smoothing, k)
        fit1 = append(fit1, sqrt(mean(log(pred_se/sqrt(v))^2)))
        fit2 = append(fit2, sqrt(mean(log(pred_se2/sqrt(v))^2)))
      }

      
    }
  }
}

df = as.data.frame(cbind(spline, knot, smoothing, fit1, fit2))

df[df$fit1 == min(as.numeric(c(df$fit1, df$fit2))) |
     df$fit2 == min(as.numeric(c(df$fit1, df$fit2))),]

#bs spline w/ 4 knots, no smoothing

gtfit <- glmmTMB(y~bs(x, 4)
                 , dispformula = ~bs(x, 4)
                 , data = dd
)
# gtfit <- update(gtfit,
#                  dispformula = ~s(x, bs = "mpd"),
#                  REML = TRUE)


pred_se <- predict(gtfit, type = "disp")

par(mfrow = c(1,3))

plot(y~x)

plot(x, pred_se, type = "l", lwd =2)
lines(x, sqrt(v), col = "red", lwd = 2)

plot(sqrt(v), 
     pred_se, 
     ylab = "fitted variance",
     xlab = "input variance")
abline(coef = c(0,1), col = "red")


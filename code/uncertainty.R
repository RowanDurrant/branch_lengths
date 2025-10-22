library(ggplot2)
library(mgcv)
library(LaplacesDemon)
library(scales)

df = read.csv("output/accuracy.csv")
df = df[df$outbreak_R0 == 1.7 & df$outbreak_subrate == 0.0002,]
hist(df$accuracy_seqd_meanbranch_uniroot, breaks = 50)
var(df$accuracy_seqd_meanbranch_uniroot)

variances = c()
prop = c()
means = c()
for(i in unique(df$input_prop)){
  
  qqnorm(df$accuracy_seqd_meanbranch_uniroot[df$input_prop == i], main = i)
  qqline(df$accuracy_seqd_meanbranch_uniroot[df$input_prop == i])
  
  prop = append(prop, i)
  variances = append(variances, var(df$accuracy_seqd_meanbranch_uniroot[df$input_prop == i]))
  means = append(means, mean(df$accuracy_seqd_meanbranch_uniroot[df$input_prop == i]))
}

plot(variances~prop)
plot(means~prop)

dat = as.data.frame(cbind(prop, variances, means))

ggplot(data = dat, aes(x = prop, y = variances))+
  geom_point()+
  geom_smooth(method = "gam")

ggplot(data = dat, aes(x = prop, y = means))+
  geom_point()+
  geom_smooth(method = "gam")


model_var = gam(variances ~ s(prop))
model_mean = gam(means ~ s(prop))
summary(model_var)
summary(model_mean)

##estimated proportion sequenced
newdata = data.frame(prop = 0.01)

predict(model_var, newdata = newdata, type = "response", 
        se.fit = F)
predict(model_mean, newdata = newdata, type = "response", 
        se.fit = F)

x <- seq(from=-2, to=2, by=0.1)
plot(x, dnormv(x, mean = predict(model_mean, newdata = newdata, type = "response", 
                                 se.fit = F),
               var = predict(model_var, newdata = newdata, type = "response", 
                             se.fit = F)), 
     type="l", main="Probability Function",
     ylab="density", col="red")

exp(rnormv(1, mean = predict(model_mean, newdata = newdata, type = "response", 
                         se.fit = F)))

p = c()
out = c()
for(i in seq(0.01, 1, by = 0.01)){
  for(j in 1:100){
    newdata = data.frame(prop = i)
    
    predict(model_var, newdata = newdata, type = "response", 
            se.fit = F)
    predict(model_mean, newdata = newdata, type = "response", 
            se.fit = F)
    
    p = append(p, i)
    out = append(out, exp(rnormv(1, 
                                 mean = predict(model_mean, newdata = newdata, type = "response", se.fit = F),
                                 var = predict(model_var, newdata = newdata, type = "response", se.fit = F)
                                 )))
    
  }
  
}

new = as.data.frame(cbind(p, out))

ggplot(new, aes(x = as.numeric(p),
                         y = as.numeric(out)))+
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.1, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/4,1/2,1,2,4),
                     limits = c(1/4, 4),
                     labels = scales::comma)+
  xlab("") + ylab("Accuracy (ratio, log scaled)")

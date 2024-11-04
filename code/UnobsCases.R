# estimate potential unobserved cases 
# Use estimated probability of detection (from cool genomic data method) and simulate based on N cases detected!
sim_surveillance = function(pDmin, pDmax, D){
  detected = undetected = 0
  while(detected < D+1){
    pD = sample(runif(1, min = pDmin, max = pDmax))
    obs = ifelse(rbinom(1, 1, pD) == 1, 1, 0)
    detected = detected + obs
    undetected = undetected + 1
  }
  return(undetected)
}

# Try out for an example time series
pDmin = 0.116
pDmax = 0.197
D <- c(2,3,4,5,7,2) # romblon time series 

# you could perhaps concatenate with timeseries of cases that took place after sequencing)?
QIs <- c(0.025, 0.5, 0.975) # quantiles that you want to pull out - 95% plus median for checking!
case_range <- data.frame(month = c("Oct 22", "Nov 22", "Dec 22", "Jan 23", "Feb 23", "Mar 23"),
                         observed = D,
                         LPI = rep(NA, length(D)), 
                         med = rep(NA, length(D)), 
                         UPI = rep(NA, length(D)))

for(i in 1:length(D)){
  sim_cases <- replicate(1000, sim_surveillance(pDmin, pDmax, D[i]))
  case_range[i,3:5] <- quantile(sim_cases, QIs)
}

case_range
plot(1:length(D), D, col="red", lwd=1, pch = 20, ylim=c(0,100), 
     ylab = "Sequenced (red) & predicted cases (grey)", xlab = "month")
points(1:length(D), case_range$med, col = "grey", pch=20)
lines(1:length(D), case_range$LPI, col = "light grey", pch=21)
lines(1:length(D), case_range$UPI, col = "light grey", pch=21)

case_range$month = factor(case_range_2$month, levels=
                              c("Oct 22", "Nov 22", "Dec 22", "Jan 23", "Feb 23", "Mar 23"))


ggplot(data = case_range, aes(x = month, y = med))+
  geom_point(col = "black") +
  geom_ribbon(data = case_range, aes(x = 1:length(month), ymin = LPI, ymax = UPI),
              alpha = 0.2)+
  geom_point(aes(x = month, y = observed), col = "red", pch = 15)+
  theme_bw() + ylab("Sequenced (red) & predicted cases (black)")+
  xlab("Month")

# library(tidyverse)
# case_range_2 = case_range[,c(1,2,4)]
# case_range_2$med_unobs = case_range_2$med - case_range_2$observed
# case_range_2$month = factor(case_range_2$month, levels=
#                               c("Oct 22", "Nov 22", "Dec 22", "Jan 23", "Feb 23", "Mar 23"))
# 
# case_range_2 %>%
#   pivot_longer(-month, names_to = "type") %>%
#   ggplot(aes(month, value, fill = type)) +
#   geom_col()


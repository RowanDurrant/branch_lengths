##time series?
library(ape)

subsampled = read.tree("output/simulation_trees/simSubsampled_1.05_1_0.002_115_0.01.fasta.treefile")
sub_data = read.csv("output/simulation_subsampled/simSubsampled_1.05_1_0.002_115_0.01.csv")
full_data = read.csv("output/simulation_output/simFullCases_perTime_1.05_1_0.002_115.csv")

maxDate = max(full_data$transD)

#true data
month = c()
true_count = c()
startWindow = 0
startMonth = 1
while(startWindow < maxDate){
  true_count = append(true_count, nrow(full_data[full_data$transD >= startWindow &
                                                   full_data$transD < startWindow+30,]))
  month = append(month, startMonth)
  
  startMonth = startMonth + 1
  startWindow = startWindow + 30
}

plot(true_count ~ month,
     ylim = c(0,800))

#prediction
MR = 0.002*(mean(sub_data$transD - sub_data$infD)/365)
mean_branchlength = mean(subsampled$edge.length)
predProp = (MR / (2*mean_branchlength))^2

obs_count = c()
startWindow = 0
startMonth = 1
while(startWindow < maxDate){
  obs_count = append(obs_count, nrow(sub_data[sub_data$transD >= startWindow &
                                                   sub_data$transD < startWindow+30,]))

  startWindow = startWindow + 30
}

##Katie's stuff
sim_surveillance = function(pD, D){
  detected = undetected = 0
  while(detected < D+1){
    obs = ifelse(rbinom(1, 1, pD) == 1, 1, 0)
    detected = detected + obs
    undetected = undetected + 1
  }
  return(undetected)
}

# you could perhaps concatenate with timeseries of cases that took place after sequencing)?
QIs <- c(0.025, 0.5, 0.975) # quantiles that you want to pull out - 95% plus median for checking!
case_range <- data.frame(LPI = rep(NA, length(obs_count)), 
                         med = rep(NA, length(obs_count)), 
                         UPI = rep(NA, length(obs_count)))

for(i in 1:length(obs_count)){
  sim_cases <- replicate(1000, sim_surveillance(predProp, obs_count[i]))
  case_range[i,] <- quantile(sim_cases, QIs)
}

case_range
plot(1:length(obs_count), obs_count, col="red", lwd=1, pch = 20, ylim=c(0,max(case_range$UPI)), 
     ylab = "Sequenced (red) & predicted cases (grey)", xlab = "month")
points(1:length(obs_count), case_range$med, col = "grey", pch=20)
lines(1:length(obs_count), case_range$LPI, col = "light grey", pch=21)
lines(1:length(obs_count), case_range$UPI, col = "light grey", pch=21)
points(true_count ~ month,
     col = "blue")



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

predCI = c(0.0025, 0.0125) ##HYPOTHETICAL!

pred_count = c()
startWindow = 0
startMonth = 1
while(startWindow < maxDate){
  pred_count = append(pred_count, nrow(sub_data[sub_data$transD >= startWindow &
                                                   sub_data$transD < startWindow+30,])/predProp)

  startWindow = startWindow + 30
}

points(pred_count ~ month, col = "red")

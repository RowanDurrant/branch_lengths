set.seed(3903)

library(ape)
source("code/estimate_function.R")
accuracy_df = read.csv("output/accuracy_quadratic.csv")

r0 = 1.7
subrate = 0.0002
seeds = 1:273
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

summary_df = data.frame(R0 = NA, subrate = NA, seed = NA,
                        p = NA, tips = NA, R=NA, year = NA, true_N = NA, est_N = NA)

for(seed in seeds){
  for(p in proportions){
    if(file.exists(paste0("output/simulation_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,".fasta.treefile"))){
      
      full_tree = read.tree(paste0("output/simulation_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,".fasta.treefile"))
      meta = read.csv(paste0("output/simulation_subsampled/csv_files/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,".csv"))
      
      max(meta$transD)/365
      years = (1:ceiling(max(meta$transD)/365))
      
      if(length(years) >= 3){
        mutation_rate = subrate*mean(meta$transD - meta$infD)/365
        
        years_df = data.frame(year = c(0,years), n_seqs = c(0,rep(NA, length(years))), 
                              R = c(0,rep(NA, length(years))),
                              cumulative_mean = c(0,rep(NA, length(years))), 
                              cumulative_lower = c(0,rep(NA, length(years))), 
                              cumulative_upper = c(0,rep(NA, length(years))),
                              annual_mean = c(0,rep(NA, length(years))), 
                              annual_lower = c(0,rep(NA, length(years))), 
                              annual_upper = c(0,rep(NA, length(years))))
        
        for(i in years){
          seqs_subset = full_tree$tip.label[full_tree$tip.label %in% meta$caseID[as.numeric(meta$transD) > i*365]]
          subtree = drop.tip(full_tree, seqs_subset)
          ests = tryCatch(estimate_Size(subtree, mutation_rate, accuracy_df), error=function(err) NA)
          
          if(length(ests) > 1){
            years_df$n_seqs[years_df$year == i] = length(subtree$tip.label)
            years_df$cumulative_mean[years_df$year == i] = ests["mean_estimate_N"]
            years_df$cumulative_lower[years_df$year == i] = ests["lower_estimate_N"]
            years_df$cumulative_upper[years_df$year == i] = ests["upper_estimate_N"]
            
            years_df$R[years_df$year == i] = mean(table(full_meta$parentID[as.numeric(full_meta$transD) < i*365 &
                                         as.numeric(full_meta$transD) >= (i-1)*365]))
          }
          
          for(i in years){
              years_df$annual_mean[years_df$year ==i] = years_df$cumulative_mean[years_df$year ==i] - years_df$cumulative_mean[years_df$year ==i-1]
              years_df$annual_lower[years_df$year ==i] = years_df$cumulative_lower[years_df$year ==i] - years_df$cumulative_lower[years_df$year ==i-1]
              years_df$annual_upper[years_df$year ==i] = years_df$cumulative_upper[years_df$year ==i] - years_df$cumulative_upper[years_df$year ==i-1]
            
          }
          
          full_meta = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r0,"_1_",subrate,"_",seed,".csv"))
          
          years_df$real_N = NA
          for(j in years){
            years_df$real_N[years_df$year == j] = nrow(full_meta[as.numeric(full_meta$transD) < j*365 &
                                                  as.numeric(full_meta$transD) >= (j-1)*365,])
          }
          
          short_df = data.frame(R0 = rep(r0, nrow(years_df)), 
                                subrate = rep(subrate, nrow(years_df)), 
                                seed = rep(seed, nrow(years_df)),
                                p = rep(p, nrow(years_df)), 
                                tips = years_df$n_seqs,
                                R = years_df$R,
                                year = years_df$year, 
                                true_N = years_df$real_N, 
                                est_N = years_df$annual_mean)
          
        }
        summary_df = rbind(summary_df, short_df)
      }
    }
  }
}

summary_df$ratio = summary_df$est_N/summary_df$true_N
summary_df$accuracy = log(summary_df$ratio)
summary_df = na.omit(summary_df)
summary_df = summary_df[!is.infinite(rowSums(summary_df)),]

ggplot(data = summary_df, aes(colour = p, y = ratio, x = as.factor(year)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_boxplot(outlier.size = 0.3)+
  geom_jitter(width  = 0.3, height = 0, alpha= 0.4)+
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/4096, 1/1024, 1/256, 1/64, 1/16, 1/4,1,
                                4,16, 64,256),
                     labels = scales::comma)+
  scale_colour_viridis_c(name = "Proportion\nof cases\nsequenced") +
  xlab("Year")+ ylab("Accuracy (ratio, log scaled)")+
  theme_bw()

ggplot(data = summary_df, aes(x = true_N, y = est_N, colour = year))+
  geom_abline(slope =1 , intercept = 0, linetype = "dashed")+
  geom_point( alpha = 0.8)+
  scale_colour_viridis_c(name = "Year",
                         direction = -1) +
  facet_wrap(~p)+
  xlab("True annual cases")+ ylab("Estimated annual cases")+
  theme_bw() + theme(legend.position = "bottom")

ggplot(data = summary_df, aes(x = p, y = ratio, colour = as.factor(year)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_point( alpha = 0.6)+
  scale_colour_viridis_d(name = "Year",
                         direction = -1) +
  xlab("Proportion of cases sequenced")+ ylab("Accuracy (ratio, log scaled)")+
  theme_bw() + theme(legend.position = "bottom")+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/1024,1/256, 1/64, 1/16, 1/4,1,
                                4,16, 64),
                     labels = scales::comma)

sqrt(mean(as.numeric(summary_df$accuracy)^2, na.rm = T))
mean(as.numeric(summary_df$accuracy), na.rm = T)
quantile(abs(as.numeric(summary_df$accuracy)), 
         probs = c(0.95))

1000 * exp(1.28)
1000 * exp(-1.28)

sqrt(mean(as.numeric(summary_df$accuracy[summary_df$year %in% c(2,3,4)])^2, na.rm = T))
mean(as.numeric(summary_df$accuracy[summary_df$year %in% c(2,3,4)]), na.rm = T)
quantile(abs(as.numeric(summary_df$accuracy[summary_df$year %in% c(2,3,4)])), 
         probs = c(0.95))


ggplot(data = summary_df, aes(x = as.factor(year), y = R))+
  geom_boxplot()

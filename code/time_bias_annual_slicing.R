set.seed(378)

library(ape)
source("code/estimate_function.R")
accuracy_df = read.csv("output/accuracy.csv")

r0 = 1.7
subrate = 0.0002
seeds = 1:273
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)
years_removed = c(1,3)

summary_df = data.frame(R0 = NA, subrate = NA, years_removed = NA, seed = NA,
                        p = NA, year = NA, true_N = NA, est_N = NA)

for(seed in seeds){
  for(p in proportions){
    for(y in years_removed){ 
      if(file.exists(paste0("output/time_biased_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,"_",y,".fasta.treefile"))){
      
      full_tree = read.tree(paste0("output/time_biased_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,"_",y,".fasta.treefile"))
      meta = read.csv(paste0("output/time_biased_subsampling/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,"_",y,".csv"))
      
      max(meta$transD)/365

      years = (y+1):ceiling(max(meta$transD)/365)
      print(paste(y, ceiling(max(meta$transD)/365)))
      
      if(length(years) >= 2){
        mutation_rate = subrate*mean(meta$transD - meta$infD)/365
        
        years_df = data.frame(year = years, n_seqs = NA, 
                              mean_branch_length = NA,
                              cumulative_mean = NA, 
                              cumulative_lower = NA, cumulative_upper = NA,
                              annual_mean = NA, annual_lower = NA, annual_upper = NA)
        
        for(i in 1:nrow(years_df)){
          seqs_subset = full_tree$tip.label[full_tree$tip.label %in% meta$caseID[as.numeric(meta$transD) > years_df$year[i]*365]]
          subtree = drop.tip(full_tree, seqs_subset)
          ests = estimate_Size(subtree, mutation_rate, accuracy_df)
          
          years_df$cumulative_mean[i] = ests$mean_estimate_N
          years_df$cumulative_lower[i] = ests$lower_estimate_N
          years_df$cumulative_upper[i] = ests$upper_estimate_N
          
          years_df$mean_branch_length[i] = ests$mean_branch_length
        }
        
        for(i in 1:nrow(years_df)){
          if(years_df$year[i] == min(as.numeric(years_df$year))){
            years_df$annual_mean[i] = years_df$cumulative_mean[i]
            years_df$annual_lower[i] = years_df$cumulative_lower[i]
            years_df$annual_upper[i] = years_df$cumulative_upper[i]
          }
          else{
            years_df$annual_mean[i] = years_df$cumulative_mean[i] - years_df$cumulative_mean[i-1]
            years_df$annual_lower[i] = years_df$cumulative_lower[i] - years_df$cumulative_lower[i-1]
            years_df$annual_upper[i] = years_df$cumulative_upper[i] - years_df$cumulative_upper[i-1]
          }
        }
        
        full_meta = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r0,"_1_",subrate,"_",seed,".csv"))
        
        years_df$real_N = NA
        for(j in (y+1):(ceiling(max(meta$transD)/365))){
          years_df$real_N[years_df$year == j] = nrow(full_meta[full_meta$transD > y*365 &
                                                                 full_meta$transD <= 365*(y+1)
                                                               ,])
        }
        
        # plot(data = years_df, annual_mean ~ year, ylim = c(0,max(years_df$annual_upper + 100)),
        #      main = seed)
        # segments(years_df$year, years_df$annual_lower, years_df$year, years_df$annual_upper)
        # points(data = years_df,real_N ~ year, col = "red")
        # 
        short_df = data.frame(R0 = rep(1.7, nrow(years_df)), 
                              subrate = rep(0.0002, nrow(years_df)), 
                              seed = rep(seed, nrow(years_df)),
                              years_removed = rep(y, nrow(years_df)),
                              p = rep(p, nrow(years_df)), 
                              year = years_df$year, 
                              true_N = years_df$real_N, 
                              est_N = years_df$annual_mean)
        
        summary_df = rbind(summary_df, short_df)
        
      }
    }
  }
  }
}

summary_df$ratio = summary_df$est_N/summary_df$true_N
summary_df = na.omit(summary_df)

ggplot(data = summary_df, aes(x = as.factor(p), y = ratio, fill = as.factor(year)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_boxplot(outlier.size = 0.3, alpha = 0.8)+
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/4096, 1/1024, 1/256, 1/64, 1/16, 1/4,1,
                                4,16),
                     limits = c(0.00025, NA),
                     labels = scales::comma)+
  scale_fill_viridis_d(breaks = c(1,2,3,4,5),
                        name = "Year") +
  xlab("True proportion sequenced")+ ylab("Accuracy (ratio, log scaled)")+
  theme_bw()+
  facet_wrap(~years_removed)

ggplot(data = summary_df, aes(x = p, y = ratio, colour = as.factor(year)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_point( alpha = 0.8)+
  scale_colour_viridis_d(name = "Year",
                         direction = -1) +
  xlab("Proportion of cases sequenced")+ ylab("Accuracy (ratio, log scaled)")+
  theme_bw() + theme(legend.position = "bottom")+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/4096, 1/1024, 1/256, 1/64, 1/16, 1/4,1,
                                4,16),
                     labels = scales::comma)+
  facet_wrap(~years_removed)

no_5_df = summary_df[summary_df$year != 5 & summary_df$years_removed == 1,]
ggplot(data = no_5_df, aes(x = p, y = ratio, colour = as.factor(year)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_point( alpha = 0.7)+
  scale_colour_viridis_d(name = "Year",
                         direction = -1) +
  xlab("Proportion of cases sequenced")+ ylab("Accuracy (ratio, log scaled)")+
  theme_bw() + theme(legend.position = "bottom")+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/4096, 1/1024, 1/256, 1/64, 1/16, 1/4,1,
                                4,16),
                     labels = scales::comma)

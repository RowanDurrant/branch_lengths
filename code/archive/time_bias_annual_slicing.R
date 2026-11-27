set.seed(378)

library(ape)
library(ggplot2)
library(scales)

source("code/estimate_function.R")
accuracy_df = read.csv("output/accuracy_quadratic.csv")

r0 = 1.7
subrate = 0.0002
seeds = 1:273
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

summary_df = data.frame(R0 = NA, subrate = NA, seed = NA,
                        p = NA, year = NA, no_seqs = NA, true_N = NA, est_N = NA,
                        upper_N = NA, lower_N = NA)

for(seed in seeds){
  for(p in proportions){
      if(file.exists(paste0("output/simulation_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,".fasta.treefile"))){
      
      full_tree = read.tree(paste0("output/simulation_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,".fasta.treefile"))
      
      meta = read.csv(paste0("output/simulation_subsampled/csv_files/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,".csv"))
      full_meta = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r0,"_1_",subrate,"_",seed,".csv"))

      years = 1:floor(max(meta$transD)/365)
      
      if(length(years) >= 2 & sum(years) != 1 & nrow(full_meta) >= 500){
        mutation_rate = subrate*mean(meta$transD - meta$infD)/365
        
        years_df = data.frame(year = years, n_seqs = NA, 
                              real_N = NA,
                              tree_length = NA,
                              cumulative_mean = NA, 
                              cumulative_lower = NA, cumulative_upper = NA,
                              annual_mean = NA, annual_lower = NA, annual_upper = NA)
        
        for(i in 1:nrow(years_df)){
          seqs_subset = full_tree$tip.label[full_tree$tip.label %in% meta$caseID[as.numeric(meta$transD) > years_df$year[i]*365]]
          subtree = drop.tip(full_tree, seqs_subset)
          ests = estimate_Size(subtree, mutation_rate, accuracy_df)
          years_df$n_seqs[i] = length(subtree$tip.label)
          
          years_df$cumulative_mean[i] = ests["mean_estimate_N"]
          years_df$cumulative_lower[i] = ests["lower_estimate_N"]
          years_df$cumulative_upper[i] = ests["upper_estimate_N"]
          
          years_df$tree_length[i] = ests["tree_length"]
          
          years_df$real_N[i] = nrow(full_meta[full_meta$transD < i*365 &
                                                                 full_meta$transD >= 365*(i-1)
                                                               ,])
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
      
        
        # plot(data = years_df, annual_mean ~ year, ylim = c(0,max(years_df$annual_upper + 100)),
        #      main = seed)
        # segments(years_df$year, years_df$annual_lower, years_df$year, years_df$annual_upper)
        # points(data = years_df,real_N ~ year, col = "red")
        # 
        short_df = data.frame(R0 = rep(1.7, nrow(years_df)), 
                              subrate = rep(0.0002, nrow(years_df)), 
                              seed = rep(seed, nrow(years_df)),
                              p = rep(p, nrow(years_df)), 
                              year = years_df$year, 
                              no_seqs = years_df$n_seqs,
                              true_N = years_df$real_N, 
                              est_N = years_df$annual_mean,
                              upper_N = years_df$annual_upper,
                              lower_N = years_df$annual_lower)
        
        summary_df = rbind(summary_df, short_df)
        
      }
    }
  }
}

summary_df$ratio = summary_df$est_N/summary_df$true_N
summary_df$accuracy = log(summary_df$ratio)
nrow(summary_df[summary_df$ratio <= 0,]) #5
summary_df = na.omit(summary_df)
summary_df = summary_df[summary_df$accuracy != Inf & summary_df$accuracy != -Inf,]

ggplot(data = summary_df, aes(x = year, y = ratio, group = year))+
  geom_boxplot(outlier.size = 0)+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_hline(yintercept = 0)+
  geom_jitter( alpha = 0.4, height = 0, width = 0.3,
               aes(colour = p))+
  scale_colour_viridis_c(name = "Proportion\nof cases\nsequenced") +
  xlab("Year")+ ylab("Accuracy (ratio)")+
  theme_bw() +
  scale_y_continuous(trans = log_trans(),
                     breaks = c(256, 128, 64,32,16,8,4,2,1,
                                1/2,1/4,1/8,1/16,1/32,1/64),
                     labels = scales::comma)

sqrt(mean(as.numeric(summary_df$accuracy)^2, na.rm = T))
mean(as.numeric(summary_df$accuracy), na.rm = T)
quantile(abs(as.numeric(summary_df$accuracy)), 
         probs = c(0.95))

summary_excl_1 = summary_df[summary_df$year != 1,]
sqrt(mean(as.numeric(summary_excl_1$accuracy)^2, na.rm = T))
mean(as.numeric(summary_excl_1$accuracy), na.rm = T)
quantile(abs(as.numeric(summary_excl_1$accuracy)), 
         probs = c(0.95))

summary_df_small = summary_df[summary_df$seed == 9 
                             & summary_df$p %in% c(0.05, 0.1, 0.25, 0.5)
                          ,]
ggplot(data = summary_df_small, aes(x = year, y = est_N/true_N,
                                    colour = as.factor(p)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_point(position = position_dodge(0.2))+
  geom_errorbar(aes(ymin=lower_N/true_N, ymax=upper_N/true_N), 
                width=.1, 
                position=position_dodge(0.2)) +
  scale_colour_viridis_d(name = "Proportion\nof cases\nsequenced")+
  theme_bw()+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(4,2,1,1/2,1/4,1/8,1/16,1/32,1/64),
                     labels = scales::comma)+
  ylab("Accuracy (ratio, log scaled)")

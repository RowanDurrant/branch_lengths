set.seed(3903)

library(ape)
library(poser)
library(ggplot2)
library(scales)

r0 = 1.05
subrate = 0.0002
seeds = 1:4
branches = 1:273
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1, 0.15, 0.2,
                0.25, 0.3, 0.4, 0.5, 0.6,0.7,0.8,0.9)

summary_df = data.frame(R0 = NA, subrate = NA, seed = NA, branch = NA,
                        p = NA, tips = NA, R=NA, year = NA, true_N = NA, est_N = NA)

for(seed in seeds){
  for(g in branches){
    for(p in proportions){
      if(file.exists(paste0("output/simulation_trees/simSubsampled_",r0,"_",seed,"_",subrate,"_",g,"_",p,".fasta.treefile"))){
        
        full_tree = read.tree(paste0("output/simulation_trees/simSubsampled_",r0,"_",seed,"_",subrate,"_",g,"_",p,".fasta.treefile"))
        meta = read.csv(paste0("output/simulation_subsampled/csv_files/simSubsampled_",r0,"_",seed,"_",subrate,"_",g,"_",p,".csv"))
        full_meta = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r0,"_",seed,"_",subrate,"_",g,".csv"))
        
        p_subset = sample(full_tree$tip.label, round(p*length(full_tree$tip.label)))
        if(length(p_subset) > 5){
          p_tree = keep.tip(full_tree, p_subset)
          max(meta$transD)/365
          years = (1:ceiling(max(meta$transD)/365))
          
          if(length(years) >= 3){
            mutation_rate = subrate*mean(meta$transD - meta$infD)/365
            
            years_df = data.frame(year = c(0,years), n_seqs = c(0,rep(NA, length(years))), 
                                  R = c(0,rep(NA, length(years))),
                                  cumulative_mean = c(0,rep(NA, length(years))), 
                                  annual_mean = c(0,rep(NA, length(years))),
                                  real_N = c(0,rep(NA, length(years))))
            
            for(i in years){
              seqs_subset = p_tree$tip.label[p_tree$tip.label %in% meta$caseID[as.numeric(meta$transD) > i*365]]
              subtree = drop.tip(p_tree, seqs_subset)
              
              ests = tryCatch(poser::estimate_Size(subtree, mutation_rate, adjusted = F), error=function(err) NA)
              
              if(length(ests) > 1){
                years_df$n_seqs[years_df$year == i] = length(subtree$tip.label)
                years_df$cumulative_mean[years_df$year == i] = ests["estimate_N"]
                
                years_df$R[years_df$year == i] = mean(table(full_meta$parentID[as.numeric(full_meta$transD) < i*365 &
                                                                                 as.numeric(full_meta$transD) >= (i-1)*365]))
              }
              
              years_df$annual_mean[years_df$year ==i] = years_df$cumulative_mean[years_df$year ==i] - years_df$cumulative_mean[years_df$year ==i-1]
              years_df$real_N[years_df$year == i] = nrow(full_meta[as.numeric(full_meta$transD) < i*365 &
                                                                     as.numeric(full_meta$transD) >= (i-1)*365,])
              
              
              
              
            }
            short_df = data.frame(R0 = rep(r0, nrow(years_df)), 
                                  subrate = rep(subrate, nrow(years_df)), 
                                  seed = rep(seed, nrow(years_df)),
                                  branch = rep(g, nrow(years_df)),
                                  p = rep(p, nrow(years_df)), 
                                  tips = years_df$n_seqs,
                                  R = years_df$R,
                                  year = years_df$year, 
                                  true_N = years_df$real_N, 
                                  est_N = years_df$annual_mean)
            summary_df = rbind(summary_df, short_df)
          }
          
        }

      }
    }
  }
}

summary_df$ratio = summary_df$est_N/summary_df$true_N
summary_df$accuracy = log(summary_df$ratio)
summary_df = na.omit(summary_df)
summary_df = summary_df[!is.infinite(rowSums(summary_df)),]
summary_df = summary_df[as.numeric(summary_df$year) < 8,]

ggplot(data = summary_df, aes(colour = p, y = ratio, x = as.factor(year)))+
  geom_hline(yintercept = 1, linetype = "dashed")+
  geom_boxplot(outlier.shape = NA)+
  geom_jitter(width  = 0.3, height = 0, size =1.5,alpha= 0.8, stroke = 0)+
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/4096, 1/1024, 1/256, 1/64, 1/16, 1/4,1,
                                4,16, 64,256),
                     labels = scales::comma)+
  scale_colour_viridis_c(name = "Proportion\nof cases\nsequenced",
                         direction = -1) +
  xlab("Year")+ ylab("Estimate ratio (log scaled)")+
  theme_bw()

# ggplot(data = summary_df, aes(x = true_N, y = est_N, colour = year))+
#   geom_abline(slope =1 , intercept = 0, linetype = "dashed")+
#   geom_point( alpha = 0.8)+
#   scale_colour_viridis_c(name = "Year",
#                          direction = -1) +
#   facet_wrap(~p)+
#   xlab("True annual cases")+ ylab("Estimated annual cases")+
#   theme_bw() + theme(legend.position = "bottom")
# 
# ggplot(data = summary_df, aes(x = p, y = ratio, colour = as.factor(year)))+
#   geom_hline(yintercept = 1, linetype = "dashed")+
#   geom_point( alpha = 0.6)+
#   scale_colour_viridis_d(name = "Year",
#                          direction = -1) +
#   xlab("Proportion of cases sequenced")+ ylab("Estimate ratio (log scaled)")+
#   theme_bw() + theme(legend.position = "bottom")+
#   scale_y_continuous(trans = log_trans(),
#                      breaks = c(1/1024,1/256, 1/64, 1/16, 1/4,1,
#                                 4,16, 64),
#                      labels = scales::comma)

quantile((as.numeric(summary_df$accuracy)), 
         probs = c(0.025, 0.975))

1000 * exp(quantile((as.numeric(summary_df$accuracy)), 
                    probs = c(0.025, 0.975))[1])
1000 * exp(quantile((as.numeric(summary_df$accuracy)), 
                    probs = c(0.025, 0.975))[2])


# ggplot(data = summary_df, aes(x = as.factor(year), y = R))+
#   geom_boxplot()

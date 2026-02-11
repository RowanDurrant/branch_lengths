library(ape)
source("code/estimate_function.R")
accuracy_df = read.csv("output/accuracy.csv")

r0 = 1.7
subrate = 0.0002
seeds = 1:273
p = 0.2

for(seed in seeds){
  if(file.exists(paste0("output/time_biased_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,"_1.fasta.treefile"))){
    
    full_tree = read.tree(paste0("output/time_biased_trees/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,"_1.fasta.treefile"))
    meta = read.csv(paste0("output/time_biased_subsampling/simSubsampled_",r0,"_1_",subrate,"_",seed,"_",p,"_1.csv"))
    
    max(meta$transD)/365
    years = 2:ceiling(max(meta$transD)/365)
    
    if(length(years) >= 3){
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
      years_df$real_N[1] = nrow(full_meta[full_meta$transD <= 730,])
      for(j in 2:(ceiling(max(meta$transD)/365)-1)){
        years_df$real_N[j] = nrow(full_meta[full_meta$transD <= years_df$year[j]*365 & 
                                              full_meta$transD > years_df$year[j-1]*365,])
      }
      
      plot(data = years_df, annual_mean ~ year, ylim = c(0,max(years_df$annual_upper + 100)),
           main = seed)
      segments(years_df$year, years_df$annual_lower, years_df$year, years_df$annual_upper)
      points(data = years_df,real_N ~ year, col = "red")
      
    }
  }
}


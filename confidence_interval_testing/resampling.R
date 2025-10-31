library(ggplot2)
library(ggpubr)
library(ape)
library(seqinr)
library(scales)
set.seed(8593693)

prop_sampled = c()
prop_in_95ci = c()

for(k in c(0.05, 0.1, 0.2)){
  outbreak_size = c()
  in_95ci = c()
  
  for(j in c(6,9,10,11,32)){
    if(file.exists(paste0("output/simulation_trees/simSubsampled_1.7_1_2e-04_",j,"_",k,".fasta.treefile"))){
      df = read.csv(paste0("output/simulation_output/simFullCases_perTime_1.7_1_2e-04_",j,".csv"))
      seqs = read.fasta(paste0("output/simulation_subsampled/simSubsampled_1.7_1_2e-04_",j,"_",k,".fasta"))
      mytree = read.tree(paste0("output/simulation_trees/simSubsampled_1.7_1_2e-04_",j,"_",k,".fasta.treefile"))
      tips = length(mytree$tip.label)
      mean_branchlength = mean(mytree$edge.length)
      MR = 2e-04 * mean(df$transD - df$infD)/365
      
      f = function(p, m = MR, 
                   S = tips, L = mean_branchlength){
        2*L*sqrt(p) - (m*(S-p)/(S-1))
        
      }
      
      estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
      point_estimate = tips/estimate_meanbranch_uniroot
      true_value = nrow(df)
      outbreak_size = append(outbreak_size, true_value)
      sample_size = c()
      estimate = c()
      for(i in 1:100){
        to_keep = sample(mytree$tip.label,sample(5:length(mytree$tip.label), 1))
        tree = keep.tip(mytree, to_keep)
        tips = length(to_keep)
        mean_branchlength = mean(tree$edge.length)
        sample_size = append(sample_size, tips)
        prop = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
        estimate = append(estimate, tips/prop)
        
        subset = seqs[names(seqs) %in% to_keep]
        write.fasta(subset, names = as.character(to_keep[order(to_keep)]), 
                    file.out = paste0("confidence_interval_testing/resampling/simSubsampled_1.7_1_2e-04_",j,"_",k,"_",i,".fasta"), 
                    open = "w", nbchar = 60, as.string = F)
      }
      
      quants = quantile(estimate, c(0.025, 0.975), na.rm = T)
      
      # hist(estimate, breaks = 50)
      # abline(v = point_estimate, col = "red", lty = "dashed")
      # abline(v = quants, col = "red")
      # abline(v = true_value, col = "blue")
      # 
      # plot(estimate ~ sample_size)
      # abline(h = true_value, col = "blue")
      
      in_95ci = append(in_95ci, (true_value >= unname(quants[1]) & 
                                   true_value <= unname(quants[2])))
    }
  }
  
  prop_sampled = append(prop_sampled, k)
  prop_in_95ci = append(prop_in_95ci, length(in_95ci[in_95ci == T])/length(in_95ci))
}

plot(prop_in_95ci ~ prop_sampled)



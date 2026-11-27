#this script subsamples the fasta files to simulate differing sequencing coverage

library(seqinr)
library(ape)
set.seed(745)

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#which simulated outbreaks to use
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2*10^-4) #subs/site/year
R0s = c(1.7)
years_from_start = c(1,2,3)

for(k in seeds){
  for(r in R0s){
    for(g in branches){
      for(perTimeRate in perTimeRates){
        if(file.exists(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))==T){
          epi_data = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          seq_data = read.fasta(paste0("output/simulation_output/simFullCases_",r,"_",k,"_",perTimeRate,"_",g,".fasta"))
          for(year in years_from_start){
            for(proportion in proportions){  
              
              ids = epi_data$caseID[epi_data$infD >= year*365]
              sampled_ids = sample(ids, round(length(ids)*proportion), replace = F)
              print(length(sampled_ids))
              
              if(length(sampled_ids) >= 5){
                subset = seq_data[names(seq_data) %in% sampled_ids]
                
                # write.fasta(subset, names = as.character(sampled_ids[order(sampled_ids)]), 
                #             file.out = paste0("output/time_biased_subsampling/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,"_",year,".fasta"), 
                #             open = "w", nbchar = 60, as.string = F)
                # 
                # subset_meta = epi_data[epi_data$caseID %in% sampled_ids,]
                # write.csv(subset_meta, paste0("output/time_biased_subsampling/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,"_",year,".csv"), 
                #           row.names = FALSE)
                
              }
            }
            
          }
           
        }
      }
    }
  }
}

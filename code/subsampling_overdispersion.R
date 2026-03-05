#this script subsamples the fasta files to simulate differing sequencing coverage

library(seqinr)
library(ape)
set.seed(745)

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

reps = 1:5

#variables
nbinom_sizes = c(0.25,0.5,1,2) #subs/site/year
R0 = 1.7

    for(r in reps){
      for(s in nbinom_sizes){
        if(file.exists(paste0("output/overdispersion/overdispersion",R0,"_",s,"_",r,".csv"))==T){
          for(proportion in proportions){  
            epi_data = read.csv(paste0("output/overdispersion/overdispersion",R0,"_",s,"_",r,".csv"))
            seq_data = read.fasta(paste0("output/overdispersion/overdispersion_",R0,"_",s,"_",r,".fasta"))
            
            ids = epi_data$caseID
            sampled_ids = sample(ids, round(length(ids)*proportion), replace = F)
            
            if(length(sampled_ids) >= 5){
              subset = seq_data[names(seq_data) %in% sampled_ids]
              
              write.fasta(subset, names = as.character(sampled_ids[order(sampled_ids)]), 
                          file.out = paste0("output/overdispersion_subsampled/overdispersion_",R0,"_",s,"_",r,"_",proportion,".fasta"), 
                          open = "w", nbchar = 60, as.string = F)
              
              subset_meta = epi_data[epi_data$caseID %in% sampled_ids,]
              write.csv(subset_meta, paste0("output/overdispersion_subsampled/overdispersion_",R0,"_",s,"_",r,"_",proportion,".csv"), 
                        row.names = FALSE)
              
            }
          }
        }
      }
    }

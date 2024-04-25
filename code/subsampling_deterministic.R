#this script subsamples the fasta files to simulate differing sequencing coverage

R0 = 1.05

library(seqinr)
library(ape)
set.seed(745)

proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

epi_data = read.csv(paste0("output/deterministic/deterministic_",R0,".csv"))
seq_data = read.fasta(paste0("output/deterministic/deterministic_",R0,".fasta"))
ids = epi_data$caseID
for(p in proportions){  
  ids = epi_data$caseID
  sampled_ids = sample(ids, round(length(ids)*proportion), replace = F)
  
  if(length(sampled_ids) >= 5){
    subset = seq_data[names(seq_data) %in% sampled_ids]

              
    write.fasta(subset, names = as.character(ids[order(ids)]), 
        file.out = paste0("output/deterministic/",p,"_",R0,".fasta"), 
        open = "w", nbchar = 60, as.string = F)
              
    subset_meta = epi_data[epi_data$caseID %in% ids,]
    write.csv(subset_meta, paste0("output/deterministic/",p,"_",R0,".csv"), 
         row.names = FALSE)
              
  }
}
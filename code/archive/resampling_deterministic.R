#this script subsamples the fasta files to simulate differing sequencing coverage
library(seqinr)
library(ape)

R0s = c(1.5)
for(i in 1:10){
  for(R0 in R0s){
    
    proportions = c(0.1,0.2, 0.3, 0.4, 0.5,
                    0.6, 0.7, 0.8, 0.9)
    epi_data = read.csv(paste0("output/deterministic/deterministic_",R0,".csv"))
    seq_data = read.fasta(paste0("output/deterministic/deterministic_",R0,".fasta"))
    ids = epi_data$caseID
    for(p in proportions){  
      sampled_ids = sample(ids, round(length(ids)*p), replace = F)
      print(length(sampled_ids))
      subset = seq_data[names(seq_data) %in% sampled_ids]
      subset_meta = epi_data[epi_data$caseID %in% sampled_ids,]
      
      write.fasta(subset, names = as.character(sampled_ids[order(sampled_ids)]),
                  file.out = paste0("output/deterministic_resampled/",p,"_",R0,"_",i,".fasta"),
                  open = "w", nbchar = 60, as.string = F)
      
      write.csv(subset_meta, paste0("output/deterministic_resampled/",p,"_",R0,"_",i,".csv"),
                row.names = FALSE)
      
    }
    
  }  
  
}



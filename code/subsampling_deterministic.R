#this script subsamples the fasta files to simulate differing sequencing coverage

library(seqinr)
library(ape)
set.seed(745)

epi_data = read.csv("output/deterministic/deterministic.csv")
seq_data = read.fasta("output/deterministic/deterministic.fasta")
ids = epi_data$caseID
for(i in 1:(nrow(epi_data)-5)){  
    ids = sample(ids, (nrow(epi_data)-i), replace = F)
            
    subset = seq_data[names(seq_data) %in% ids]
              
              write.fasta(subset, names = as.character(ids[order(ids)]), 
                          file.out = paste0("output/deterministic/",length(ids),"_cases.fasta"), 
                          open = "w", nbchar = 60, as.string = F)
              
              subset_meta = epi_data[epi_data$caseID %in% ids,]
              write.csv(subset_meta, paste0("output/deterministic/",length(ids),"_cases.csv"), 
                        row.names = FALSE)
              

}
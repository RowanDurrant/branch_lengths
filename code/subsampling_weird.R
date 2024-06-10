#this script subsamples the fasta files to simulate differing sequencing coverage

library(seqinr)
library(ape)
set.seed(745)
#star outbreak
#how many different proportions of cases to sequence 
proportions = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)/100
for(proportion in proportions){  
            epi_data = read.csv(paste0("output/star_outbreak/star_outbreak.csv"))
            seq_data = read.fasta(paste0("output/star_outbreak/star_outbreak.fasta"))
           
            ids = epi_data$caseID
            sampled_ids = sample(ids, round(length(ids)*proportion), replace = F)
          
            if(length(sampled_ids) >= 5){
              subset = seq_data[names(seq_data) %in% sampled_ids]
  
              write.fasta(subset, names = as.character(sampled_ids[order(sampled_ids)]), 
                        file.out = paste0("output/star_outbreak/star_outbreak_1_",proportion*100,".fasta"), 
                        open = "w", nbchar = 60, as.string = F)
                
              subset_meta = epi_data[epi_data$caseID %in% sampled_ids,]
              write.csv(subset_meta, paste0("output/star_outbreak/star_outbreak_1_",proportion*100,".csv"), 
                        row.names = FALSE)
            
            }
}

##line outbreak
proportions = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)/100
for(proportion in proportions){  
  epi_data = read.csv(paste0("output/line_outbreak/line_outbreak.csv"))
  seq_data = read.fasta(paste0("output/line_outbreak/line_outbreak.fasta"))
  
  ids = epi_data$caseID
  sampled_ids = sample(ids, round(length(ids)*proportion), replace = F)
  
  if(length(sampled_ids) >= 5){
    subset = seq_data[names(seq_data) %in% sampled_ids]
    
    write.fasta(subset, names = as.character(sampled_ids[order(sampled_ids)]), 
                file.out = paste0("output/line_outbreak/line_outbreak_1_",proportion*100,".fasta"), 
                open = "w", nbchar = 60, as.string = F)
    
    subset_meta = epi_data[epi_data$caseID %in% sampled_ids,]
    write.csv(subset_meta, paste0("output/line_outbreak/line_outbreak_1_",proportion*100,".csv"), 
              row.names = FALSE)
    
  }
}



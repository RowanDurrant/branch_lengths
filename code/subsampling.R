library(seqinr)

reps = 5

#sample(1:1000, 10)
#[1] 745 427 139 986 776 285 528 473 588  14

seeds = c(745, 427, 139, 986, 776)
proportion = c(0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.025, 0.01)

outbreak_seed = c(1)
branches = c(43)

  for(j in 1:length(branches)){
    if(dir.exists(paste0("seed",outbreak_seed[j],"outbreak",branches[j],"/unnested_sites")) == F){
      dir.create(paste0("seed",outbreak_seed[j],"outbreak",branches[j],"/unnested_sites"))
      }

    ##unnested
    for(i in 1:reps){
      set.seed(seeds[i])
  
      epi_data = read.csv(paste0("seed",outbreak_seed[j],"outbreak",branches[j],"/simFullCases_perTime_site_",outbreak_seed[j],"_2e-04_",branches[j],".csv"))
      seq_data = read.fasta(paste0("seed",outbreak_seed[j],"outbreak",branches[j],"/simFullCases_site_",outbreak_seed[j],"_2e-04_",branches[j],".fasta"))
     
        # ids = epi_data$caseID[epidata$infD > (max(epidata$infD) - 365)]
      ids = epi_data$caseID
      
      for(k in proportion){
    
       sampled_ids = sample(ids, round(length(ids)*k), replace = F)
    
        if(length(sampled_ids) >= 10){
          subset = seq_data[names(seq_data) %in% sampled_ids]
          percent = k*100
      
          write.fasta(subset, names = as.character(sampled_ids[order(sampled_ids)]), file.out = paste0("seed",outbreak_seed[j],"outbreak",branches[j],"/unnested_sites/sequences_",i,"_",percent,".fasta"), 
                  open = "w", nbchar = 60, as.string = F)
          subset_meta = epi_data[epi_data$caseID %in% sampled_ids,]
          write.csv(subset_meta, paste0("seed",outbreak_seed[j],"outbreak",branches[j],"/unnested_sites/metadata_",i,"_",percent,".csv"), row.names = FALSE)
      
        }
      }
        
    
      
      
  
    }

    
  }
  



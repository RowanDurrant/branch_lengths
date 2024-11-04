#R0s = c(1.05,2,3,8)
R0s = c(1.5, 4, 6)

for(R0 in R0s){
  saved = 0
  seed = 1
  while(saved == 0){
      
    set.seed(seed)
    library(seqinr)
    max = 2000
    
    outbreak = data.frame(caseID = 1,
                          parentID = 0)
    last_gen = c(1)
    while(nrow(outbreak) < max & length(last_gen) != 0){
       for(i in last_gen){
            offspring = rpois(1, lambda = R0)
            if(offspring > 0){
              for(j in 1:offspring){
                secondary = data.frame(caseID = nrow(outbreak) + 1,
                                       parentID = i)
                
                outbreak = rbind(outbreak, secondary)
              }
            }
          }
          last_gen = outbreak$caseID[outbreak$caseID > max(last_gen)]
          
        }
      
    if(nrow(outbreak) > 1000){
      Z = 1
      initialSeq = paste0(rep("A", 10000), collapse = "")
      outbreak$sequence = NA
      outbreak$sequence[outbreak$caseID == 1] = initialSeq
    
      for(i in 2:nrow(outbreak)){
        oldSeq = outbreak$sequence[outbreak$caseID == outbreak$parentID[outbreak$caseID == i]]
        splitSeq = strsplit(oldSeq, split = "")[[1]]
        replaceBases = sample(which(splitSeq == "A"), 1, replace = F)
        splitSeq[replaceBases] = sample(c("T", "C", "G"), 1)
        newSeq = paste(splitSeq, collapse = "")
        outbreak$sequence[outbreak$caseID == i] = newSeq
      }
    
      write.fasta(as.list(outbreak$sequence), outbreak$caseID,
                file.out = paste0("output/deterministic/deterministic_",R0,".fasta"),
                open = "w", nbchar = 60, as.string = F)
      write.csv(outbreak, paste0("output/deterministic/deterministic_",R0,".csv"))
      saved = 1
      print(seed)
    }else{print("Not enough cases. Try a new seed")
      seed = seed + 1}
  
    
  }

  
}

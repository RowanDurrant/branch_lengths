library(seqinr)

R0s = c(1,1.05,1.2,1.5,1.7,2,3,4,5,6)

max = 2000 #no. cases reached at generation that simulation cuts off at
min = 1000 #minimum number of cases in outbreak

for(R0 in R0s){
  saved = 0
  seed = 1
  while(saved == 0){
      
    set.seed(seed)
    
    outbreak = data.frame(caseID = 1,
                          parentID = 0)
    last_gen = c(1)
    no_gens = 0
    while((nrow(outbreak) < max | no_gens < 5 ) & length(last_gen) != 0){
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
          no_gens = no_gens + 1
        }
      
    if(nrow(outbreak) > min){
      Z = 1
      initialSeq = paste0(rep("A", 15000), collapse = "")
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

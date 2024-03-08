library(seqinr)
library(ape)
source("code/mutations_function_time.R")

set.seed(758)

seeds = c(1, 2, 3, 4, 5, 4)
branches = c(43, 12, 34, 21, 165, 28)

perTimeRates = 2*10^-3 #subs/site/year
SI_meanlog <- 2.96
SI_sdlog <-  0.82

initialSeq = paste0(sample(c("A","T","C","G"), 11923, replace = T), collapse = "")
  
for(k in 1:length(seeds)){
  
  for(perTimeRate in perTimeRates){

      if(dir.exists(paste0("seed",seeds[k],"outbreak",branches[k])) == F){
        dir.create(paste0("seed",k,"outbreak",g))
      }
      load(paste0("input/seed",seeds[k],".Rdata"))
      outMatrix = as.data.frame(out$caseMat)
      outMatrix = outMatrix[order(outMatrix$caseID),]
      initialInfections = outMatrix$caseID[outMatrix$parentID == 0]
      
      previousGen = branches[k]
      descendents = c(previousGen)
      
      offspring = 1 
      while(offspring > 0){
        previousGen = outMatrix$caseID[outMatrix$parentID %in% previousGen]
        descendents = append(descendents, previousGen)
        offspring = length(previousGen)
      }
      
      outMatrix = outMatrix[outMatrix$caseID %in% descendents,]
      
  
      if(nrow(outMatrix) >= 100){
        timelim = c(0, max(outMatrix$infD))
        for(i in initialInfections){
          outMatrix$sequence[outMatrix$caseID == i] = initialSeq
        }
        
        allCases = outMatrix$caseID[order(outMatrix$caseID)]
        
        for(j in allCases){
          if(is.na(outMatrix$sequence[outMatrix$caseID == j]) == T){
            time = outMatrix$infD[outMatrix$caseID == j] - 
              outMatrix$infD[outMatrix$caseID == outMatrix$parentID[outMatrix$caseID ==j]]
            outMatrix$sequence[outMatrix$caseID == j] = viralSeq(outMatrix$sequence[outMatrix$caseID == outMatrix$parentID[outMatrix$caseID ==j]],
                                                                 perTimeRate, time)
            print(j)
            
          }
        }
        
    
          write.fasta(as.list(outMatrix$sequence), outMatrix$caseID, 
                      file.out = paste0("seed",seeds[k],"outbreak",branches[k],"/simFullCases_",seeds[k],"_",perTimeRate,"_",branches[k],".fasta"), 
                      open = "w", nbchar = 60, as.string = F)
          write.csv(outMatrix[,1:10], paste0("seed",seeds[k],"outbreak",branches[k],"/simFullCases_perTime_",seeds[k],"_",perTimeRate,"_",branches[k],".csv"))
      
    
        
      }
  
  
      
    }
    
  }


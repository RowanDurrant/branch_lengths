library(seqinr)
library(ape)
source("code/mutations_function_time.R")

#star outbreak
set.seed(745)

perTimeRate = 0.0002 #subs/site/year
SI_meanlog <- 2.96
SI_sdlog <-  0.82

initialSeq = paste0(sample(c("A","T","C","G"), 11923, replace = T), collapse = "")
  
      outMatrix = read.csv("output/star_outbreak/star_outbreak.csv")
      outMatrix = outMatrix[order(outMatrix$caseID),]
      
      initialInfections = outMatrix$caseID[outMatrix$parentID == 0]
      
previousGen = 1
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
                      file.out = paste0("output/star_outbreak/star_outbreak.fasta"), 
                      open = "w", nbchar = 60, as.string = F)
      
    
        
      }
  
      ##line outbreak
      
      perTimeRate = 0.0002 #subs/site/year
      SI_meanlog <- 2.96
      SI_sdlog <-  0.82
      
      initialSeq = paste0(sample(c("A","T","C","G"), 11923, replace = T), collapse = "")
      
      outMatrix = read.csv("output/line_outbreak/line_outbreak.csv")
      outMatrix = outMatrix[order(outMatrix$caseID),]
      initialInfections = outMatrix$caseID[outMatrix$parentID == 0]
      
      previousGen = 1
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
                    file.out = paste0("output/line_outbreak/line_outbreak.fasta"), 
                    open = "w", nbchar = 60, as.string = F)
        
        
        
      }


library(seqinr)
library(ape)
source("code/mutations_function_time_sites.R")

set.seed(758)

seeds = 1
branches = 43

perTimeRates = 2*10^-4 #subs/site/year
percentCases = 100
SI_meanlog <- 2.96
SI_sdlog <-  0.82

tab=read.table('../Rabies-Lineage-Emergence/input/AL_Cosmopolitan_AF1b_whole_genome_nucleotide_alignment.fasta.rate',header=TRUE)
tab$normalised = tab$Rate/sum(tab$Rate)

#in order a-c, a-g, a-t, c-g, c-t, g-t - values from iqtree logs
rate_params = c(1.33618, 8.65175, 0.55964, 0.18692, 10.68709, 1.00000)
translv = rate_params/sum(rate_params)

initialSeq = tolower(readChar("../Rabies-Lineage-Emergence/input/KR906741_init.txt", nchars=11922))

for(k in seeds){
  
  if(dir.exists(paste0("seed",seeds[k],"outbreak",branches[k])) == F){
    dir.create(paste0("seed",k,"outbreak",g))
  }
  for(perTimeRate in perTimeRates){
    for(g in branches){
      
      load(paste0("input/seed",k,".Rdata"))
      outMatrix = as.data.frame(out$caseMat)
      outMatrix = outMatrix[order(outMatrix$caseID),]
      initialInfections = outMatrix$caseID[outMatrix$parentID == 0]
      
      previousGen = g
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
                                                                 perTimeRate, time, tab$normalised, translv)
            print(j)
            
          }
        }
        
        
        write.fasta(as.list(outMatrix$sequence), outMatrix$caseID, 
                    file.out = paste0("seed",seeds[k],"outbreak",branches[k],"/simFullCases_site_",seeds[k],"_",perTimeRate,"_",branches[k],".fasta"), 
                    open = "w", nbchar = 60, as.string = F)
        write.csv(outMatrix[,1:10], paste0("seed",seeds[k],"outbreak",branches[k],"/simFullCases_perTime_site_",seeds[k],"_",perTimeRate,"_",branches[k],".csv"))
        
      }
  
  
      
    }
    
  }

}

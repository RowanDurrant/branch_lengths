library(seqinr)
library(ape)
source("code/mutations_function_time_sites.R")

set.seed(758)

perTimeRate = 0.0002 #subs/site/year

#site-specific substitution rates calculated in IQtree
tab=read.table('input/AL_Cosmopolitan_AF1b_whole_genome_nucleotide_alignment.fasta.rate',header=TRUE)
tab$normalised = tab$Rate/sum(tab$Rate)

#in order a-c, a-g, a-t, c-g, c-t, g-t - values from IQtree logs
rate_params = c(1.33618, 8.65175, 0.55964, 0.18692, 10.68709, 1.00000)
translv = rate_params/sum(rate_params)

#earliest full AF1b sequence
initialSeq = tolower(readChar("input/KR906741_init.txt", nchars=11922))
  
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
                                                    perTimeRate, time, tab$normalised, translv)
      print(j)
            
        }
      }
        
    
    write.fasta(as.list(outMatrix$sequence), outMatrix$caseID, 
                file.out = paste0("output/star_outbreak/star_outbreak.fasta"), 
                open = "w", nbchar = 60, as.string = F)
      
    
        
    }
  
##line outbreak
initialSeq = tolower(readChar("input/KR906741_init.txt", nchars=11922))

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
                                                    perTimeRate, time, tab$normalised, translv)
      print(j)
            
        }
      }
        
        
    write.fasta(as.list(outMatrix$sequence), outMatrix$caseID, 
              file.out = paste0("output/line_outbreak/line_outbreak.fasta"), 
              open = "w", nbchar = 60, as.string = F)
        
        
        
  }


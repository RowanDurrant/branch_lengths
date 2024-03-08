#this script takes Elaine's branching process epi model output and simulates
#a genome sequence associated with each case.

library(seqinr)
library(ape)
source("code/mutations_function_time_sites.R")

set.seed(758)

#which simulated outbreaks to use
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2*10^-3, 2*10^-4, 2*10^-6) #subs/site/year
R0s = c(1.05, 1.7)

#site-specific substitution rates calculated in IQtree
tab=read.table('input/AL_Cosmopolitan_AF1b_whole_genome_nucleotide_alignment.fasta.rate',header=TRUE)
tab$normalised = tab$Rate/sum(tab$Rate)

#in order a-c, a-g, a-t, c-g, c-t, g-t - values from IQtree logs
rate_params = c(1.33618, 8.65175, 0.55964, 0.18692, 10.68709, 1.00000)
translv = rate_params/sum(rate_params)

#earliest full AF1b sequence
initialSeq = tolower(readChar("input/KR906741_init.txt", nchars=11922))

for(k in seeds){
  for(r in R0s){
    for(perTimeRate in perTimeRates){
      for(g in branches){
        #the R0=1.05 and R0=1.7 sim outputs have different file types 
        #so need to load in differently
        if(r == 1.05){
          load(paste0("input/R01.05/seed",k,".Rdata"))
          outMatrix = as.data.frame(out$caseMat)
          outMatrix = outMatrix[order(outMatrix$caseID),]}
        if(r == 1.7){
          outMatrix = readRDS(paste0("input/R01.7/seed",k,".Rds"))
          outMatrix = as.data.frame(outMatrix$caseMat)
          outMatrix = outMatrix[order(outMatrix$caseID),]}
        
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
        
        #make sure the 1% sample has at least 5 cases
        if(nrow(outMatrix) >= 500){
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
                      file.out = paste0("output/simulation_output/simFullCases_",r,"_",k,"_",perTimeRate,"_",g,".fasta"), 
                      open = "w", nbchar = 60, as.string = F)
          write.csv(outMatrix[,1:10], paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          
        }
      }
    }
  }
}

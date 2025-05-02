#this script takes Elaine's branching process epi model output and simulates
#a genome sequence associated with each case.

library(seqinr)
library(ape)
source("code/mutations_function_time_sites.R")

set.seed(758)

#which simulated outbreaks to use
#each outbreak is seeded by 273 introductions, so I split them up into 273 chains
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2*10^-3, 2*10^-4, 2*10^-6) #subs/site/year
R0s = c(1.7)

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
      
      #the R0=1.05 and R0=1.7 sim outputs have different file types 
      #so need to load in differently
      if(r == 1.05){
        load(paste0("input/R01.05/seed",k,".Rdata"))
        outMatrix = as.data.frame(out$caseMat)
        outMatrix = outMatrix[order(outMatrix$caseID),]
      }
      if(r == 1.7){
        outMatrix = readRDS(paste0("input/R01.7/seed",k,".Rds"))
        outMatrix = as.data.frame(outMatrix$caseMat)
        outMatrix = outMatrix[order(outMatrix$caseID),]
      }
      
      for(g in branches){

        previousGen = g
        descendents = c(previousGen)
        offspring = 1 
        
        #continue to end of transmission chain
        while(offspring > 0){
          previousGen = outMatrix$caseID[outMatrix$parentID %in% previousGen]
          descendents = append(descendents, previousGen)
          offspring = length(previousGen)
        }
        
        branchCases = outMatrix[outMatrix$caseID %in% descendents,]
        
        #make sure the 1% sample has at least 5 cases and that the 
        #R0 = 1.7 sims still have similar sizes to the base sims
        #(R0=1.05 sim longest chain is 15,287 cases)

        if(nrow(branchCases) >= 500 & nrow(branchCases) <= 15287){
          branchCases$sequence[branchCases$caseID == g] = initialSeq
          allCases = branchCases$caseID[order(branchCases$caseID)]
          
          for(j in allCases){
            if(is.na(branchCases$sequence[branchCases$caseID == j]) == T){
              
              time = branchCases$transD[branchCases$caseID == j] - 
                branchCases$infD[branchCases$caseID == j]
              
              branchCases$sequence[branchCases$caseID == j] = 
                viralSeq(branchCases$sequence[branchCases$caseID == 
                                                branchCases$parentID[branchCases$caseID ==j]],
                                                perTimeRate, time, tab$normalised, translv)
              print(j)
              
            }
          }
          
          write.fasta(as.list(branchCases$sequence), branchCases$caseID, 
                      file.out = paste0("output/simulation_output/simFullCases_",r,"_",k,"_",perTimeRate,"_",g,".fasta"), 
                      open = "w", nbchar = 60, as.string = F)
          write.csv(branchCases[,1:10], paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          
          }
        }
      }
    }
  }


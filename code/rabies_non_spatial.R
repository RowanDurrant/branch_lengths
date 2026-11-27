`%!in%` = Negate(`%in%`)
library(seqinr)
source("code/mutations_function_time_sites.R")

#reps = 20
reps = 10

R0 = c(1.05, 1.7)
nbinom_sizes = c(
  #1.33,
  0.25,0.5,1,2)

max = 2000
min = 500 #minimum number of cases in outbreak

#site-specific substitution rates calculated in IQtree
tab=read.table('input/AL_Cosmopolitan_AF1b_whole_genome_nucleotide_alignment.fasta.rate',header=TRUE)
tab$normalised = tab$Rate/sum(tab$Rate)

#in order a-c, a-g, a-t, c-g, c-t, g-t - values from IQtree logs
rates = c(1.33618, 8.65175, 0.55964, 0.18692, 10.68709, 1.00000)
translv = rates/sum(rates)

#earliest full AF1b sequence
initialSeq = tolower(readChar("input/KR906741_init.txt", nchars=11922))

subrates = c(0.0002, 0.002)

for(m in subrates){
  for(s in nbinom_sizes){
    for(r in R0){
      seed = 1
      for(k in 1:reps){
        saved = 0
        while(saved == 0){
          
          set.seed(seed)
          
          outbreak = data.frame(caseID = 1,
                                parentID = 0,
                                infD = 0,
                                transD = rlnorm(1, meanlog = 2.96, sdlog = 0.82))
          last_gen = c(1)
          no_gens = 0
          while(nrow(outbreak) < max & length(last_gen) != 0){
            for(i in last_gen){
              offspring = rnbinom(1, mu = r, size = s)
              if(offspring > 0){
                for(j in 1:offspring){
                  secondary = data.frame(caseID = nrow(outbreak) + 1,
                                         parentID = i,
                                         infD = outbreak$transD[outbreak$caseID == i],
                                         transD = outbreak$transD[outbreak$caseID == i] + rlnorm(1, meanlog = 2.96, sdlog = 0.82))
                  
                  outbreak = rbind(outbreak, secondary)
                }
              }
            }
            last_gen = outbreak$caseID[outbreak$caseID > max(last_gen)]
            no_gens = no_gens + 1
          }
          
          if(nrow(outbreak) > min){
            outbreak$sequence = NA
            outbreak$sequence[outbreak$caseID == 1] = initialSeq
            
            for(i2 in 2:nrow(outbreak)){
              oldSeq = outbreak$sequence[outbreak$caseID == outbreak$parentID[outbreak$caseID == i2]]
              mutatedSeq = viralSeq(oldSeq, m, (outbreak$transD[i2]-outbreak$infD[i2]), tab$normalised, translv)
              
              outbreak$sequence[outbreak$caseID == i2] = mutatedSeq
            }
            
            write.fasta(as.list(outbreak$sequence), outbreak$caseID,
                        file.out = paste0("output/rabies_alt/rabies_",r,"_",s,"_",m,"_",seed,".fasta"),
                        open = "w", nbchar = 60, as.string = F)
            outbreak = outbreak[,1:4]
            
            hist(outbreak$transD, breaks = 100)
            write.csv(outbreak, paste0("output/rabies_alt/rabies_",r,"_",s,"_",m,"_",seed,".csv"))
            saved = 1
            print(seed)
            seed = seed + 1
          }
          else{
            print("Not enough cases. Try a new seed")
            seed = seed + 1}
          
          
        }
      }
    }
  }
}


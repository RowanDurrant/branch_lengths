library(seqinr)

R0 = 1.7
nbinom_sizes = c(0.1,1,10)
reps = 10

max = 2000 #no. cases reached at generation that simulation cuts off at
min = 1000 #minimum number of cases in outbreak

#site-specific substitution rates calculated in IQtree
tab=read.table('input/AL_Cosmopolitan_AF1b_whole_genome_nucleotide_alignment.fasta.rate',header=TRUE)
tab$normalised = tab$Rate/sum(tab$Rate)

#in order a-c, a-g, a-t, c-g, c-t, g-t - values from IQtree logs
rates = c(1.33618, 8.65175, 0.55964, 0.18692, 10.68709, 1.00000)
translv = rates/sum(rates)

translv = rate_params/sum(rate_params)

#earliest full AF1b sequence
initialSeq = tolower(readChar("input/KR906741_init.txt", nchars=11922))

mutRate = 0.0002 * (28/365) * nchar(initialSeq)

for(s in nbinom_sizes){
  completed = 0
  seed = 1
  while(completed < reps){
    saved = 0
    while(saved == 0){
      
      set.seed(seed)
      
      outbreak = data.frame(caseID = 1,
                            parentID = 0)
      last_gen = c(1)
      no_gens = 0
      while(nrow(outbreak) < max & length(last_gen) != 0){
        for(i in last_gen){
          offspring = rnbinom(1, mu = R0, size = s)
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
        outbreak$sequence = NA
        outbreak$sequence[outbreak$caseID == 1] = initialSeq
        
        for(i2 in 2:nrow(outbreak)){
          oldSeq = outbreak$sequence[outbreak$caseID == outbreak$parentID[outbreak$caseID == i2]]
          splitSeq = strsplit(oldSeq, split = "")[[1]]
          
          noMuts = rpois(1, mutRate)
          if(noMuts > 0){
            replaceBases = sample(1:length(splitSeq), noMuts, replace = F, prob = tab$normalised)
            for(i3 in replaceBases){
              if(splitSeq[i3] == "a"){
                splitSeq[i3] = sample(c("c","g","t"), prob = translv[c(1,2,3)], 1)
              }
              else if(splitSeq[i3] == "c"){
                splitSeq[i3] = sample(c("a","g","t"), prob = translv[c(1,4,5)], 1)
              }
              else if(splitSeq[i3] == "g"){
                splitSeq[i3] = sample(c("a","c","t"), prob = translv[c(2,4,6)], 1)
              }
              else if(splitSeq[i3] == "t"){
                splitSeq[i3] = sample(c("a","g","c"), prob = translv[c(3,6,5)], 1)
              }
            }
          }
          
          mutatedSeq = paste(splitSeq, collapse = "")
          
          outbreak$sequence[outbreak$caseID == i2] = mutatedSeq
        }
        
        write.fasta(as.list(outbreak$sequence), outbreak$caseID,
                    file.out = paste0("output/overdispersion/overdispersion_",R0,"_",s,"_",completed+1,".fasta"),
                    open = "w", nbchar = 60, as.string = F)
        write.csv(outbreak, paste0("output/overdispersion/overdispersion",R0,"_",s,"_",completed+1,".csv"))
        saved = 1
        print(seed)
        seed = seed + 1
      }else{print("Not enough cases. Try a new seed")
        seed = seed + 1}
      
      
    }
    
    completed = completed + 1
  }
 
  
}

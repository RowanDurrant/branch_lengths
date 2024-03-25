set.seed(3847)
library(seqinr)
max = 100

#R0 parameter values from Townsend et al., 2013
R0 = 1.20
dispersion = 1.33

outbreak = data.frame(caseID = 1,
                      parentID = 0)
last_gen = c(1)
while(nrow(outbreak) < max & length(last_gen) != 0){
   for(i in last_gen){
        offspring = rnbinom(1, mu = R0, size = dispersion)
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
  

set.seed(758)

Z = 1
initialSeq = paste0(rep("A", 100), collapse = "")
outbreak$sequence = NA
outbreak$sequence[outbreak$caseID == 1] = initialSeq

for(i in 2:nrow(outbreak)){
  oldSeq = outbreak$sequence[outbreak$caseID == outbreak$parentID[outbreak$caseID == i]]
  splitSeq = strsplit(oldSeq, split = "")[[1]]
  replaceBases = sample(1:length(splitSeq), 1, replace = F)
  splitSeq[replaceBases] = sample(c("A", "T", "C", "G"), 1)
  newSeq = paste(splitSeq, collapse = "")
  outbreak$sequence[outbreak$caseID == i] = newSeq
}

write.fasta(as.list(outbreak$sequence), outbreak$caseID,
            file.out = "output/deterministic/deterministic.fasta",
            open = "w", nbchar = 60, as.string = F)
write.csv(outbreak, "output/deterministic/deterministic.csv")

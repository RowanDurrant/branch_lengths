viralSeq = function(seq, perTimeRate, time){
  mutRate = perTimeRate * (4/3) * nchar(seq) #rate of mutation per base
  splitSeq = strsplit(seq, split = "")[[1]]
  
  noMuts = rpois(1, mutRate*(time/365))
  if(noMuts > 0){
    replaceBases = sample(1:length(splitSeq), noMuts, replace = F)
    for(i in replaceBases){
      splitSeq[i] = sample(c("a", "t", "c", "g"), 1)
    }
  }
  
  mutatedSeq = paste(splitSeq, collapse = "")
  return(mutatedSeq)
}
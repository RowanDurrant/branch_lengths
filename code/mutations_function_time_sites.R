#seq = the parent sequence
#perTimeRate = clock rate in subs/site/year
#rates = normalised site-specific subsitution rates, vector length of seq
#translv = transversion and translation paramters, normalised in order a-c, a-g, a-t,
#           c-g, c-t, g-t

viralSeq = function(seq, perTimeRate, time, rates, translv){
  mutRate = perTimeRate * nchar(seq)  
  splitSeq = strsplit(seq, split = "")[[1]]

  noMuts = rpois(1, mutRate*(time/365))
  if(noMuts > 0){
    replaceBases = sample(1:length(splitSeq), noMuts, replace = F, prob = rates)
    for(i in replaceBases){
      if(splitSeq[i] == "a"){
        splitSeq[i] = sample(c("c","g","t"), prob = translv[c(1,2,3)], 1)
      }
      else if(splitSeq[i] == "c"){
        splitSeq[i] = sample(c("a","g","t"), prob = translv[c(1,4,5)], 1)
      }
      else if(splitSeq[i] == "g"){
        splitSeq[i] = sample(c("a","c","t"), prob = translv[c(2,4,6)], 1)
      }
      else if(splitSeq[i] == "t"){
        splitSeq[i] = sample(c("a","g","c"), prob = translv[c(3,6,5)], 1)
      }
    }
  }
  
  mutatedSeq = paste(splitSeq, collapse = "")
  return(mutatedSeq)
}

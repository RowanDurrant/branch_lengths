#caseID, parentID, infD, transD
total_cases = 1000
SI_meanlog <- 2.96
SI_sdlog <-  0.82

set.seed(734)
star_outbreak = data.frame(caseID = 1,
                           parentID = 0,
                           infD = 0,
                           transD = as.numeric(rlnorm(1, meanlog = SI_meanlog, sdlog = SI_sdlog)))

for(i in 2:total_cases){
  star_outbreak = rbind(star_outbreak,
                        data.frame(caseID = i,
                                   parentID = 1,
                                   infD = star_outbreak$transD[star_outbreak$caseID == 1],
                                   transD = (rlnorm(1, meanlog = SI_meanlog, sdlog = SI_sdlog) + 
                                               star_outbreak$transD[star_outbreak$caseID == 1])))
  
}
write.csv(star_outbreak, "star_outbreak/star_outbreak.csv")

line_outbreak = data.frame(caseID = 1,
                           parentID = 0,
                           infD = 0,
                           transD = as.numeric(rlnorm(1, meanlog = SI_meanlog, sdlog = SI_sdlog)))

for(i in 2:total_cases){
  line_outbreak = rbind(line_outbreak,
                        data.frame(caseID = i,
                                   parentID = i-1,
                                   infD = line_outbreak$transD[line_outbreak$caseID == i-1],
                                   transD = (rlnorm(1, meanlog = SI_meanlog, sdlog = SI_sdlog) + 
                                               line_outbreak$transD[line_outbreak$caseID == i-1])))
  
}
write.csv(line_outbreak, "line_outbreak/line_outbreak.csv")
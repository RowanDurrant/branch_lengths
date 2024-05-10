library(stringr)
par(mfrow = c(1,1))
plot(NULL, ylim = c(0,15), xlim = c(0,15))

for(i in 1:10){
  no_survive = c()
  no_seqs = c()
  seqs_2 = c("O", "OA", "OB", "OAC", "OAD", "OBI", "OBJ",
             "OACE", "OACF", "OADG", "OADH", "OBJK", "OBIL",
             "OBJM", "OBJN")
  for(j in 1:16){
    no_survive = append(no_survive, length(unique(str_split(paste(seqs_2, collapse = ""), pattern = "")[[1]])))
    no_seqs = append(no_seqs, length(seqs_2))
    
    seqs_2 = seqs_2[-sample(1:length(seqs_2),1)]
  }
  lines(no_survive ~ no_seqs, col = "red")
}



for(i in 1:10){
  
  no_survive = c()
  no_seqs = c()
  seqs_1.3 = c("O", "OA", "OB", "OAC", "OBD", "OACE", "OBDF",
               "OBDG", "OACEH", "OACEI", "OBDFJ", "OBDGK",
               "OACEIN", "OBDFJL", "OBDGKM")
  
  for(j in 1:16){
    no_survive = append(no_survive, length(unique(str_split(paste(seqs_1.3, collapse = ""), pattern = "")[[1]])))
    no_seqs = append(no_seqs, length(seqs_1.3))
    
    seqs_1.3 = seqs_1.3[-sample(1:length(seqs_1.3),1)]
  }
  lines(no_survive ~ no_seqs, col = "blue")
}


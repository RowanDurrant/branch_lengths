library(ape)
library(tidyr)
library(ggplot2)
library(ggbreak)
library("scales")

generation_interval = 32/365 #Mike's GI estimate

sub_rate_siaya = 1.2721E-3 #tempest estimate
sub_rate_cambodia = 2.982*10^-4 #from BEAST log file
sub_rate_el_pedregal = 6.307E-4 #tempest estimate

MR = c()
MR[1] = generation_interval*sub_rate_cambodia
MR[2] = generation_interval*sub_rate_siaya
MR[3] = generation_interval*sub_rate_el_pedregal

cambodia_all = read.tree("other_outbreaks/Cambodia_aligned.fasta.treefile")
siaya = read.tree("other_outbreaks/siaya_af1a_c1.fasta.treefile")
elpedregal = read.tree("other_outbreaks/el_pedregal.fasta.treefile")

mean_branchlength = c()
mean_branchlength[1] = mean(cambodia_all$edge.length)
mean_branchlength[2] = mean(siaya$edge.length)
mean_branchlength[3] = mean(elpedregal$edge.length)

tips =c()
tips[1] = length(cambodia_all$tip.label)
tips[2] = length(siaya$tip.label)
tips[3] = length(elpedregal$tip.label)

f = function(p, m = MR[i], 
             S = tips[i], L = mean_branchlength[i]){
  2*L*sqrt(p) - (m*(S-p)/(S-1))
  
}

prop_ests=c()
for(i in 1:length(tips)){
  prop_ests[i] = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
}

tips[1]/prop_ests[1] #Cambodia all: 1,001,792; 0.00035
tips[2]/prop_ests[2] #Siaya: 3,630; 0.00441
tips[3]/prop_ests[3] #El Pedregal: 119; 0.08411

Outbreak = c("Romblon,\nPhilippines", "Siaya,\nKenya", "El Pedregal,\nPeru", "Cambodia")
Sequences = c(24, 16, 10, 351)
Cases = c(139, 3630, 119, 1001792) - Sequences

data = as.data.frame(cbind(Outbreak, Sequences, Cases))
data = pivot_longer(data, cols = c(Sequences, Cases))

ggplot(data, aes(fill=name, y=as.numeric(value), x=Outbreak)) + 
  geom_bar(position="stack", stat="identity") +
  scale_y_break(c(360,3000))+scale_y_break(c(4000,1001000))+
  theme_bw() + ylab("count")+
  scale_fill_viridis_d(name = "")+
  coord_flip()

names = c()
for(i in 1:tips[1]){
  names = append(names, str_split(cambodia_all$tip.label[i], pattern = "_")[[1]][1])
}
names = names[order(names)]
paste0(names, collapse = ", ")

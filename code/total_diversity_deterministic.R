library(ggplot2)
library(dplyr)
library(ape)
library(ggpubr)

#R0 = 1.05 outbreak ----------------------------

proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)
total_branchlength = c()
proportion_seqd = c()
epidata1 = read.csv(paste0("output/deterministic/deterministic_1.05.csv"))
mytree1 = read.tree("output/deterministic/deterministic_1.05.fasta.treefile")
est_total_diversity1 = sum(mytree1$edge.length)

for(proportion in proportions){ 
  if(file.exists(paste0("output/deterministic/",proportion,"_1.05.fasta.treefile"))){
    
    mytree1 = read.tree(paste0("output/deterministic/",proportion,"_1.05.fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree1$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree1$tip.label)/nrow(epidata1)))
    
  }
}

df_total_diversity1 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity1 = mutate_all(df_total_diversity1, function(x) as.numeric(as.character(x)))

p1 = ggplot(data = df_total_diversity1, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity1*sqrt(x), colour = "black")+
  stat_function(fun = function(x) est_total_diversity1*((1.05*x)/(1.05+x-1)), 
                colour = "blue")+
  theme_bw()+ ylim(0.04,0.15)+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("R0=1.05 outbreak")

#R0 = 1.5

total_branchlength = c()
proportion_seqd = c()
epidata2 = read.csv(paste0("output/deterministic/deterministic_1.5.csv"))
mytree2 = read.tree("output/deterministic/deterministic_1.5.fasta.treefile")
est_total_diversity2 = sum(mytree2$edge.length)

for(proportion in proportions){ 
  if(file.exists(paste0("output/deterministic/",proportion,"_1.5.fasta.treefile"))){
    
    mytree2 = read.tree(paste0("output/deterministic/",proportion,"_1.5.fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree2$edge.length))
    proportion_seqd = append(proportion_seqd, 
                             (length(mytree2$tip.label)/nrow(epidata2)))
    
  }
}

df_total_diversity2 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity2 = mutate_all(df_total_diversity2, function(x) as.numeric(as.character(x)))

p2 = ggplot(data = df_total_diversity2, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity2*sqrt(x), colour = "black")+
  stat_function(fun = function(x) est_total_diversity2*((1.5*x)/(1.5+x-1)), colour = "blue")+
  theme_bw()+ ylim(0.04,0.16)+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("R0=1.5 outbreak")


#R0 = 2

total_branchlength = c()
proportion_seqd = c()
epidata3 = read.csv(paste0("output/deterministic/deterministic_2.csv"))
mytree3 = read.tree("output/deterministic/deterministic_2.fasta.treefile")
est_total_diversity3 = sum(mytree3$edge.length)

for(proportion in proportions){ 
  if(file.exists(paste0("output/deterministic/",proportion,"_2.fasta.treefile"))){
    
    mytree3 = read.tree(paste0("output/deterministic/",proportion,"_2.fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree3$edge.length))
    proportion_seqd = append(proportion_seqd, 
                             (length(mytree3$tip.label)/nrow(epidata3)))
    
  }
}

df_total_diversity3 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity3 = mutate_all(df_total_diversity3, function(x) as.numeric(as.character(x)))

p3 = ggplot(data = df_total_diversity3, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity3*sqrt(x), 
                aes(colour = "T*sqrt(p)"))+
  stat_function(fun = function(x) est_total_diversity3*((2*x)/(2+x-1)), 
                aes(colour = "T*((R*p)/(2+p-1))"))+
  theme_bw()+ ylim(0.04,0.255)+
  scale_colour_manual(values = c("blue", "black"),
                      name = "line")+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("R0=2 outbreak")


library(ggpubr)
ggarrange(p1,p2,p3, nrow = 1,
          common.legend = T, legend = "bottom")

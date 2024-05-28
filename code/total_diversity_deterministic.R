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
  stat_function(fun = function(x) est_total_diversity1*sqrt(x), 
                aes(colour = "T*sqrt(p)"))+
  stat_function(fun = function(x) est_total_diversity1*((1.05*x)/(1.05+x-1)), 
                aes(colour = "T*((R*p)/(R+p-1))"))+
  stat_function(fun = function(x) est_total_diversity1*(x^(1-(1/1.05))), 
                aes(colour = "T*(p^(1-1/R))"))+
  theme_bw()+ ylim(0.05,0.4)+
  scale_colour_manual(values = c("red", "blue", "black"),
                      name = "line")+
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
  stat_function(fun = function(x) est_total_diversity2*sqrt(x), 
                aes(colour = "T*sqrt(p)"))+
  stat_function(fun = function(x) est_total_diversity2*((1.5*x)/(1.5+x-1)), 
                aes(colour = "T*((R*p)/(R+p-1))"))+
  stat_function(fun = function(x) est_total_diversity2*(x^(1-(1/1.5))), 
                aes(colour = "T*(p^(1-1/R))"))+
  theme_bw()+ ylim(0.05,0.4)+
  scale_colour_manual(values = c("red", "blue", "black"),
                      name = "line")+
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
                aes(colour = "T*((R*p)/(R+p-1))"))+
  stat_function(fun = function(x) est_total_diversity3*(x^(1-(1/2))), 
                aes(colour = "T*(p^(1-1/R))"))+
  theme_bw()+ ylim(0.05,0.4)+
  scale_colour_manual(values = c("red", "blue", "black"),
                      name = "line")+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("R0=2 outbreak")

#R0 = 3

total_branchlength = c()
proportion_seqd = c()
epidata4 = read.csv(paste0("output/deterministic/deterministic_3.csv"))
mytree4 = read.tree("output/deterministic/deterministic_3.fasta.treefile")
est_total_diversity4 = sum(mytree4$edge.length)

for(proportion in proportions){ 
  if(file.exists(paste0("output/deterministic/",proportion,"_3.fasta.treefile"))){
    
    mytree4 = read.tree(paste0("output/deterministic/",proportion,"_3.fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree4$edge.length))
    proportion_seqd = append(proportion_seqd, 
                             (length(mytree4$tip.label)/nrow(epidata4)))
    
  }
}

df_total_diversity4 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity4 = mutate_all(df_total_diversity4, function(x) as.numeric(as.character(x)))

p4 = ggplot(data = df_total_diversity4, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity4*sqrt(x), 
                aes(colour = "T*sqrt(p)"))+
  stat_function(fun = function(x) est_total_diversity4*((3*x)/(3+x-1)), 
                aes(colour = "T*((R*p)/(R+p-1))"))+
  stat_function(fun = function(x) est_total_diversity4*(x^(1-(1/3))), 
                aes(colour = "T*(p^(1-1/R))"))+
  theme_bw()+ ylim(0.05,0.4)+
  scale_colour_manual(values = c("red", "blue", "black"),
                      name = "line")+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("R0=3 outbreak")


library(ggpubr)
ggarrange(p1,p2,p3,p4, nrow = 2, ncol = 2,
          common.legend = T, legend = "bottom")

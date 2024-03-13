library(ggplot2)
library(dplyr)
library(ape)
library(ggpubr)

#Normal outbreak ----------------------------

k = 1
r = 1.05
g = 115
perTimeRate = 0.002
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

epidata1 = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
est_total_diversity1 = nrow(epidata1)*0.002*(26.7/365)

total_branchlength = c()
proportion_seqd = c()

for(proportion in proportions){ 
  if(file.exists(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))){
    
    mytree1 = read.tree(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree1$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree1$tip.label)/nrow(epidata1)))
    
  }
}

df_total_diversity1 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity1 = mutate_all(df_total_diversity1, function(x) as.numeric(as.character(x)))
  
p1 = ggplot(data = df_total_diversity1, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity1*sqrt(x), colour = "black")+
  theme_bw()+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("Normal outbreak")

#star outbreak -------------------------
epidata2 = read.csv(paste0("output/star_outbreak/star_outbreak.csv"))
est_total_diversity2 = nrow(epidata2)*0.0002*(26.7/365)

total_branchlength = c()
proportion_seqd = c()
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

for(proportion in proportions){ 
  if(file.exists(paste0("output/star_outbreak/star_outbreak_1_",proportion*100,".fasta.treefile"))){
    
    mytree2 = read.tree(paste0("output/star_outbreak/star_outbreak_1_",proportion*100,".fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree2$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree2$tip.label)/nrow(epidata2)))
    
  }
}

df_total_diversity2 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity2 = mutate_all(df_total_diversity2, function(x) as.numeric(as.character(x)))

p2 = ggplot(data = df_total_diversity2, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity2*sqrt(x), colour = "black")+
  theme_bw()+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("Star outbreak")
                
#line outbreak -------------------------
epidata3 = read.csv(paste0("output/line_outbreak/line_outbreak.csv"))
est_total_diversity3 = nrow(epidata3)*0.0002*(26.7/365)

total_branchlength = c()
proportion_seqd = c()
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

for(proportion in proportions){ 
  if(file.exists(paste0("output/line_outbreak/line_outbreak_1_",proportion*100,".fasta.treefile"))){
    
    mytree3 = read.tree(paste0("output/line_outbreak/line_outbreak_1_",proportion*100,".fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree3$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree3$tip.label)/nrow(epidata3)))
    
  }
}

df_total_diversity3 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity3 = mutate_all(df_total_diversity3, function(x) as.numeric(as.character(x)))

p3 = ggplot(data = df_total_diversity3, aes(x = proportion_seqd, y = total_branchlength))+
  geom_point()+
  stat_function(fun = function(x) est_total_diversity3*sqrt(x), colour = "black")+
  theme_bw()+
  ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
  ggtitle("Line outbreak")

ggarrange(p1,p2,p3, nrow = 1)

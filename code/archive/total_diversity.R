library(ggplot2)
library(dplyr)
library(ape)
library(ggpubr)

#R0 = 1.05 outbreak ----------------------------

proportions = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)/100
total_branchlength = c()
proportion_seqd = c()
epidata1 = read.csv(paste0("output/simulation_output/simFullCases_perTime_1.05_1_2e-04_43.csv"))
mean_GI1 = mean(epidata1$transD-epidata1$infD)
est_total_diversity1 = nrow(epidata1)*0.0002*(mean_GI1/365)

for(proportion in proportions){ 
  if(file.exists(paste0("output/simulation_trees/simSubsampled_1.05_1_2e-04_43_",proportion,".fasta.treefile"))){
    
    mytree1 = read.tree(paste0("output/simulation_trees/simSubsampled_1.05_1_2e-04_43_",proportion,".fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree1$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree1$tip.label)/nrow(epidata1)))
    
  }
}

df_total_diversity1 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity1 = mutate_all(df_total_diversity1, function(x) as.numeric(as.character(x)))
#   
# p1 = ggplot(data = df_total_diversity1, aes(x = proportion_seqd, y = total_branchlength))+
#   geom_point()+
#   stat_function(fun = function(x) est_total_diversity1*sqrt(x), colour = "black")+
#   theme_bw()+
#   ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
#   ggtitle("R0=1.05 outbreak")

#star outbreak -------------------------
epidata2 = read.csv(paste0("output/star_outbreak/star_outbreak.csv"))
mean_GI2 = mean(epidata2$transD-epidata2$infD)
est_total_diversity2 = nrow(epidata2)*0.0002*(mean_GI2/365)

total_branchlength = c()
proportion_seqd = c()
proportions = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)/100

mytree2 = read.tree(paste0("output/star_outbreak/star_outbreak.fasta.treefile"))
total_branchlength = append(total_branchlength, sum(mytree2$edge.length))
proportion_seqd = append(proportion_seqd, (length(mytree2$tip.label)/nrow(epidata2)))

for(proportion in proportions){ 
  if(file.exists(paste0("output/star_outbreak/star_outbreak_1_",proportion*100,".fasta.treefile"))){
    
    mytree2 = read.tree(paste0("output/star_outbreak/star_outbreak_1_",proportion*100,".fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree2$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree2$tip.label)/nrow(epidata2)))
    
  }
}

df_total_diversity2 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity2 = mutate_all(df_total_diversity2, function(x) as.numeric(as.character(x)))

# p2 = ggplot(data = df_total_diversity2, aes(x = proportion_seqd, y = total_branchlength))+
#   geom_point()+
#   stat_function(fun = function(x) est_total_diversity2*sqrt(x), colour = "black")+
#   theme_bw()+
#   ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
#   ggtitle("Star outbreak")
                
#line outbreak -------------------------
epidata3 = read.csv(paste0("output/line_outbreak/line_outbreak.csv"))
mean_GI3 = mean(epidata3$transD-epidata3$infD)
est_total_diversity3 = nrow(epidata3)*0.0002*(mean_GI3/365)

total_branchlength = c()
proportion_seqd = c()
proportions = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)/100
mytree3 = read.tree(paste0("output/line_outbreak/line_outbreak.fasta.treefile"))
total_branchlength = append(total_branchlength, sum(mytree3$edge.length))
proportion_seqd = append(proportion_seqd, (length(mytree3$tip.label)/nrow(epidata3)))

for(proportion in proportions){ 
  if(file.exists(paste0("output/line_outbreak/line_outbreak_1_",proportion*100,".fasta.treefile"))){
    
    mytree3 = read.tree(paste0("output/line_outbreak/line_outbreak_1_",proportion*100,".fasta.treefile"))
    
    total_branchlength = append(total_branchlength, sum(mytree3$edge.length))
    proportion_seqd = append(proportion_seqd, (length(mytree3$tip.label)/nrow(epidata3)))
    
  }
}

df_total_diversity3 = data.frame(cbind(proportion_seqd, total_branchlength))
df_total_diversity3 = mutate_all(df_total_diversity3, function(x) as.numeric(as.character(x)))

# p3 = ggplot(data = df_total_diversity3, aes(x = proportion_seqd, y = total_branchlength))+
#   geom_point()+
#   stat_function(fun = function(x) est_total_diversity3*sqrt(x), colour = "black")+
#   theme_bw()+
#   ylab("Sum of branch lengths") + xlab("Proportion of cases sequenced")+
#   ggtitle("Line outbreak")
# 
# ggarrange(p1,p2,p3)

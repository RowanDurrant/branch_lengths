library(ggplot2)
library(dplyr)
library(ape)
library(ggpubr)
library(viridis)

  proportions = c(0.1, 0.2, 0.3, 0.4, 0.5,
                  0.6, 0.7, 0.8, 0.9)
  R0s = c(1.05,1.2,1.5,1.7,2,3,4,5,6)
  total_branchlength = c()
  proportion_seqd = c()
  outbreak_r0 = c()
  est_total = c()
  mean_branchlength = c()
  
for(R0 in R0s){
  mytree0 = as.character(read.FASTA(paste0("output/deterministic/deterministic_",R0,".fasta")))
  muts0 = c()
  for(a in 1:length(mytree0)){
    for(b in 1:length(mytree0[[1]])){
      if(mytree0[[a]][b] != "a"){
        muts0 = append(muts0, paste0(mytree0[[a]][b],b))
      }
    }
  }
  print(length(unique(muts0)))
  est_total_diversity1 = length(unique(muts0))
  
  for(proportion in proportions){ 
    if(file.exists(paste0("output/deterministic/",proportion,"_",R0,".fasta"))){
      
      mytree1 = as.character(read.FASTA(paste0("output/deterministic/",proportion,"_",R0,".fasta")))
      muts = c()
      for(i in 1:length(mytree1)){
        for(j in 1:length(mytree1[[1]])){
          if(mytree1[[i]][j] != "a"){
            muts = append(muts, paste0(mytree1[[i]][j],j))
          }
        }
      }
      print(length(unique(muts)))
      total_branchlength = append(total_branchlength, length(unique(muts)))
      mean_branchlength = append(mean_branchlength, (length(unique(muts))/(2*length(mytree1) - 2))/10000)
      proportion_seqd = append(proportion_seqd, proportion)
      outbreak_r0 = append(outbreak_r0, R0)
      est_total = append(est_total, est_total_diversity1)
      
    }
  }

  
}

df_total_diversity1 = data.frame(cbind(proportion_seqd, total_branchlength, 
                                       outbreak_r0, est_total, mean_branchlength))
df_total_diversity1 = mutate_all(df_total_diversity1, function(x) as.numeric(as.character(x)))
df_total_diversity1$mean_branchlength = df_total_diversity1$mean_branchlength
df_total_diversity1$prop_total = df_total_diversity1$total_branchlength/df_total_diversity1$est_total

p1 = ggplot(data = df_total_diversity1, 
            aes(x = proportion_seqd, y = prop_total, 
                color = as.factor(outbreak_r0), group = as.factor(outbreak_r0)))+
  stat_function(fun = function(x) sqrt(x), 
                colour = "grey", linetype = "dashed")+
  geom_point()+ geom_line()+

  scale_colour_viridis_d(name = "Outbreak R0") +
  theme_bw()+
  ylab("Tree length (proportion of total)") + xlab("Proportion of cases sequenced")+
  scale_y_continuous(breaks = proportions)+
  scale_x_continuous(breaks = proportions)

p2 = ggplot(data = df_total_diversity1, 
       aes(x = proportion_seqd, y = mean_branchlength, 
           color = as.factor(outbreak_r0), group = as.factor(outbreak_r0)))+
  stat_function(fun = function(x) (1/10000)/(2*sqrt(x)), 
                colour = "grey", linetype = "dashed")+
  geom_point()+ geom_line()+
  theme_bw()+
  scale_colour_viridis_d(name = "Outbreak R0")+
  ylab("Mean branch length") + xlab("Proportion of cases sequenced")+
  scale_x_continuous(breaks = proportions)+
  scale_y_continuous(breaks = c(0.00004,0.00006,0.00008,0.0001,
                     0.00012,0.00014,0.00016,0.00018))

ggarrange(p1, p2, labels = c("A", "B"), 
          common.legend = T, legend = "bottom")


###Trying the proportion of cases with no descendants thing
###But by trying to figure that out from R0 (unsuccessful)
ggplot(data = df_total_diversity1, 
       aes(x = proportion_seqd, y = prop_total, 
           color = as.factor(outbreak_r0), group = as.factor(outbreak_r0)))+
  stat_function(fun = function(x) (x)^((2^0 * exp(-2)) / factorial(0)), 
                colour = "grey", linetype = "dashed")+
  geom_point()+ geom_line()+
  
  scale_colour_viridis_d(name = "Outbreak R0") +
  theme_bw()+
  ylab("Tree length (proportion of total)") + xlab("Proportion of cases sequenced")+
  scale_y_continuous(breaks = proportions)+
  scale_x_continuous(breaks = proportions)

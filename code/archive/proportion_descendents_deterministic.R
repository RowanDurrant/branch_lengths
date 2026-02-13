#this script plots mean branch length against proportion of cases sequenced
library(ggplot2)
library(viridis)
library(ape)
library(dplyr)
library(ggpubr)

proportions = c(0.1, 0.2, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)
R0s = c(1.05, 1.5, 2, 3, 4)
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

df_1.05 = read.csv("output/deterministic/deterministic_1.05.csv")
length(unique(df_1.05$parentID))/length(unique(df_1.05$caseID))
#0.611829
df_1.5 = read.csv("output/deterministic/deterministic_1.5.csv")
length(unique(df_1.5$parentID))/length(unique(df_1.5$caseID))
#0.5167257
df_2 = read.csv("output/deterministic/deterministic_2.csv")
length(unique(df_2$parentID))/length(unique(df_2$caseID))
#0.4312341
df_3 = read.csv("output/deterministic/deterministic_3.csv")
length(unique(df_3$parentID))/length(unique(df_3$caseID))
#0.3173189
df_4 = read.csv("output/deterministic/deterministic_4.csv")
length(unique(df_4$parentID))/length(unique(df_4$caseID))
#0.2470588

ggplot(data = df_total_diversity1, 
       aes(x = proportion_seqd, y = prop_total, 
           color = as.factor(outbreak_r0), group = as.factor(outbreak_r0)))+
  stat_function(fun = function(x) x^(1-0.611829), 
                colour = "#D81B60", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.5167257), 
                colour = "#1E88E5", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.4312341), 
                colour = "#FFC107", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.3173189), 
                colour = "#004D40", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.2470588), 
                colour = "grey", linetype = "dashed")+
  geom_point()+ #geom_line()+
  scale_colour_manual(name = "Outbreak R0",
                      values = c("#D81B60", "#1E88E5",
                                  "#FFC107", "#004D40", "grey")) +
  theme_bw()+
  ylab("Tree length (proportion of total)") + xlab("Proportion of cases sequenced")+
  scale_y_continuous(breaks = proportions)+
  scale_x_continuous(breaks = proportions)


ggplot(data = df_total_diversity1, 
       aes(x = proportion_seqd, y = mean_branchlength, 
           color = as.factor(outbreak_r0), group = as.factor(outbreak_r0)))+
  stat_function(fun = function(x) (1/10000)/(2*(x^0.611829)), 
                colour = "#D81B60", linetype = "dashed")+
  stat_function(fun = function(x) (1/10000)/(2*(x^0.5167257)), 
                colour = "#1E88E5", linetype = "dashed")+
  stat_function(fun = function(x) (1/10000)/(2*(x^0.4312341)), 
                colour = "#FFC107", linetype = "dashed")+
  stat_function(fun = function(x) (1/10000)/(2*(x^0.3173189)), 
                colour = "#004D40", linetype = "dashed")+
  stat_function(fun = function(x) (1/10000)/(2*(x^0.2470588)), 
                colour = "grey", linetype = "dashed")+
  geom_point()+ #geom_line()+
  theme_bw()+
  scale_colour_manual(name = "Outbreak R0",
                      values = c("#D81B60", "#1E88E5",
                                 "#FFC107", "#004D40", "grey")) +
  ylab("Mean branch length") + xlab("Proportion of cases sequenced")+
  scale_x_continuous(breaks = proportions)+
  scale_y_continuous(breaks = c(0.00004,0.00006,0.00008,0.0001,
                                0.00012,0.00014,0.00016,0.00018))

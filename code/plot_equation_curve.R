#this script plots mean branch length against proportion of cases sequenced
library(ggplot2)
library(viridis)
library(ape)
set.seed(745)

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#which simulated outbreaks to use
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2*10^-3, 2*10^-4) #subs/site/year
R0s = c(1.05, 1.7)

#set up vectors for df
mean_branchlength = c()
prop_treelength = c()
proportion_seqd = c()
outbreak_size = c()
outbreak_R0 = c()
outbreak_subrate = c()

for(k in seeds){
  for(r in R0s){
    for(g in branches){
      for(perTimeRate in perTimeRates){
        if(file.exists(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))){
          
          epidata = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          total_treelength = sum(perTimeRate* ((epidata$transD - epidata$infD)/365))
          
          for(proportion in proportions){ 
            if(file.exists(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))){
              
              mytree = read.tree(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))
              
              mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
              prop_treelength = append(prop_treelength, (sum(mytree$edge.length))/total_treelength)
              proportion_seqd = append(proportion_seqd, (length(mytree$tip.label)/nrow(epidata)))
              outbreak_size = append(outbreak_size, nrow(epidata))
              outbreak_subrate = append(outbreak_subrate, perTimeRate)
              outbreak_R0 = append(outbreak_R0, r)
              
              }
            }
          }
        }
      }
    }
}

library(dplyr)
df_curve = data.frame(cbind(proportion_seqd, mean_branchlength, prop_treelength, 
                      outbreak_size, outbreak_subrate, outbreak_R0))
df_curve = mutate_all(df_curve, function(x) as.numeric(as.character(x)))
df_curve = df_curve[df_curve$outbreak_size > 500,]

library(ggplot2)
library(ggpubr)

df_curve$subrate_label = NA
df_curve$R0_label = NA

df_curve$subrate_label[df_curve$outbreak_subrate == 0.002] = "0.002 subs/site/yr"
df_curve$R0_label[df_curve$outbreak_R0 == 1.05] = "R0 = 1.05"
df_curve$subrate_label[df_curve$outbreak_subrate == 2e-04] = "0.0002 subs/site/yr"
df_curve$R0_label[df_curve$outbreak_R0 == 1.7] = "R0 = 1.7"

ggplot(data = df_curve, 
          aes(x = proportion_seqd, y = prop_treelength, colour = outbreak_size))+
  stat_function(fun = function(x) (sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  geom_point(alpha = 0.9) + 
  ylab("Tree length (proportion of fully observed)") + xlab("Proportion of cases sequenced") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  facet_grid(R0_label ~ subrate_label)

accuracy = read.csv("output/accuracy.csv")
accuracy$subrate_label[accuracy$outbreak_subrate == 0.002] = "0.002 subs/site/yr"
accuracy$R0_label[accuracy$outbreak_R0 == 1.05] = "R0 = 1.05"
accuracy$subrate_label[accuracy$outbreak_subrate == 2e-04] = "0.0002 subs/site/yr"
accuracy$R0_label[accuracy$outbreak_R0 == 1.7] = "R0 = 1.7"

accuracy$tree_length = accuracy$mean_branch_length * (2*accuracy$no_seqs - 2)
accuracy$full_tree_length = accuracy$trueSize_all * (accuracy$outbreak_subrate * (28/365))
accuracy$prop_treelength = accuracy$tree_length/accuracy$full_tree_length

ggplot(data = accuracy, 
       aes(x = proportion_seqd_all, y = prop_treelength, colour = trueSize_all))+
  stat_function(fun = function(x) (sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  geom_point(alpha = 0.9) + 
  ylab("Tree length (proportion of fully observed)") + xlab("Proportion of cases sequenced") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  facet_grid(R0_label ~ subrate_label)

ggplot(data = accuracy, 
       aes(x = proportion_seqd_all, y = mean_branch_length, colour = trueSize_all))+
  # stat_function(fun = function(x) (sqrt(x)), 
  #               colour = "black", linetype = "dashed")+ 
  geom_point(alpha = 0.9) + 
  ylab("Mean branch length") + xlab("Proportion of cases sequenced") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  facet_wrap(R0_label ~ subrate_label, scales = "free")

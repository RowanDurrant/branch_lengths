#this script plots mean branch length against proportion of cases sequenced
library(dplyr)
library(ggplot2)
library(ggpubr)
library(viridis)
library(ape)
set.seed(745)

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#which simulated outbreaks to use
seeds = 1:500

#variables
perTimeRates = c(2*10^-3, 2*10^-4) #subs/site/year
R0s = c(1.05, 1.7)
dispersion = 1.33

#set up vectors for df
mean_branchlength = c()
prop_treelength = c()
proportion_seqd = c()
outbreak_size = c()
outbreak_R0 = c()
outbreak_subrate = c()

  for(r in R0s){
    for(g in seeds){
      for(perTimeRate in perTimeRates){
        if(file.exists(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".fasta.treefile"))){
          
          full_tree = read.tree(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".fasta.treefile"))
          total_treelength = sum(full_tree$edge.length)
          
          for(proportion in proportions){ 
              
            subsample = sample(full_tree$tip.label, round(proportion*length(full_tree$tip.label)))
            mytree = keep.tip(full_tree, subsample)
            
              mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
              prop_treelength = append(prop_treelength, (sum(mytree$edge.length))/total_treelength)
              proportion_seqd = append(proportion_seqd, (length(mytree$tip.label)/length(full_tree$tip.label)))
              outbreak_size = append(outbreak_size, length(full_tree$tip.label))
              outbreak_subrate = append(outbreak_subrate, perTimeRate)
              outbreak_R0 = append(outbreak_R0, r)
              
          }
        }
      }
    }
  }
  
df_curve = data.frame(cbind(proportion_seqd, mean_branchlength, prop_treelength, 
                            outbreak_size, outbreak_subrate, outbreak_R0))
df_curve = mutate_all(df_curve, function(x) as.numeric(as.character(x)))
df_curve = df_curve[df_curve$outbreak_size > 500,]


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
  geom_point(alpha = 0.7, size = 2, stroke = 0) + 
  ylab("Tree length (proportion of fully observed)") + xlab("Proportion of cases sequenced") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(750,1500, 3000, 6000, 12000)) +
  theme_bw()+
  facet_grid(R0_label ~ subrate_label)

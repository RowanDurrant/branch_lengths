library(ape)
library(ggplot2)
library(ggtree)
library(dplyr)
library(ggpubr)

percents = c(0.01, 0.02, 0.05, 0.07, 0.1,
             0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
             0.6, 0.7, 0.8, 0.9)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

epidata = read.csv("output/simulation_output/simFullCases_perTime_1.05_1_2e-04_43.csv")

subrate = 0.0002*(mean(epidata$transD-epidata$infD)/365)

for(k in reps){
  for(j in percents){
    if(file.exists(paste0("output/simulation_trees/simSubsampled_1.05_1_2e-04_43_",j,".fasta.treefile"))){
      
      mytree = read.tree(paste0("output/simulation_trees/simSubsampled_1.05_1_2e-04_43_",j,".fasta.treefile"))
      mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
      sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
      proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
      outbreak_size = append(outbreak_size, nrow(epidata))
      outbreak_length = append(outbreak_length, max(epidata$transD))
      
      
    }
    
  }
  
  
}

df8 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df8 = mutate_all(df8, function(x) as.numeric(as.character(x)))

p9 = ggplot(data = df8, aes(x = proportion, 
                            y = mean_branchlength,
                            colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("proportion cases sequenced") +
  theme_bw()+
  stat_function(fun = function(x) (subrate)/(2*sqrt(x)), colour = "black")+
  theme(legend.position = "none")+
  scale_y_log10()

mytree = read.tree("output/simulation_trees/simSubsampled_1.05_1_2e-04_43_0.1.fasta.treefile")
p10 = ggtree(mytree) +
  theme_tree2() + xlab(" ")+
  geom_tippoint(color = "black", size = 1)

ggarrange(p9,p10)

library(ape)
library(ggplot2)
library(ggtree)
library(dplyr)
library(ggpubr)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

  epidata = read.csv("output/line_outbreak/line_outbreak.csv")

  subrate = 0.0002*(mean(epidata$transD-epidata$infD)/365)
  
  for(k in reps){
    if(file.exists("output/line_outbreak/line_outbreak.fasta.treefile")){
      
      mytree = read.tree("output/line_outbreak/line_outbreak.fasta.treefile")
      mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
      sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
      proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
      outbreak_size = append(outbreak_size, nrow(epidata))
      outbreak_length = append(outbreak_length, max(epidata$transD))
      
      
    }
    for(j in percents){
      if(file.exists(paste0("output/line_outbreak/line_outbreak_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("output/line_outbreak/line_outbreak_",k,"_",j,".fasta.treefile"))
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

# p9 = ggplot(data = df8, aes(x = proportion, 
#                             y = mean_branchlength,
#                             colour = outbreak_size))+
#   geom_point(alpha = 0.8) + 
#   scale_colour_viridis_c()+
#   ggtitle("Line outbreak")+
#   ylab("Mean branch length") + xlab("proportion cases sequenced") +
#   theme_bw()+
#   stat_function(fun = function(x) (subrate)/(2*sqrt(x)), colour = "black")+
#   theme(legend.position = "none")+
#   scale_y_log10()
# 
# mytree = read.tree("output/line_outbreak/line_outbreak_1_10.fasta.treefile")
# p10 = ggtree(mytree) +
#   ggtitle("")+
#   theme_tree2() + xlab(" ")+
#   geom_tippoint(color = "black", size = 1)
# 
# ggarrange(p9,p10)

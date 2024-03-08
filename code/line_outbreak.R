percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

  epidata = read.csv("line_outbreak/line_outbreak.csv")

  subrate = 00.0002*(27/365)
  
  for(k in reps){
    if(file.exists("line_outbreak/line_outbreak.fasta.treefile")){
      
      mytree = read.tree("line_outbreak/line_outbreak.fasta.treefile")
      mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
      sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
      proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
      outbreak_size = append(outbreak_size, nrow(epidata))
      outbreak_length = append(outbreak_length, max(epidata$transD))
      
      
    }
    for(j in percents){
      if(file.exists(paste0("line_outbreak/line_outbreak_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("line_outbreak/line_outbreak_",k,"_",j,".fasta.treefile"))
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
library(dplyr)
df8 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df8 = mutate_all(df8, function(x) as.numeric(as.character(x)))

library(ggplot2)
p8 = ggplot(data = df8, aes(x = proportion, 
                            y = mean_branchlength,
                            colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("proportion cases sequenced") +
  ggtitle("line outbreak")+
  stat_function(fun = function(x) (subrate)/(2*sqrt(x)), colour = "black")+
  theme(legend.position = "none")+
  scale_y_log10()

p8

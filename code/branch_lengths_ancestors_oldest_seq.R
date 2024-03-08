library(ape)
library(ggplot2)
library(viridisLite)
require(stats)

##usual params- 2x10^-4 subs/site/yr mutation rate, 11923 bases seq length----------

seeds = c(1, 2, 3)
branches = c(43, 12, 34)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1:5
proportion = c()
outbreak_size = c()
outbreak_id = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_",seeds[g],"_2e-04_",branches[g],".csv"))
  
 mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees/simFullCases_",seeds[g],"_2e-04_",branches[g],".fasta.treefile"))

 mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
 sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))

  proportion = append(proportion, 1)
  outbreak_size = append(outbreak_size, nrow(epidata))
  outbreak_id = append(outbreak_id, paste0(seeds[g],"_",branches[g],"_100"))
  outbreak_length = append(outbreak_length, max(epidata$transD))
  
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees/sequences_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees/sequences_",k,"_",j,".fasta.treefile"))
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_id = append(outbreak_id, paste0(seeds[g],"_",branches[g],"_",k))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
 
    }
    
    
  }
  
}

library(dplyr)
df = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df = mutate_all(df, function(x) as.numeric(as.character(x)))

p1 = ggplot(data = df, aes(x = proportion, 
                      y = mean_branchlength,
                      colour = outbreak_size))+
  geom_point(alpha = 0.5) + 
  scale_colour_viridis_c(name = "outbreak size")+
  ylab("Mean branch length") + xlab("proportion cases sequenced") +
  ggtitle("2x10^-4 subs/site/yr, full genome,\nfull outbreak, R0 = 1.05")+
  stat_function(fun = function(x) (0.0002*(27/365))/(2*sqrt(x)), colour = "black")
p1

##slower mutation rate - 1x10^04 subs/site/yr----------------------

seeds = c(1)
branches = c(43)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_",seeds[g],"_1e-04_",branches[g],".csv"))
  
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_slow/sequences_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_slow/sequences_",k,"_",j,".fasta.treefile"))
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
}

df2 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df2 = mutate_all(df2, function(x) as.numeric(as.character(x)))

p2 = ggplot(data = df2, aes(x = proportion, 
                      y = mean_branchlength,
                      colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("% cases sequenced") +
  ggtitle("1x10^-4 subs/site/yr, full genome,\nfull outbreak")+
  stat_function(fun = function(x) (0.0905)/(2*sqrt(x)*11923), colour = "black")

##shorter sequence length - 1353 bases (N gene length) -------------------------------------

seeds = c(1)
branches = c(43)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1:5
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_short_",seeds[g],"_2e-04_",branches[g],".csv"))
  
   mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_short/simFullCases_short_",seeds[g],"_2e-04_",branches[g],".fasta.treefile"))

   mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
   sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))

   proportion = append(proportion, 1)
   outbreak_size = append(outbreak_size, nrow(epidata))
   outbreak_length = append(outbreak_length, max(epidata$transD))

  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_short/sequences_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_short/sequences_",k,"_",j,".fasta.treefile"))
        
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_id = append(outbreak_id, paste0(seeds[g],"_",branches[g],"_",k))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
}

df3 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df3 = mutate_all(df3, function(x) as.numeric(as.character(x)))

p3 = ggplot(data = df3, aes(x = proportion, 
                      y = mean_branchlength,
                      colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("% cases sequenced") +
  ggtitle("2x10^-4 subs/site/yr, N gene only,\nfull outbreak")+
  stat_function(fun = function(x) (0.181)/(2*sqrt(x)*11923), colour = "black")
                

###sequencing temporal bias -------------------------------------------

seeds = c(1)
branches = c(43)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1:5
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_",seeds[g],"_2e-04_",branches[g],".csv"))
  
  mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees/simFullCases_",seeds[g],"_2e-04_",branches[g],".fasta.treefile"))
  
  mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
  sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
  
  proportion = append(proportion, 1)
  outbreak_size = append(outbreak_size, nrow(epidata))
  outbreak_length = append(outbreak_length, max(epidata$transD))
  
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_finalyear/sequences_",k,"_",j,"_finalyear.fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_finalyear/sequences_",k,"_",j,"_finalyear.fasta.treefile"))
        
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_id = append(outbreak_id, paste0(seeds[g],"_",branches[g],"_",k))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
}

df4 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df4 = mutate_all(df4, function(x) as.numeric(as.character(x)))

p4 = ggplot(data = df4, aes(x = proportion, 
                       y= mean_branchlength,
                       colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  #scale_y_log10() +
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("% cases sequenced") +
  ggtitle("2x10^-4 subs/site/yr, full genome,\nfinal year only")+
  stat_function(fun = function(x) (0.181)/(2*sqrt(x)*11923), colour = "black")

library(ggpubr)
ggarrange(p1,p2,p3,p4, common.legend = T,
          legend = "right")

###R0 of 1.7 -------------------------------------------

seeds = c(1)
branches = c(10)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"_highR0/simFullCases_perTime_",seeds[g],"_2e-04_",branches[g],".csv"))
  
  mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"_highR0/trees/simFullCases_",seeds[g],"_2e-04_",branches[g],".fasta.treefile"))

  mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
  sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))

  proportion = append(proportion, 1)
  outbreak_size = append(outbreak_size, nrow(epidata))
  outbreak_length = append(outbreak_length, max(epidata$transD))
  
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"_highR0/trees/sequences_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"_highR0/trees/sequences_",k,"_",j,".fasta.treefile"))
        
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_id = append(outbreak_id, paste0(seeds[g],"_",branches[g],"_",k))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
}

df5 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df5 = mutate_all(df5, function(x) as.numeric(as.character(x)))

p5 = ggplot(data = df5, aes(x = proportion, 
                            y= mean_branchlength,
                            colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  #scale_y_log10() +
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("% cases sequenced") +
  ggtitle("2x10^-4 subs/site/yr, full genome,\nR0 = 1.7")+
  stat_function(fun = function(x) (0.181)/(2*sqrt(x)*11923), colour = "black")+
  theme(legend.position = "none")
p5

###Site-specific rates -------------------------------------------

seeds = c(1)
branches = c(43)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_site_",seeds[g],"_2e-04_",branches[g],".csv"))
  
  mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_sites/simFullCases_site_",seeds[g],"_2e-04_",branches[g],".fasta.treefile"))

  mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
  sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))

  proportion = append(proportion, 1)
  outbreak_size = append(outbreak_size, nrow(epidata))
  outbreak_length = append(outbreak_length, max(epidata$transD))
  
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_sites/sequences_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_sites/sequences_",k,"_",j,".fasta.treefile"))
        
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_id = append(outbreak_id, paste0(seeds[g],"_",branches[g],"_",k))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
}

df6 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df6 = mutate_all(df6, function(x) as.numeric(as.character(x)))

p6 = ggplot(data = df6, aes(x = proportion, 
                            y= mean_branchlength,
                            colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  #scale_y_log10() +
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("% cases sequenced") +
  ggtitle("2x10^-4 subs/site/yr, full genome, site-specific rates")+
  stat_function(fun = function(x) (0.181)/(2*sqrt(x)*11923), colour = "black")+
  theme(legend.position = "none")
p6

##faster mutation rate - 0.002 subs/site/yr----------------------

seeds = c(1)
branches = c(43)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1
proportion = c()
outbreak_size = c()
outbreak_length = c()
mean_branchlength = c()
sd_branchlength = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_",seeds[g],"_0.002_",branches[g],".csv"))
  
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_fast/sequences_",k,"_",j,".fasta.treefile"))){
        
        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees_fast/sequences_",k,"_",j,".fasta.treefile"))
        mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
        sd_branchlength = append(sd_branchlength, sd(mytree$edge.length))
        proportion = append(proportion, (length(mytree$tip.label)/nrow(epidata)))
        outbreak_size = append(outbreak_size, nrow(epidata))
        outbreak_length = append(outbreak_length, max(epidata$transD))
        
        
      }
      
    }
    
    
  }
  
}

df7 = data.frame(cbind(proportion, mean_branchlength, sd_branchlength, outbreak_size, outbreak_length))
df7 = mutate_all(df7, function(x) as.numeric(as.character(x)))

p7 = ggplot(data = df7, aes(x = proportion, 
                            y = mean_branchlength,
                            colour = outbreak_size))+
  geom_point(alpha = 0.8) + 
  scale_colour_viridis_c()+
  ylab("Mean branch length") + xlab("% cases sequenced") +
  ggtitle("0.002 subs/site/yr, full genome,\nfull outbreak")+
  stat_function(fun = function(x) (1.81)/(2*sqrt(x)*11923), colour = "black")
p7

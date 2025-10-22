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
perTimeRates = c(2*10^-3, 2*10^-4, 2*10^-6) #subs/site/year
R0s = c(1.05, 1.7)

#set up vectors for df
mean_branchlength = c()
var_branchlength = c()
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
          
          for(proportion in proportions){ 
            if(file.exists(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))){
              
              mytree = read.tree(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))
              
              mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
              var_branchlength = append(var_branchlength, var(mytree$edge.length))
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
df_curve = data.frame(cbind(proportion_seqd, mean_branchlength, 
                      outbreak_size, outbreak_subrate, outbreak_R0))
df_curve = mutate_all(df_curve, function(x) as.numeric(as.character(x)))
df_curve = df_curve[df_curve$outbreak_size > 500,]

library(ggplot2)
library(ggpubr)

p1=ggplot(data = df_curve[df_curve$outbreak_subrate == 2e-04 & df_curve$outbreak_R0 == 1.05,], 
          aes(x = proportion_seqd, y = mean_branchlength, colour = outbreak_size))+
  geom_point(alpha = 0.9) + 
  ylab("") + xlab("") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  scale_y_log10()+
  ggtitle(expression(paste(2%*%10^-4," subs/site/yr, ",R[0]," = 1.05")))+
  stat_function(fun = function(x) (2e-04*(26.8/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  theme(legend.key.width=unit(2,"cm"),
        axis.title.y=element_blank())

p2=ggplot(data = df_curve[df_curve$outbreak_subrate == 0.002 & df_curve$outbreak_R0 == 1.05,], 
          aes(x = proportion_seqd, y = mean_branchlength, colour = outbreak_size))+
  geom_point(alpha = 0.9) + 
  ylab("Mean branch length") + xlab("") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  scale_y_log10()+
  ggtitle(expression(paste(2%*%10^-3," subs/site/yr, ",R[0]," = 1.05")))+
  stat_function(fun = function(x) (0.002*(26.8/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  theme(legend.key.width=unit(2,"cm"))

p3=ggplot(data = df_curve[df_curve$outbreak_subrate == 2e-06 & df_curve$outbreak_R0 == 1.05,], 
          aes(x = proportion_seqd, y = mean_branchlength, colour = outbreak_size))+
  geom_point(alpha = 0.9) + 
  ylab("") + xlab("") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  scale_y_log10()+
  ggtitle(expression(paste(2%*%10^-6," subs/site/yr, ",R[0]," = 1.05")))+
  stat_function(fun = function(x) (2e-06*(26.8/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  theme(legend.key.width=unit(2,"cm"),
        axis.title.y=element_blank())

p4=ggplot(data = df_curve[df_curve$outbreak_subrate == 2e-04 & df_curve$outbreak_R0 == 1.7,], 
          aes(x = proportion_seqd, y = mean_branchlength, colour = outbreak_size))+
  geom_point(alpha = 0.9) + 
  ylab("") + xlab("Proportion of cases sequenced") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  scale_y_log10()+
  ggtitle(expression(paste(2%*%10^-4," subs/site/yr, ",R[0]," = 1.7")))+
  stat_function(fun = function(x) (2e-04*(26.8/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  theme(legend.key.width=unit(2,"cm"),
        axis.title.y=element_blank())

p5=ggplot(data = df_curve[df_curve$outbreak_subrate == 0.002 & df_curve$outbreak_R0 == 1.7,], 
          aes(x = proportion_seqd, y = mean_branchlength, colour = outbreak_size))+
  geom_point(alpha = 0.9) + 
  ylab("Mean branch length") + xlab("") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  scale_y_log10()+
  ggtitle(expression(paste(2%*%10^-3," subs/site/yr, ",R[0]," = 1.7")))+
  stat_function(fun = function(x) (0.002*(26.8/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  theme(legend.key.width=unit(2,"cm"))

p6=ggplot(data = df_curve[df_curve$outbreak_subrate == 2e-06 & df_curve$outbreak_R0 == 1.7,], 
          aes(x = proportion_seqd, y = mean_branchlength, colour = outbreak_size))+
  geom_point(alpha = 0.9) + 
  ylab("") + xlab("") +
  labs(colour = "Outbreak size")+
  scale_color_viridis_c(trans = "log10", breaks = c(1500, 3000, 6000, 12000)) +
  theme_bw()+
  scale_y_log10()+
  ggtitle(expression(paste(2%*%10^-6," subs/site/yr, ",R[0]," = 1.7")))+
  stat_function(fun = function(x) (2e-06*(26.8/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  theme(legend.key.width=unit(2,"cm"),
        axis.title.y=element_blank())

ggarrange(p2,p1,p3,p5,p4,p6,nrow = 2, ncol = 3, common.legend = T,
          legend = "bottom")

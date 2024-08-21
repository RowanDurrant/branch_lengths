#this script plots mean branch length against proportion of cases sequenced
library(ggplot2)
library(viridis)
library(ape)
library(dplyr)
library(ggpubr)

prop_seq_descendent = c()
prop_int_ext = c()
proportion_seqd = c()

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
df_6 = read.csv("output/deterministic/deterministic_6.csv")
length(unique(df_6$parentID))/length(unique(df_6$caseID))
#0.1660043
df_8 = read.csv("output/deterministic/deterministic_8.csv")
length(unique(df_8$parentID))/length(unique(df_8$caseID))
#0.1246466

ggplot(data = df_total_diversity1, 
       aes(x = proportion_seqd, y = prop_total, 
           color = as.factor(outbreak_r0), group = as.factor(outbreak_r0)))+
  stat_function(fun = function(x) x^(1-0.611829), 
                colour = "red", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.5167257), 
                colour = "orange", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.4312341), 
                colour = "yellow", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.3173189), 
                colour = "green", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.2470588), 
                colour = "turquoise", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.1660043), 
                colour = "darkblue", linetype = "dashed")+
  stat_function(fun = function(x) x^(1-0.1246466), 
                colour = "purple", linetype = "dashed")+
  geom_point()+ 
  scale_colour_manual(name = "Outbreak R0",
                      values = c("red", "orange", "yellow",
                                  "green", "turquoise", "darkblue",
                                  "purple")) +
  theme_bw()+
  ylab("Tree length (proportion of total)") + xlab("Proportion of cases sequenced")+
  scale_y_continuous(breaks = proportions, trans = "log")+
  scale_x_continuous(breaks = proportions, trans = "log")

plot(c(0.611829, 0.5167257, 0.4312341, 0.3173189, 0.2470588,
       0.1660043, 0.1246466) ~
       c(1.05,1.5,2,3,4,6,8))

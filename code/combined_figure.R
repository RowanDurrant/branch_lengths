library(ggplot2)
source("code/star_outbreak.R")
source("code/line_outbreak.R")
source("code/normal_outbreak.R")

df7$model = "star"
df8$model = "line"
df9$model = "rabies"

line_star_normal_df = rbind(df7,df8,df9)
p1 = ggplot(data = line_star_normal_df, aes(x = proportion, 
                                       y = mean_branchlength,
                                       colour = model))+
  geom_point(size = 2,alpha=0.8) + 
  geom_line(alpha=0.8)+
  scale_colour_manual(values = c("#55c667ff", "#1f968bff", "#482677ff"))+
  ylab("Mean branch length") + xlab("Proportion cases sequenced") +
  theme_bw()+
  stat_function(fun = function(x) (subrate)/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+
  scale_y_log10()

source("code/total_diversity.R")

df_total_diversity1$model = "rabies"
df_total_diversity2$model = "star"
df_total_diversity3$model = "line"

df_total_diversity1$proportion_tree = df_total_diversity1$total_branchlength/est_total_diversity1
df_total_diversity2$proportion_tree = df_total_diversity2$total_branchlength/max(df_total_diversity2$total_branchlength)
df_total_diversity3$proportion_tree = df_total_diversity3$total_branchlength/max(df_total_diversity3$total_branchlength)

diversity_df = rbind(df_total_diversity1, df_total_diversity2, df_total_diversity3)

p2 = ggplot(data = diversity_df, aes(x = proportion_seqd, 
                                       y = proportion_tree,
                                       colour = model))+
  geom_point(size = 2, alpha=0.8) + 
  geom_line(alpha=0.8)+
  scale_colour_manual(values = c("#55c667ff", "#1f968bff", "#482677ff"))+
  ylab("Tree length (proportion of total)") + xlab("Proportion cases sequenced") +
  theme_bw()+
  stat_function(fun = function(x) (sqrt(x)), 
                colour = "black", linetype = "dashed")

mytree1 = read.tree("output/simulation_trees/simSubsampled_1.05_1_2e-04_43_0.1.fasta.treefile")
mytree2 = read.tree("output/star_outbreak/star_outbreak_1_10.fasta.treefile")
mytree3 = read.tree("output/line_outbreak/line_outbreak_1_10.fasta.treefile")

p3 = ggtree(mytree1) +
  ggtitle("")+
  theme_tree2() + xlab(" ")+ ylim(0,620)+
  geom_tippoint(color = "#1f968bff", size = 1)
p4 = ggtree(mytree2) +
  ggtitle("")+
  theme_tree2() + xlab(" ")+ ylim(0,100)+
  geom_tippoint(color = "#482677ff", size = 1)
p5 = ggtree(mytree3) +
  ggtitle("")+
  theme_tree2() + xlab(" ")+ ylim(0,100)+
  geom_tippoint(color = "#55c667ff", size = 1)

ggarrange(ggarrange(p1,p2, labels = c("A", "B"), common.legend = T), 
          ggarrange(p5,p3,p4, nrow = 1, labels = c("C", "D", "E")), nrow = 2)

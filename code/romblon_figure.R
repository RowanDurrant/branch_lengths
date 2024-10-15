#Phylogenetic tree
library(ggtree)
library(treeio)
library(ggplot2)
library(castor)
library(ggpubr)
library(scales)

cluster1_names = c("4B-22-42", "4B-22-41", "4B-23-07", "4B-23-06", 
                   "4B-23-12", "4B-23-02", "Z-22-103", "4B-22-39", 
                   "4B-22-37", "4B-22-44", "4B-23-13", "4B-23-15",
                   "4B-22-45", "4B-23-01")

romblon.tree = read.tree("romblon_data/romblonSeq_24_example.fasta.treefile")
romblon_cases = read.csv("../outbreak_romblon_PHL/data/clean/dat_outbreak_all.csv")
romblon_cases = romblon_cases[is.na(romblon_cases$samples_sequenced_seq_id) == F,]
cluster1_sub = get_subtree_with_tips(romblon.tree,
                                     cluster1_names)
for(i in 1:length(cluster1_sub$subtree$tip.label)){
  cluster1_sub$subtree$tip.label[i] = 
    print(romblon_cases$case_no[romblon_cases$samples_sequenced_seq_id == 
                            cluster1_sub$subtree$tip.label[i]])
  
}


p = ggtree(cluster1_sub$subtree) +
  theme_tree2()+  
  geom_tippoint(colour = "#ffcf20FF")+
  geom_tiplab() + 
  scale_x_continuous(labels = label_comma(),
                     limits = c(0, 0.0003))
  
p

condition = c("Cluster 1:\nsequenced", "Cluster 1:\nestimated",
              "Total outbreak:\nsequenced", "Total outbreak:\nestimated",
              "Total outbreak:\ndetected")
value = c(14, 95, 24, 163, 45)
ci_high = c(NA, 120, NA, 206, NA)
ci_low = c(NA, 71, NA, 122, NA)

df = as.data.frame(cbind(condition, value, ci_high, ci_low))
df$condition = factor(df$condition, c("Cluster 1:\nsequenced", "Cluster 1:\nestimated",
                                      "Total outbreak:\nsequenced", "Total outbreak:\nestimated",
                                      "Total outbreak:\ndetected"))

p1 = ggplot(data = df, aes(x = condition, y = as.numeric(value),
                           fill = condition)) +
  geom_col()+ 
  scale_fill_manual(values = c("#ffcf20FF", "#219aa0FF",
                               "#ffcf20FF", "#219aa0FF",
                               "#73D055FF"),
                     labels = c("Cluster 1:\nsequenced", "Cluster 1:\nestimated",
                                "Total outbreak:\nsequenced", "Total outbreak:\nestimated",
                                "Total outbreak:\ndetected"))  +
  geom_errorbar(data = df, aes(x=condition, ymin = as.numeric(ci_low),
                                ymax = as.numeric(ci_high)),
                width = 0.2) +
  theme_classic() + ylab("No. cases") +
  theme(legend.position = "none", axis.title.x=element_blank())

ggarrange(p, p1, labels = c("A", "B"))

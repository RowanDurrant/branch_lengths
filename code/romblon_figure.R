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
cluster1_sub = get_subtree_with_tips(romblon.tree,
                                     cluster1_names)

p = ggtree(cluster1_sub$subtree) +
  theme_tree2()+  
  geom_tippoint(colour = "#ffcf20FF")+
  geom_tiplab() + 
  scale_x_continuous(labels = label_comma(),
                     limits = c(0, 0.0003))
  
p

group = c("Cluster 1", "Cluster 1", "Full outbreak", "Full outbreak", "Full outbreak")
condition = c("Sequenced", "Estimated",
              "Sequenced", "Detected", "Estimated")
value = c(14, 61, 24, 29, 105)
ci_high = c(NA, 136, NA, NA, 233)
ci_low = c(NA, 28, NA, NA, 48)

df = as.data.frame(cbind(group, condition, value, ci_high, ci_low))
df$condition = factor(df$condition, levels = c("Sequenced", "Detected", "Estimated"))

p1 = ggplot(data = df, aes(x = group, y = as.numeric(value),
                           fill = condition)) +
  scale_fill_discrete(palette = c("#ffcf20FF", "#73D055FF", "#219aa0FF"),
                      name = "")+
  geom_bar(position = position_dodge(preserve = "single"), 
           stat = "identity")+ 
  geom_errorbar(aes(ymin = as.numeric(ci_low),
                ymax = as.numeric(ci_high)),
                position = position_dodge(preserve = "single")) +
  theme_classic() + ylab("No. cases")+ 
  theme(axis.title.x=element_blank(),
        legend.position=c(.25,.85)
  )
p1

ggarrange(p, p1, labels = c("A", "B"))

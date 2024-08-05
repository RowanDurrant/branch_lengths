library(ape)
library(castor)

cluster1_names = c("4B-22-42", "4B-22-41", "4B-23-07", "4B-23-06", 
                   "4B-23-12", "4B-23-02", "Z-22-103", "4B-22-39", 
                   "4B-22-37", "4B-22-44", "4B-23-13", "4B-23-15",
                   "4B-22-45", "4B-23-01")

romblon.tree=read.tree("romblonSeq_24.aln.fasta.treefile")
cluster1_sub = get_subtree_with_tips(romblon.tree,
                                     cluster1_names)
mean_branch_lengths = mean(cluster1_sub$subtree$edge.length)
write.table(mean_branch_lengths, file = "romblon_lengths.csv", 
          sep = ",", 
          append = TRUE, quote = FALSE, 
          col.names = FALSE, row.names = FALSE)
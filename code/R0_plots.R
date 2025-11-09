#deterministic
R0s = c(1,1.05,1.2,1.5,1.7,2,3,4,5,6)
reps = 10

tips = c()
treelength = c()
r0 = c()
rep = c()

for(j in 1:length(R0s)){
  if(file.exists(paste0("output/deterministic/deterministic_",R0s[j],".fasta.treefile"))){
    for(l in 1:reps){
      tree = read.tree(paste0("output/deterministic/deterministic_",R0s[j],".fasta.treefile"))
      tips = append(tips, Ntip(tree))
      n = Ntip(tree)
      treelength = append(treelength, sum(tree$edge.length))
      rep = append(rep, l)
      r0 = append(r0, R0s[j])
      for(i in 1:length(5:n)){
        to_remove = sample(tree$tip.label,1)
        tree = drop.tip(tree, to_remove)
        r0 = append(r0, R0s[j])
        tips = append(tips, Ntip(tree))
        treelength = append(treelength, sum(tree$edge.length))
      }
    }
  }
}

df = data.frame(cbind(r0, rep, tips, treelength, prop_T, p))

ggplot(data = df, aes(x = tips, y = treelength))+
  geom_point()+facet_wrap(~as.numeric(r0))+
  theme_bw()

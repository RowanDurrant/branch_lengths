library(ggplot2)
library(ggpubr)
library(ape)
library(seqinr)

set.seed(895634)

par(mfrow = c(2,2))

# for(j in c(115, 140, 193, 171)){
#   tree = read.tree(paste0("output/simulation_trees/simSubsampled_1.05_1_0.002_",j,"_0.9.fasta.treefile"))
#   #plot(tree, show.tip.label = F)
#   
#   meta = read.csv(paste0("output/simulation_output/simFullCases_perTime_1.05_1_0.002_",j,".csv"))
#   
#   secondary = numeric(length(meta$caseID))
#   for(k in 1:length(meta$caseID)){
#     secondary[k] = nrow(meta[meta$parentID == meta$caseID[k],])
#   }
#   R = mean(secondary)
#   print(R)
#   hist(secondary)
#   abline(v = R, col = "blue")
#   
#   branchSel <- tree$edge[,2]<(Ntip(tree)+1)
#   ee = tree$edge.length[branchSel]
#   mean(ee)
#   mean(tree$edge.length)
#   
#   ratio = numeric(length(4:Ntip(tree)))
#   tips = numeric(length(4:Ntip(tree)))
#   treelength = numeric(length(4:Ntip(tree)))
#   
#   ratio[1] = mean(ee)/mean(tree$edge.length)
#   tips[1] = Ntip(tree)
#   treelength[1] = sum(tree$edge.length)
#   
#   for(i in 1:length(5:tips[1])){
#     to_remove = sample(tree$tip.label,1)
#     tree = drop.tip(tree, to_remove)
# 
#     branchSel <- tree$edge[,2]<(Ntip(tree)+1)
#     ee = tree$edge.length[branchSel]
#     ratio[i+1] = mean(ee)/mean(tree$edge.length)
#     tips[i+1] = Ntip(tree)
#     treelength[i+1] = sum(tree$edge.length)
#   }
#   prop_T = treelength/max(treelength)
#   p = tips/max(tips)
#   plot(prop_T ~ p)
#   curve(sqrt(x), from=0, to=1, col = "blue", add = T)
#   plot(ratio ~ tips)
# }


#deterministic
for(j in c(1,1.05,1.2,1.5,1.7,2,3,4,5,6,7,8)){
  if(file.exists(paste0("output/deterministic/deterministic_",j,".fasta.treefile"))){
    
    tree = read.tree(paste0("output/deterministic/deterministic_",j,".fasta.treefile"))
    # plot(tree, show.tip.label = F)
    
    meta = read.csv(paste0("output/deterministic/deterministic_",j,".csv"))
    
    secondary = numeric(length(meta$caseID))
    for(k in 1:length(meta$caseID)){
      secondary[k] = nrow(meta[meta$parentID == meta$caseID[k],])
    }
    R = mean(secondary)
    print(R)
    prop_0 = length(secondary[secondary == 0])/length(secondary)
    print(prop_0)
    # barplot(height = table(factor(secondary, 
    #                       levels=min(secondary):max(secondary)))/length(secondary),
    #         ylim=c(0,1))
    
    branchSel <- tree$edge[,2]<(Ntip(tree)+1)
    ee = tree$edge.length[branchSel]
    
    ratio = numeric(length(4:Ntip(tree)))
    tips = numeric(length(4:Ntip(tree)))
    treelength = numeric(length(4:Ntip(tree)))
    mean_all = numeric(length(4:Ntip(tree)))
    mean_external = numeric(length(4:Ntip(tree)))
    
    ratio[1] = mean(ee)/mean(tree$edge.length)
    tips[1] = Ntip(tree)
    treelength[1] = sum(tree$edge.length)
    mean_all[1] = mean(tree$edge.length)
    mean_external[1] = mean(ee)
    
    for(i in 1:length(5:tips[1])){
      to_remove = sample(tree$tip.label,1)
      tree = drop.tip(tree, to_remove)
      
      branchSel <- tree$edge[,2]<(Ntip(tree)+1)
      ee = tree$edge.length[branchSel]
      mean_all[i+1] = mean(tree$edge.length)
      mean_external[i+1] = mean(ee)
      ratio[i+1] = mean(ee)/mean(tree$edge.length)
      tips[i+1] = Ntip(tree)
      treelength[i+1] = sum(tree$edge.length)
    }
    prop_T = treelength/max(treelength)
    p = tips/max(tips)
    
    par(mfrow = c(1,2))
    plot(prop_T ~ p, main = j)
    curve(sqrt(x), from=0, to=1, col = "blue", add = T)
    curve(x^prop_0, from=0, to=1, col = "red", add = T)
    # plot(ratio ~ tips)
    plot(mean_all*15000~p, ylim = c(0,3))
    points(mean_external*15000~p, col = "red")
    abline(h = prop_0)
    abline(h = 0.5)
  }
 
}

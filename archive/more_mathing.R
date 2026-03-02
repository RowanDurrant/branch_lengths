library(ggplot2)
library(ggpubr)
library(ape)
library(seqinr)

set.seed(895634)
`%!in%` = Negate(`%in%`)
par(mfrow = c(2,2))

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
    ii = tree$edge.length[!branchSel]
    
    ratio = numeric(length(4:Ntip(tree)))
    tips = numeric(length(4:Ntip(tree)))
    treelength = numeric(length(4:Ntip(tree)))
    mean_all = numeric(length(4:Ntip(tree)))
    mean_external = numeric(length(4:Ntip(tree)))
    mean_internal = numeric(length(4:Ntip(tree)))
    d_1 = numeric(length(4:Ntip(tree)))
    d_0 = numeric(length(4:Ntip(tree)))
    
    ratio[1] = mean(ee)/mean(tree$edge.length)
    tips[1] = Ntip(tree)
    treelength[1] = sum(tree$edge.length)
    mean_all[1] = mean(tree$edge.length)
    mean_external[1] = mean(ee)
    mean_internal[1] = mean(ii)
    
    for(i in 1:length(5:tips[1])){
      to_remove = sample(tree$tip.label,1)
      tree = drop.tip(tree, to_remove)
      
      branchSel <- tree$edge[,2]<(Ntip(tree)+1)
      ee = tree$edge.length[branchSel]
      ii = tree$edge.length[!branchSel]
      mean_all[i+1] = mean(tree$edge.length)
      mean_external[i+1] = mean(ee)
      mean_internal[i+1] = mean(ii)
      ratio[i+1] = mean(ee)/mean(tree$edge.length)
      tips[i+1] = Ntip(tree)
      treelength[i+1] = sum(tree$edge.length)
      
      meta_sub = meta[meta$caseID %in% tree$tip.label,]
      d_1_cases = subset(meta_sub$parentID[meta_sub$parentID %in% meta_sub$caseID], 
                         !(duplicated(meta_sub$parentID[meta_sub$parentID %in% meta_sub$caseID])|
                             duplicated(meta_sub$parentID[meta_sub$parentID %in% meta_sub$caseID], 
                                        fromLast = TRUE)))
      d_0_cases = meta_sub$caseID[meta_sub$caseID %!in% meta_sub$parentID]
      d_1_cases = append(d_1_cases, d_0_cases)
      d_1[i+1] = length(d_1_cases)/length(tree$tip.label)
      d_0[i+1] = length(d_0_cases)/length(tree$tip.label)
    }
    prop_T = treelength/max(treelength)
    p = tips/max(tips)
    
    par(mfrow = c(1,2))
    plot(prop_T ~ p, main = j)
    curve(sqrt(x), from=0, to=1, col = "blue", add = T)
    curve(x^prop_0, from=0, to=1, col = "red", add = T)
    # plot(ratio ~ tips)
    # plot(mean_all*15000~p, ylim = c(0,3))
    # points(mean_external*15000~p, col = "red")
    # points(mean_internal*15000~p, col = "blue")
    # abline(h = prop_0, col = "red")
    # abline(h = 0.5)
    plot(d_1 ~ tips)
    points(d_0 ~ tips, col = "blue")
  }
 
}


## model that doesn't work
m = 1
d_0 = 0.2
N = 1000
n = N:1

L_int = numeric(N)
L_ext = numeric(N)

L_int[1] = ((m*(N-1) - (m*d_0*N))/(N-2))
L_ext[1] = m*d_0

for(i in 2:length(n)){
  L_ext[i] = (L_ext[i-1]*n[i-1] - L_ext[i-1] + L_int[i-1])/(n[i-1] - 1)
  L_int[i] = (L_int[i-1]*(n[i-1]-2) - L_int[i-1])/(n[i-1] - 3)
  #these are wrong- L_int only declines when tip with =<1 descendant lost
}

plot(L_ext ~ n, ylim = c(0,3))
points(L_int ~ n, col = "blue")

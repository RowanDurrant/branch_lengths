`%!in%` = Negate(`%in%`)
library(seqinr)

R0 = c(1.5, 2, 3, 5, 8)
nbinom_sizes = c(0.5, 0.75, 1, 1.5, 3)

max = 3000 #no. cases reached at generation that simulation cuts off at
min = 1000 #minimum number of cases in outbreak

#site-specific substitution rates calculated in IQtree
tab=read.table('input/AL_Cosmopolitan_AF1b_whole_genome_nucleotide_alignment.fasta.rate',header=TRUE)
tab$normalised = tab$Rate/sum(tab$Rate)

#in order a-c, a-g, a-t, c-g, c-t, g-t - values from IQtree logs
rates = c(1.33618, 8.65175, 0.55964, 0.18692, 10.68709, 1.00000)
translv = rates/sum(rates)

#earliest full AF1b sequence
initialSeq = tolower(readChar("input/KR906741_init.txt", nchars=11922))

mutRate = 0.0002 * (28/365) * nchar(initialSeq)

for(s in nbinom_sizes){
  for(r in R0){
    seed = 1
    saved = 0
    while(saved == 0){
      
      set.seed(seed)
      
      outbreak = data.frame(caseID = 1,
                            parentID = 0)
      last_gen = c(1)
      no_gens = 0
      while(nrow(outbreak) < max & length(last_gen) != 0){
        for(i in last_gen){
          offspring = rnbinom(1, mu = r, size = s)
          if(offspring > 0){
            for(j in 1:offspring){
              secondary = data.frame(caseID = nrow(outbreak) + 1,
                                     parentID = i)
              
              outbreak = rbind(outbreak, secondary)
            }
          }
        }
        last_gen = outbreak$caseID[outbreak$caseID > max(last_gen)]
        no_gens = no_gens + 1
      }
      
      if(nrow(outbreak) > min){
        outbreak$sequence = NA
        outbreak$sequence[outbreak$caseID == 1] = initialSeq
        
        for(i2 in 2:nrow(outbreak)){
          oldSeq = outbreak$sequence[outbreak$caseID == outbreak$parentID[outbreak$caseID == i2]]
          splitSeq = strsplit(oldSeq, split = "")[[1]]
          
          noMuts = rpois(1, mutRate)
          if(noMuts > 0){
            replaceBases = sample(1:length(splitSeq), noMuts, replace = F, prob = tab$normalised)
            for(i3 in replaceBases){
              if(splitSeq[i3] == "a"){
                splitSeq[i3] = sample(c("c","g","t"), prob = translv[c(1,2,3)], 1)
              }
              else if(splitSeq[i3] == "c"){
                splitSeq[i3] = sample(c("a","g","t"), prob = translv[c(1,4,5)], 1)
              }
              else if(splitSeq[i3] == "g"){
                splitSeq[i3] = sample(c("a","c","t"), prob = translv[c(2,4,6)], 1)
              }
              else if(splitSeq[i3] == "t"){
                splitSeq[i3] = sample(c("a","g","c"), prob = translv[c(3,6,5)], 1)
              }
            }
          }
          
          mutatedSeq = paste(splitSeq, collapse = "")
          
          outbreak$sequence[outbreak$caseID == i2] = mutatedSeq
        }
        
        write.fasta(as.list(outbreak$sequence), outbreak$caseID,
                    file.out = paste0("output/z_testing/z_testing_",r,"_",s,".fasta"),
                    open = "w", nbchar = 60, as.string = F)
        write.csv(outbreak, paste0("output/z_testing/z_testing",r,"_",s,".csv"))
        saved = 1
        print(seed)
        seed = seed + 1
      }
      else{
        print("Not enough cases. Try a new seed")
        seed = seed + 1}
      
      
    }
  }
}

##RUN TREES IN IQTREE
library(ape)

probs = c(0.01, 0.02, 0.05, 0.07, 0.1,
      0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
      0.6, 0.7, 0.8, 0.9)

k_param = c()
r_param = c()
p_samp = c()
tree_length = c()
z_param = c()
pred_curve = c()

for(s in nbinom_sizes){
  for(r in R0){
    if(file.exists(paste0("output/z_testing/z_testing_",r,"_",s,".fasta.treefile"))){
      tree = read.tree(paste0("output/z_testing/z_testing_",r,"_",s,".fasta.treefile"))
      meta = read.csv(paste0("output/z_testing/z_testing",r,"_",s,".csv"))
      total = sum(tree$edge.length)
      z = nrow(meta[meta$caseID %!in% meta$parentID,])/nrow(meta)
      for(p in probs){
        subsampled = sample(tree$tip.label, round(length(tree$tip.label)*p))
        subtree = keep.tip(tree, subsampled)
        
        k_param = append(k_param, s)
        r_param = append(r_param, r)
        p_samp = append(p_samp, p)
        tree_length = append(tree_length, (sum(subtree$edge.length)/total))
        z_param = append(z_param, z)
        pred_curve = append(pred_curve, p^z)
      }
      
    }

  }
}

df = as.data.frame(cbind(k_param, r_param, p_samp, tree_length, z_param))
df$kappa = 1/df$k_param
df$k_label = paste("κ =", round(df$kappa, 2))
df$r_label = paste("R0 =", df$r_param)

dat_text <- data.frame(
  label = paste("z =", round(unique(df$z_param),2)),
  r_label   = rep(c("R0 = 1.5", "R0 = 2", "R0 = 3", "R0 = 5", "R0 = 8"), 5),
  k_label = c(rep("κ = 2", 5), rep("κ = 1.33", 5), 
              rep("κ = 1", 5), rep("κ = 0.67", 5),
              rep("κ = 0.33", 5)),
  x     = c(0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75,
            0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75,
            0.75,0.75,0.75,0.75,0.75,0.75,0.75),
  y     = c(0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,
            0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,
            0.25,0.25,0.25,0.25,0.25,0.25,0.25)
)


library(ggplot2)
ggplot(data = df, aes(x = p_samp, y = tree_length))+
  stat_function(fun = function(x) (sqrt(x)), 
                colour = "darkgrey", linetype = "dashed")+
  geom_point(col = "red")+
  facet_grid(k_label ~ r_label)+
  geom_line(aes(x = p_samp, y = pred_curve), colour = "black")+
  theme_bw()+
  xlab("Proportion of cases sequenced")+
  ylab("Proportional tree length")+
  geom_text(
    data    = dat_text,
    mapping = aes(x = x, y = y, label = label)
  )

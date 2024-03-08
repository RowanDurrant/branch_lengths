#test equation

library(ape)
library(ggplot2)
##prop. seq'd = (MR / (2 * mean branch length * genome length))^2

seeds = c(1, 2, 3)
branches = c(43, 12, 34)

percents = c(1,2.5,5,7.5,10,20,30,40,50,60,70,80,90)
reps = 1:5

MR = 0.0002 * (26.15459/365)

trueSize_all = c()
proportion_seqd_all = c()
estSize_meanbranch = c()
estimate_seqd_meanbranch = c()
estSize_sumsnps = c()
estimate_seqd_sumsnps = c()

for(g in 1:length(seeds)){
  epidata = read.csv(paste0("seed",seeds[g],"outbreak",branches[g],"/simFullCases_perTime_",seeds[g],"_2e-04_",branches[g],".csv"))
  for(k in reps){
    
    for(j in percents){
      if(file.exists(paste0("seed",seeds[g],"outbreak",branches[g],"/trees/sequences_",k,"_",j,".fasta.treefile"))){
        trueSize_all = append(trueSize_all, nrow(epidata))

        mytree = read.tree(paste0("seed",seeds[g],"outbreak",branches[g],"/trees/sequences_",k,"_",j,".fasta.treefile"))
        proportion_seqd_all = append(proportion_seqd_all, length(mytree$tip.label)/nrow(epidata))
        
        mean_branchlength = mean(mytree$edge.length)
        
        estimate_meanbranch = (MR / (2*mean_branchlength))^2
        estimate_seqd_meanbranch = append(estimate_seqd_meanbranch, estimate_meanbranch)
        estSize_meanbranch = append(estSize_meanbranch, 
                                   length(mytree$tip.label)/estimate_meanbranch)
        
      }
      
    }
    
    
  }
  
}

accuracy_seqd_meanbranch = log(estimate_seqd_meanbranch/proportion_seqd_all)
percent_seqd_meanbranch = ((estimate_seqd_meanbranch-proportion_seqd_all)/proportion_seqd_all)*100

df = data.frame(cbind(estimate_seqd_meanbranch,
                      proportion_seqd_all,
                      accuracy_seqd_meanbranch,
                      percent_seqd_meanbranch))

p1 = ggplot(df, aes(x = estimate_seqd_meanbranch,
               y = accuracy_seqd_meanbranch))+
  geom_hline(yintercept = 0)+
  xlab("Estimated proportion sequenced") + ylab("Accuracy (natural log of ratio)")+
  geom_point(alpha = 0.5) + theme_bw() 

p2 = ggplot(df, aes(x = estimate_seqd_meanbranch,
               y = percent_seqd_meanbranch))+
  geom_point(alpha = 0.5) + theme_bw() +
  geom_hline(yintercept = 0) + 
  scale_y_continuous(minor_breaks = seq(-75, 250, 25),
                     limits = c(-100,225))+
  xlab("Estimated proportion sequenced") + ylab("Accuracy (% difference)")

p3 = ggplot(df, aes(x = proportion_seqd_all,
               y = estimate_seqd_meanbranch))+
  geom_point(alpha = 0.5) + theme_bw() +
  geom_abline(a=0, b = 1) + xlim(0,1)+
  xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")

library(ggpubr)
ggarrange(p3,p1)

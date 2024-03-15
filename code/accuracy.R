#this script tests how accurate the equation is at estimating proportion seq'd
library(ggplot2)
library(ggpubr)
library(ape)

set.seed(745)

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#which simulated outbreaks to use
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2*10^-3, 2*10^-4, 2*10^-6) #subs/site/year
R0s = c(1.05)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()
estSize_meanbranch = c()
estimate_seqd_meanbranch = c()
estSize_sumsnps = c()
estimate_seqd_sumsnps = c()

for(k in seeds){
  for(r in R0s){
    for(g in branches){
      for(perTimeRate in perTimeRates){

        if(file.exists(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))){
          
          epidata = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          MR = perTimeRate*(mean(epidata$transD-epidata$infD)/365)
          
          for(proportion in proportions){ 
            if(file.exists(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))){
              
              mytree = read.tree(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))
              
              trueSize_all = append(trueSize_all, nrow(epidata))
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
    }
  }
}

accuracy_seqd_meanbranch = log(estimate_seqd_meanbranch/proportion_seqd_all)
percent_seqd_meanbranch = ((estimate_seqd_meanbranch-proportion_seqd_all)/proportion_seqd_all)*100

df_accuracy = data.frame(cbind(estimate_seqd_meanbranch,
                      proportion_seqd_all,
                      accuracy_seqd_meanbranch,
                      percent_seqd_meanbranch,
                      trueSize_all))

p1 = ggplot(df_accuracy, aes(x = estimate_seqd_meanbranch,
               y = accuracy_seqd_meanbranch,
               colour = trueSize_all))+
  scale_color_viridis_c() +
  geom_hline(yintercept = 0)+
  xlab("Estimated proportion sequenced") + ylab("Accuracy (natural log of ratio)")+
  geom_point(alpha = 0.8) + theme_bw() + labs(colour = "Outbreak size")

p2 = ggplot(df_accuracy, aes(x = estimate_seqd_meanbranch,
               y = percent_seqd_meanbranch,
               colour = trueSize_all))+
  scale_color_viridis_c() +
  geom_point(alpha = 0.8) + theme_bw() +
  geom_hline(yintercept = 0) + 
  scale_y_continuous(minor_breaks = seq(-75, 250, 25),
                     limits = c(-100,225))+
  xlab("Estimated proportion sequenced") + ylab("Accuracy (% difference)")+ 
  labs(colour = "Outbreak size")

p3 = ggplot(df_accuracy, aes(x = proportion_seqd_all,
               y = estimate_seqd_meanbranch,
               colour = trueSize_all))+
  scale_color_viridis_c() +
  geom_point(alpha = 0.8) + theme_bw() +
  geom_abline(a=0, b = 1) + xlim(0,1)+ ylim(0,1.1)+
  xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")+ 
  labs(colour = "Outbreak size")

ggarrange(p3,p2, common.legend = T, legend = "bottom")

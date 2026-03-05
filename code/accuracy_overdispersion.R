#this script tests how accurate the equation is at estimating proportion seq'd
library(ggplot2)
library(ggpubr)
library(ape)
library(scales)
library(egg)
set.seed(745)

est_p <- function(mu, Tp, S){
  rho <- (-Tp + sqrt(Tp^2+4*mu^2*S))/(2*mu)
  return (rho^2)
}


#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#variables
R0 = 1.7
perTimeRate = 2e-04
nbinom_sizes = c(0.25,0.5,1,2)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()
tree_length = c()

estSize = c()
estimate_seqd = c()

nbinom_size = c()
outbreak_id = c()
no_seqs = c()

    for(s in nbinom_sizes){
      for(r in 1:10){
        if(file.exists(paste0("output/overdispersion/overdispersion",R0,"_",s,"_",r,".csv"))){
          epidata = read.csv(paste0("output/overdispersion/overdispersion",R0,"_",s,"_",r,".csv"))
          
          MR = perTimeRate*(28/365)
          
          for(proportion in proportions){ 
            if(file.exists(paste0("output/overdispersion_trees/overdispersion_",R0,"_",s,"_",r,"_",proportion,".fasta.treefile"))){
              
              mytree = read.tree(paste0("output/overdispersion_trees/overdispersion_",R0,"_",s,"_",r,"_",proportion,".fasta.treefile"))
              tips = length(mytree$tip.label)
              no_seqs = append(no_seqs, tips)
              outbreak_id = append(outbreak_id, paste0(r,"_",s))
              trueSize_all = append(trueSize_all, nrow(epidata))
              proportion_seqd_all = append(proportion_seqd_all, tips/nrow(epidata))
              treelength = sum(mytree$edge.length)
              tree_length = append(tree_length, treelength)
              
              estimate = est_p(MR, treelength, tips)
              estimate_seqd = append(estimate_seqd, estimate)
              estSize = append(estSize, tips/estimate)
              nbinom_size = append(nbinom_size, s)
              
              print(paste0(r,"_",perTimeRate,"_", s))
            }
          }
          
        }    
        
      }
    
    }


accuracy_seqd = log(estimate_seqd/proportion_seqd_all)
accuracy_ratio = estimate_seqd/proportion_seqd_all
accuracy_percent = ((estimate_seqd-proportion_seqd_all)/proportion_seqd_all)*100

df_accuracy = data.frame(cbind(outbreak_id,
                               proportion_seqd_all,
                               estimate_seqd,
                               accuracy_seqd,
                               accuracy_percent,
                               accuracy_ratio,
                               trueSize_all,
                               nbinom_size,
                               tree_length,
                               no_seqs))



df_accuracy_limited = na.omit(df_accuracy)
df_accuracy_limited = df_accuracy_limited[as.numeric(df_accuracy_limited$trueSize_all) > 500,]

dat <- data.frame(offspring = 0:10,
                  cond = factor(rep(c("0.25","0.5","1","2"), each=11)), 
                  rating = c(dnbinom(0:10, size = 0.25, mu = 1.7),
                             dnbinom(0:10, size = 0.5, mu = 1.7),
                             dnbinom(0:10, size = 1, mu = 1.7),
                             dnbinom(0:10, size = 2, mu = 1.7)))

p3 = ggplot(dat, aes(x=offspring, y = rating, colour = cond)) +
  geom_line()+
  geom_point()+
  scale_colour_viridis_d(name = "Size parameter")+
  theme_bw()+
  xlab("No. secondary cases")+
  ylab("Density")+
  theme(legend.position = "bottom")

p2 = ggplot(df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all),
                                     y = as.numeric(accuracy_ratio),
                                     colour = as.factor(nbinom_size)))+
  scale_color_viridis_d()+
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_point(alpha = 0.7, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/8,1/4,1/2,1,2,4,8,16),
                     labels = scales::comma
  )+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Negative binomial\nsize parameter")+
  theme(legend.position = "none")

ggpubr::ggarrange(p3,p2, labels = "AUTO", common.legend = T, legend = "bottom")

p4 = ggplot(data = df_accuracy_limited, aes(x = as.factor(nbinom_size),
                                            y = as.numeric(accuracy_ratio),
                                            colour = as.numeric(proportion_seqd_all)))+
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_boxplot(outlier.size = 0)+
  geom_jitter(width = 0.2, height = 0)+
  scale_color_continuous(name = "Proportion of cases sequenced")+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/8,1/4,1/2,1,2,4,8,16),
                     labels = scales::comma
  )+
  xlab("Dispersion parameter") + ylab("Accuracy (ratio, log scaled)")+
  theme_bw()+
  theme(legend.position = "bottom")

egg::ggarrange(p3,p4, nrow = 1, labels = c("A", "B"))

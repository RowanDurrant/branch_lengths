#this script tests how accurate the equation is at estimating proportion seq'd
library(ggplot2)
library(ggpubr)
library(ape)
library(scales)
set.seed(745)

source("code/accuracy_time_biased.R")

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#variables
R0 = 1.7
nbinom_sizes = c(0.5,1,2)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()
mean_branch_length = c()

estSize_meanbranch_uniroot = c()
estimate_seqd_meanbranch_uniroot = c()

estSize_meanbranch_simple = c()
estimate_seqd_meanbranch_simple = c()

nbinom_size = c()
outbreak_id = c()
no_seqs = c()

    for(s in nbinom_sizes){
      for(r in 1:10){
        if(file.exists(paste0("output/overdispersion/overdispersion",R0,"_",s,"_",r,".csv"))){
          epidata = read.csv(paste0("output/overdispersion/overdispersion",R0,"_",s,"_",r,".csv"))
          
          MR = perTimeRate * (28/365)
          
          for(proportion in proportions){ 
            if(file.exists(paste0("output/overdispersion_trees/overdispersion_",R0,"_",s,"_",r,"_",proportion,".fasta.treefile"))){
              
              mytree = read.tree(paste0("output/overdispersion_trees/overdispersion_",R0,"_",s,"_",r,"_",proportion,".fasta.treefile"))
              tips = length(mytree$tip.label)
              no_seqs = append(no_seqs, tips)
              outbreak_id = append(outbreak_id, paste0(r,"_",g))
              trueSize_all = append(trueSize_all, nrow(epidata))
              proportion_seqd_all = append(proportion_seqd_all, tips/nrow(epidata))
              mean_branchlength = mean(mytree$edge.length)
              mean_branch_length = append(mean_branch_length, mean_branchlength)
              
              f = function(p, m = MR, 
                           S = tips, L = mean_branchlength){
                2*L*sqrt(p) - (m*(S-p)/(S-1))
                
              }
              
              estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
              estimate_seqd_meanbranch_uniroot = append(estimate_seqd_meanbranch_uniroot, estimate_meanbranch_uniroot)
              estSize_meanbranch_uniroot = append(estSize_meanbranch_uniroot, 
                                                  tips/estimate_meanbranch_uniroot)
              
              estimate_meanbranch_simple = (MR / (2*mean_branchlength))^2
              estimate_seqd_meanbranch_simple = append(estimate_seqd_meanbranch_simple, estimate_meanbranch_simple)
              estSize_meanbranch_simple = append(estSize_meanbranch_simple, 
                                                 tips/estimate_meanbranch_simple)
              
              nbinom_size = append(nbinom_size, s)
              tips = append(tips, tips)
              
              print(paste0(r,"_",k,"_",perTimeRate,"_",g,"_", year))
            }
          }
          
        }    
        
      }
    
    }


accuracy_seqd_meanbranch_uniroot = log(estimate_seqd_meanbranch_uniroot/proportion_seqd_all)
accuracy_ratio_uniroot = estimate_seqd_meanbranch_uniroot/proportion_seqd_all
percent_seqd_meanbranch_uniroot = ((estimate_seqd_meanbranch_uniroot-proportion_seqd_all)/proportion_seqd_all)*100

accuracy_seqd_meanbranch_simple = log(estimate_seqd_meanbranch_simple/proportion_seqd_all)
accuracy_ratio_simple = estimate_seqd_meanbranch_simple/proportion_seqd_all
percent_seqd_meanbranch_simple = ((estimate_seqd_meanbranch_simple-proportion_seqd_all)/proportion_seqd_all)*100


df_accuracy = data.frame(cbind(outbreak_id,
                               proportion_seqd_all,
                               estimate_seqd_meanbranch_uniroot,
                               estimate_seqd_meanbranch_simple,
                               accuracy_seqd_meanbranch_uniroot,
                               accuracy_seqd_meanbranch_simple,
                               percent_seqd_meanbranch_uniroot,
                               percent_seqd_meanbranch_simple,
                               accuracy_ratio_uniroot,
                               accuracy_ratio_simple,
                               trueSize_all,
                               nbinom_size,
                               mean_branch_length,
                               no_seqs))



df_accuracy_limited = na.omit(df_accuracy)
df_accuracy_limited = df_accuracy_limited[as.numeric(df_accuracy_limited$trueSize_all) > 500,]

p2 = ggplot(df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all),
                                     y = as.numeric(accuracy_ratio_uniroot),
                                     colour = as.factor(nbinom_size)))+
  scale_color_viridis_d()+
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.5, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/8,1/4,1/2,1,2,4,8,16),
                     limits = c(1/2, 20),
                     labels = scales::comma
  )+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Negative binomial\nsize parameter")+
  theme(legend.position = "none")

p2

dat <- data.frame(offspring = 0:10,
                  cond = factor(rep(c("0.5","1","2"), each=11)), 
                  rating = c(dnbinom(0:10, size = 0.5, mu = 1.7),
                             dnbinom(0:10, size = 1, mu = 1.7),
                             dnbinom(0:10, size = 2, mu = 1.7)))

p3 = ggplot(dat, aes(x=offspring, y = rating, colour = cond)) +
  geom_line()+
  geom_point()+
  scale_colour_viridis_d(name = "Size parameter")+
  theme_bw()+
  xlab("No. secondary cases")+
  ylab("Density")
  
p3

p4 = ggplot(df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all),
                                     y = as.numeric(mean_branch_length),
                                     colour = as.factor(nbinom_size)))+
  scale_color_viridis_d()+
  geom_point(alpha = 0.5, size = 2) + theme_bw() +
  stat_function(fun = function(x) (2e-04*(28/365))/(2*sqrt(x)), 
                colour = "black", linetype = "dashed")+ 
  # scale_y_continuous(trans = log_trans(), 
  #                    breaks = c(1/8,1/4,1/2,1,2,4,8,16),
  #                    limits = c(1/2, 20),
  #                    labels = scales::comma
  # )+
  xlab("True proportion sequenced") + ylab("Mean branch length")+ 
  labs(colour = "Negative binomial\nsize parameter")+
  theme(legend.position = "none")

p4

ggarrange(p1, ggarrange(p2,p3, labels = c("B", "C"), common.legend = T, legend = "bottom"),
          nrow = 2, labels = c("A", "B"), legend = "bottom")

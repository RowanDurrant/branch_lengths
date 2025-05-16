#this script tests how accurate the equation is at estimating proportion seq'd
library(ggplot2)
library(ggpubr)
library(ape)
library(scales)
set.seed(745)

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#which simulated outbreaks to use
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2*10^-4, 2*10^-3) #subs/site/year
R0s = c(1.05, 1.7)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()

estSize_meanbranch_uniroot = c()
estimate_seqd_meanbranch_uniroot = c()

estSize_meanbranch_simple = c()
estimate_seqd_meanbranch_simple = c()

outbreak_R0 = c()
outbreak_subrate = c()
outbreak_id = c()
tips = c()

for(k in seeds){
  for(r in R0s){
    for(g in branches){
      for(perTimeRate in perTimeRates){
        if(file.exists(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))){
          epidata = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          MR = perTimeRate*(mean(epidata$transD - epidata$infD)/365)
          
          for(proportion in proportions){ 
            if(file.exists(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))){
              
              mytree = read.tree(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))
              tips = length(mytree$tip.label)
              outbreak_id = append(outbreak_id, paste0(r,"_",g))
              trueSize_all = append(trueSize_all, nrow(epidata))
              proportion_seqd_all = append(proportion_seqd_all, tips/nrow(epidata))
              mean_branchlength = mean(mytree$edge.length)
              
              f = function(p, m = MR, 
                           S = tips, L = mean_branchlength){
                2*L*sqrt(p) - (m*(S-p)/(S-1))
                
              }
              
              estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA)
              estimate_seqd_meanbranch_uniroot = append(estimate_seqd_meanbranch_uniroot, estimate_meanbranch_uniroot)
              estSize_meanbranch_uniroot = append(estSize_meanbranch_uniroot, 
                                          tips/estimate_meanbranch_uniroot)
              
              estimate_meanbranch_simple = (MR / (2*mean_branchlength))^2
              estimate_seqd_meanbranch_simple = append(estimate_seqd_meanbranch_simple, estimate_meanbranch_simple)
              estSize_meanbranch_simple = append(estSize_meanbranch_simple, 
                                                  tips/estimate_meanbranch_simple)
              
              outbreak_subrate = append(outbreak_subrate, perTimeRate)
              outbreak_R0 = append(outbreak_R0, r)
              tips = append(tips, tips)
              
              print(paste0(r,"_",k,"_",perTimeRate,"_",g))
            }
          }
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
                               accuracy_seqd_meanbranch_uniroot,
                               percent_seqd_meanbranch_uniroot,
                               accuracy_ratio_uniroot,
                               estimate_seqd_meanbranch_simple,
                               accuracy_seqd_meanbranch_simple,
                               percent_seqd_meanbranch_simple,
                               accuracy_ratio_simple,
                               trueSize_all,
                               outbreak_subrate,
                               outbreak_R0))

`%!in%` = Negate(`%in%`)

to_remove = c()
for(i in df_accuracy$outbreak_id[df_accuracy$outbreak_subrate == 0.0002]){
  if(i %!in% df_accuracy$outbreak_id[df_accuracy$outbreak_subrate == 0.002]){
    to_remove = append(to_remove, i)
  }
}
df_accuracy = df_accuracy[df_accuracy$outbreak_id %!in% to_remove,]

# p1 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
#                                                                y = as.numeric(estimate_seqd_meanbranch),
#                                                                colour = as.factor(outbreak_subrate)))+
#   scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
#                      labels = c(2e-04, 0.002))  +
#   geom_abline(a=0, b = 1) + 
#   geom_point(alpha = 0.2, size = 2) + theme_bw() +
#   xlim(0,1)+ ylim(0,1.05)+
#   ggtitle("R0 = 1.05") +
#   xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")+ 
#   labs(colour = "Substitution rate", shape = "R0")

p2 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
                                                               y = as.numeric(accuracy_ratio_uniroot),
                                                               colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  ggtitle("") +
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(0,0.125,0.25,0.5,1,2,4),
                     limits = c(0.25,4))+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Substitution rate", shape = "R0")

# p3 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
#                                                               y = as.numeric(estimate_seqd_meanbranch),
#                                                               colour = as.factor(outbreak_subrate)))+
#   scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
#                      labels = c(2e-04, 0.002))  +
#   ggtitle("R0 = 1.7") +
#   geom_abline(a=0, b = 1) + 
#   geom_point(alpha = 0.2, size = 2) + theme_bw() +
#   xlim(0,1)+ ylim(0,1.05)+
#   xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")+ 
#   labs(colour = "Substitution rate", shape = "R0")

p4 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
                                                              y = as.numeric(accuracy_ratio_uniroot),
                                                              colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  ggtitle("") +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(0,0.125,0.25,0.5,1,2,4),
                     limits = c(0.25,4))+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Substitution rate", shape = "R0")

p5 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
                                                               y = as.numeric(accuracy_ratio_simple),
                                                               colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  ggtitle("") +
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(0,0.125,0.25,0.5,1,2,4),
                     limits = c(0.25,4))+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Substitution rate", shape = "R0")

p6 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
                                                              y = as.numeric(accuracy_ratio_simple),
                                                              colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  ggtitle("") +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(0,0.125,0.25,0.5,1,2,4),
                     limits = c(0.25,4))+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Substitution rate", shape = "R0")


ggarrange(p2,p4,p5,p6, 
          nrow = 2, ncol = 2, common.legend = T, legend = "bottom",
          labels = c("A", "B", "C", "D"))


#root mean square % deviation from true proportion
sqrt(mean(as.numeric(df_accuracy$percent_seqd_meanbranch_uniroot)^2, na.rm = T))
quantile(as.numeric(df_accuracy$percent_seqd_meanbranch_uniroot), na.rm = T, probs = c(0.025, 0.975))
quantile(abs(as.numeric(df_accuracy$percent_seqd_meanbranch_uniroot)), na.rm = T, probs = 0.95)

nrow(df_accuracy[is.na(df_accuracy$estimate_seqd_meanbranch_uniroot) ==T,])/
  nrow(df_accuracy)*100 #PERCENT!!!

sqrt(mean(as.numeric(df_accuracy$percent_seqd_meanbranch_simple)^2))
quantile(as.numeric(df_accuracy$percent_seqd_meanbranch_simple), probs = c(0.025, 0.975))
quantile(abs(as.numeric(df_accuracy$percent_seqd_meanbranch_simple)), probs = 0.95)

# sqrt(mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_R0  == 1.7,]$percent_seqd_meanbranch)^2))
# sqrt(mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_R0  == 1.05,]$percent_seqd_meanbranch)^2))
# 
# mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_R0  == 1.7,]$percent_seqd_meanbranch))
# mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_R0  == 1.05,]$percent_seqd_meanbranch))
# 
# 
# sqrt(mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_subrate == 2e-04,]$percent_seqd_meanbranch)^2))
# sqrt(mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_subrate == 2e-03,]$percent_seqd_meanbranch)^2))
# 
# mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_subrate == 2e-04,]$percent_seqd_meanbranch))
# mean(as.numeric(df_nas_removed[df_nas_removed$outbreak_subrate == 2e-03,]$percent_seqd_meanbranch))

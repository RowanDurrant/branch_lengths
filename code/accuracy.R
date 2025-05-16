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
estSize_meanbranch = c()
estimate_seqd_meanbranch = c()
estSize_sumsnps = c()
estimate_seqd_sumsnps = c()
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
              
              outbreak_id = append(outbreak_id, paste0(r,"_",g))
              trueSize_all = append(trueSize_all, nrow(epidata))
              proportion_seqd_all = append(proportion_seqd_all, length(mytree$tip.label)/nrow(epidata))
              mean_branchlength = mean(mytree$edge.length)
              
              n_seqs = length(mytree$tip.label)
              N_hypothetical = n_seqs:20000
              e_values = c()
              for(N in N_hypothetical){
                p = n_seqs/N
                possible_error = (1/p)/((N - 1)/((p*N)-1))
                e_values = append(e_values, possible_error)
              }
              
              error_int = mean(e_values)
              
              estimate_meanbranch = (MR / (2*error_int*mean_branchlength))^2
              estimate_seqd_meanbranch = append(estimate_seqd_meanbranch, estimate_meanbranch)
              estSize_meanbranch = append(estSize_meanbranch, 
                                          length(mytree$tip.label)/estimate_meanbranch)
              outbreak_subrate = append(outbreak_subrate, perTimeRate)
              outbreak_R0 = append(outbreak_R0, r)
              tips = append(tips, length(mytree$tip.label))
              
              print(paste0(r,"_",k,"_",perTimeRate,"_",g))
            }
          }
        }
      }
    }
  }
}

accuracy_seqd_meanbranch = log(estimate_seqd_meanbranch/proportion_seqd_all)
accuracy_ratio = estimate_seqd_meanbranch/proportion_seqd_all
percent_seqd_meanbranch = ((estimate_seqd_meanbranch-proportion_seqd_all)/proportion_seqd_all)*100

df_accuracy = data.frame(cbind(outbreak_id,
                      estimate_seqd_meanbranch,
                      proportion_seqd_all,
                      accuracy_seqd_meanbranch,
                      percent_seqd_meanbranch,
                      accuracy_ratio,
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

p1 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
                             y = as.numeric(estimate_seqd_meanbranch),
                             colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002))  +
  geom_abline(a=0, b = 1) + 
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  xlim(0,1)+ ylim(0,1.05)+
  ggtitle("R0 = 1.05") +
  xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")+ 
  labs(colour = "Substitution rate", shape = "R0")

p2 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
                             y = as.numeric(accuracy_ratio),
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

p3 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
                                                              y = as.numeric(estimate_seqd_meanbranch),
                                                              colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002))  +
  ggtitle("R0 = 1.7") +
  geom_abline(a=0, b = 1) + 
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  xlim(0,1)+ ylim(0,1.05)+
  xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")+ 
  labs(colour = "Substitution rate", shape = "R0")

p4 = ggplot(df_accuracy[df_accuracy$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
                                                              y = as.numeric(accuracy_ratio),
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

ggarrange(p1,p2,p3,p4, 
          nrow = 2, ncol = 2, common.legend = T, legend = "bottom")


sqrt(mean(as.numeric(df_accuracy$percent_seqd_meanbranch)^2))
hist(as.numeric(df_accuracy$percent_seqd_meanbranch), breaks = 100)
quantile(as.numeric(df_accuracy$percent_seqd_meanbranch), probs = c(0.025, 0.975))

sqrt(mean(as.numeric(df_accuracy$accuracy_ratio)^2))
quantile(sqrt(as.numeric(df_accuracy$percent_seqd_meanbranch)^2), probs = c(0.95))
hist(as.numeric(df_accuracy$accuracy_ratio), breaks = 100)
quantile(as.numeric(df_accuracy$accuracy_ratio), probs = c(0.025, 0.975))

sqrt(mean(as.numeric(df_accuracy[df_accuracy$outbreak_R0  == 1.7,]$percent_seqd_meanbranch)^2))
sqrt(mean(as.numeric(df_accuracy[df_accuracy$outbreak_R0  == 1.05,]$percent_seqd_meanbranch)^2))

mean(as.numeric(df_accuracy[df_accuracy$outbreak_R0  == 1.7,]$percent_seqd_meanbranch))
mean(as.numeric(df_accuracy[df_accuracy$outbreak_R0  == 1.05,]$percent_seqd_meanbranch))


sqrt(mean(as.numeric(df_accuracy[df_accuracy$outbreak_subrate == 2e-04,]$percent_seqd_meanbranch)^2))
sqrt(mean(as.numeric(df_accuracy[df_accuracy$outbreak_subrate == 2e-03,]$percent_seqd_meanbranch)^2))

mean(as.numeric(df_accuracy[df_accuracy$outbreak_subrate == 2e-04,]$percent_seqd_meanbranch))
mean(as.numeric(df_accuracy[df_accuracy$outbreak_subrate == 2e-03,]$percent_seqd_meanbranch))

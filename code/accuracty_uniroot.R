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
input_prop = c()
trueSize_all = c()
proportion_seqd_all = c()
mean_branch_length = c()

estSize_meanbranch_uniroot = c()
estimate_seqd_meanbranch_uniroot = c()

estSize_meanbranch_simple = c()
estimate_seqd_meanbranch_simple = c()

outbreak_R0 = c()
outbreak_subrate = c()
outbreak_id = c()
no_seqs = c()

for(k in seeds){
  for(r in R0s){
    for(g in branches){
      for(perTimeRate in perTimeRates){
        if(file.exists(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))){
          epidata = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          
            MR = perTimeRate * mean(epidata$transD - epidata$infD)/365
            
            for(proportion in proportions){ 
              if(file.exists(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))){
                
                mytree = read.tree(paste0("output/simulation_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,".fasta.treefile"))
                tips = length(mytree$tip.label)
                input_prop=append(input_prop, proportion)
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
                               input_prop,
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
                               outbreak_subrate,
                               outbreak_R0,
                               mean_branch_length,
                               no_seqs))

`%!in%` = Negate(`%in%`)

to_remove = c()
for(i in df_accuracy$outbreak_id[df_accuracy$outbreak_subrate == 0.0002]){
  if(i %!in% df_accuracy$outbreak_id[df_accuracy$outbreak_subrate == 0.002]){
    to_remove = append(to_remove, i)
  }
}
df_accuracy = df_accuracy[df_accuracy$outbreak_id %!in% to_remove,]

df_accuracy_limited = df_accuracy[as.numeric(df_accuracy$trueSize_all) > 50,]

nrow(df_accuracy_limited[is.na(df_accuracy_limited$estimate_seqd_meanbranch_uniroot) ==T,])/
  nrow(df_accuracy)*100 #PERCENT!!!

df_accuracy_limited = na.omit(df_accuracy_limited)
#df_accuracy_limited = df_accuracy_limited[df_accuracy_limited$estimate_seqd_meanbranch_simple > 0,]

p1 = ggplot(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
                                                               y = as.numeric(accuracy_ratio_uniroot),
                                                               colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  ggtitle(expression(R[0]*" = 1.05; uniroot")) +
  geom_hline(yintercept = 1) + 
  geom_hline(yintercept = mean(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,]$accuracy_ratio_uniroot)),
             linetype = "dashed", colour = "grey")+
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/256,1/64,1/16,1/4,1,4,16,64,256,1024,4096,
                                16384,65536,262144),
                     limits = c(1/8, 20),
                     labels = scales::comma)+
  xlab("") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Substitution rate")


p2 = ggplot(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
                                                              y = as.numeric(accuracy_ratio_uniroot),
                                                              colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  geom_hline(yintercept = 1) + 
  geom_hline(yintercept = mean(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7,]$accuracy_ratio_uniroot)),
             linetype = "dashed", colour = "grey")+
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  ggtitle(expression(R[0]*" = 1.7; uniroot")) +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/256,1/64,1/16,1/4,1,4,16,64,256,1024,4096,
                                16384,65536,262144),
                     limits = c(1/8, 20),
                     labels = scales::comma)+
  xlab("") + theme(axis.title.y=element_blank())+ 
  labs(colour = "Substitution rate")

p3 = ggplot(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,], aes(x = as.numeric(proportion_seqd_all),
                                                               y = as.numeric(accuracy_ratio_simple),
                                                               colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  ggtitle(expression(R[0]*" = 1.05; simple")) +
  geom_hline(yintercept = 1) + 
  geom_hline(yintercept = mean(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,]$accuracy_ratio_simple)),
             linetype = "dashed", colour = "grey")+
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/256,1/64,1/16,1/4,1,4,16,64,256,1024,4096,
                                16384,65536,262144),
                     limits = c(1/8, 20),
                     labels = scales::comma)+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Substitution rate")

p4 = ggplot(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7,], aes(x = as.numeric(proportion_seqd_all),
                                                              y = as.numeric(accuracy_ratio_simple),
                                                              colour = as.factor(outbreak_subrate)))+
  scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
                     labels = c(2e-04, 0.002)) +
  geom_hline(yintercept = 1) + 
  geom_hline(yintercept = mean(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7,]$accuracy_ratio_simple)),
             linetype = "dashed", colour = "grey")+
  geom_point(alpha = 0.2, size = 2) + theme_bw() +
  ggtitle(expression(R[0]*" = 1.7; simple")) +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/256,1/64,1/16,1/4,1,4,16,64,256,1024,4096,
                                16384,65536,262144),
                     limits = c(1/8, 20),
                     labels = scales::comma)+
  xlab("True proportion sequenced") + theme(axis.title.y=element_blank())+ 
  labs(colour = "Substitution rate")


ggarrange(p1,p2,p3,p4, 
          nrow = 2, ncol = 2, common.legend = T, legend = "bottom",
          labels = c("A", "B", "C", "D"))


##natural log of ratio
p5 <- hist(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple)), 
           breaks = seq(-10,15,length.out = 100))                     
p6 <- hist(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot)), 
           breaks = seq(-10,15,length.out = 100)) 
##root mean squared
p7 <- hist(sqrt(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple))^2), 
           breaks = seq(0,13,length.out = 100))                     
p8 <- hist(sqrt(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot))^2), 
           breaks = seq(0,13,length.out = 100))  


par(mfrow = c(1,2))
plot( p5, col=rgb(0,0,1,1/4), xlim=c(-3,3), 
      main = "",
      xlab = "Natural log")  # first histogram
plot( p6, col=rgb(1,0,0,1/4), xlim=c(-3,3), 
      add=T, 
      main = "",
      xlab = "")  # second
legend(x = "topright",
       legend = c("simple", "uniroot"),
       fill = c(rgb(0,0,1,1/4), rgb(1,0,0,1/4)))
abline(v = mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple)), na.rm = T), col = "blue")
abline(v = mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot)), na.rm = T), col = "red")

mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple)), na.rm = T)
mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot)), na.rm = T)

plot( p7, col=rgb(0,0,1,1/4), xlim=c(0,3), 
      main = "",
      xlab = "Root mean squared log")  # first histogram
plot( p8, col=rgb(1,0,0,1/4), xlim=c(0,3), 
      add=T, 
      main = "",
      xlab = "")  # second
legend(x = "topright",
       legend = c("simple", "uniroot"),
       fill = c(rgb(0,0,1,1/4), rgb(1,0,0,1/4)))
abline(v = sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple))^2, na.rm = T)), col = "blue")
abline(v = sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot))^2, na.rm = T)), col = "red")

sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple))^2, na.rm = T))
sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot))^2, na.rm = T))

df_accuracy_small_tips = df_accuracy_limited[as.numeric(df_accuracy_limited$no_seqs) < 20,]

mean(log(as.numeric(df_accuracy_small_tips$accuracy_ratio_simple)), na.rm = T)
mean(log(as.numeric(df_accuracy_small_tips$accuracy_ratio_uniroot)), na.rm = T)

sqrt(mean(log(as.numeric(df_accuracy_small_tips$accuracy_ratio_simple))^2, na.rm = T))
sqrt(mean(log(as.numeric(df_accuracy_small_tips$accuracy_ratio_uniroot))^2, na.rm = T))

#comparison to that 2017 method
mean_estimate = c()
ci_lower = c()
ci_upper = c()
for(p in proportions){
  mean_estimate = append(mean_estimate, 
                mean(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7 &
                                                      df_accuracy_limited$outbreak_subrate == 0.0002 &
                                                      df_accuracy_limited$input_prop == p,]$estimate_seqd_meanbranch_uniroot)))
  ci_upper = append(ci_upper, 
                         quantile(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7 &
                                                                   df_accuracy_limited$outbreak_subrate == 0.0002 &
                                                               df_accuracy_limited$input_prop == p,]$estimate_seqd_meanbranch_uniroot), probs = 0.975))
  ci_lower = append(ci_lower, 
                    quantile(as.numeric(df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7 &
                                                              df_accuracy_limited$outbreak_subrate == 0.0002 &
                                                              df_accuracy_limited$input_prop == p,]$estimate_seqd_meanbranch_uniroot), probs = 0.025))
}

df_means = as.data.frame(cbind(proportions, mean_estimate, ci_upper, ci_lower))

ggplot(df_means, aes(x = as.numeric(proportions),
                     y = as.numeric(mean_estimate)))+
  geom_abline(slope = 1, colour = "grey", linetype = "dashed") + 
  geom_point(size = 2) + theme_bw() +
  geom_errorbar(aes(ymin=ci_lower, ymax=ci_upper), colour="black", width=0) +
  ggtitle("R0 = 1.7; uniroot") +
  xlab("True proportion sequenced") + ylab("Estimated proportion sequenced")+ 
  labs(colour = "Substitution rate", shape = "R0")

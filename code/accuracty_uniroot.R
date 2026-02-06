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

# estSize_meanbranch_simple = c()
# estimate_seqd_meanbranch_simple = c()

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
                
                # estimate_meanbranch_simple = (MR / (2*mean_branchlength))^2
                # estimate_seqd_meanbranch_simple = append(estimate_seqd_meanbranch_simple, estimate_meanbranch_simple)
                # estSize_meanbranch_simple = append(estSize_meanbranch_simple, 
                #                                    tips/estimate_meanbranch_simple)
                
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

# accuracy_seqd_meanbranch_simple = log(estimate_seqd_meanbranch_simple/proportion_seqd_all)
# accuracy_ratio_simple = estimate_seqd_meanbranch_simple/proportion_seqd_all
# percent_seqd_meanbranch_simple = ((estimate_seqd_meanbranch_simple-proportion_seqd_all)/proportion_seqd_all)*100
# 

df_accuracy = data.frame(cbind(outbreak_id,
                               input_prop,
                               proportion_seqd_all,
                               estimate_seqd_meanbranch_uniroot,
                               #estimate_seqd_meanbranch_simple,
                               accuracy_seqd_meanbranch_uniroot,
                               #accuracy_seqd_meanbranch_simple,
                               percent_seqd_meanbranch_uniroot,
                               #percent_seqd_meanbranch_simple,
                               accuracy_ratio_uniroot,
                               #accuracy_ratio_simple,
                               trueSize_all,
                               outbreak_subrate,
                               outbreak_R0,
                               mean_branch_length,
                               no_seqs))

`%!in%` = Negate(`%in%`)

# to_remove = c()
# for(i in df_accuracy$outbreak_id[df_accuracy$outbreak_subrate == 0.0002]){
#   if(i %!in% df_accuracy$outbreak_id[df_accuracy$outbreak_subrate == 0.002]){
#     to_remove = append(to_remove, i)
#   }
# }
# df_accuracy = df_accuracy[df_accuracy$outbreak_id %!in% to_remove,]

df_accuracy_limited = df_accuracy[as.numeric(df_accuracy$trueSize_all) > 500,]

nrow(df_accuracy_limited[is.na(df_accuracy_limited$estimate_seqd_meanbranch_uniroot) ==T,])/
  nrow(df_accuracy)*100 #PERCENT!!!

df_accuracy_limited = na.omit(df_accuracy_limited)
#df_accuracy_limited = df_accuracy_limited[df_accuracy_limited$estimate_seqd_meanbranch_simple > 0,]

# df_accuracy1 = df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,]
# p1 = ggplot(df_accuracy1, aes(x = as.numeric(proportion_seqd_all),
#                               y = as.numeric(accuracy_ratio_uniroot),
#                               colour = as.factor(outbreak_subrate)))+
#   scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
#                      labels = c(2e-04, 0.002)) +
#   ggtitle(expression(R[0]*" = 1.05; exact method")) +
#   geom_hline(yintercept = 1) + 
#   geom_hline(yintercept = mean(as.numeric(df_accuracy1$accuracy_ratio_uniroot)),
#              linetype = "dashed", colour = "grey")+
#   geom_point(alpha = 0.5, size = 2) + theme_bw() +
#   scale_y_continuous(trans = log_trans(), 
#                      breaks = c(1/4,1/2,1,2,4),
#                      limits = c(1/4, 4),
#                      labels = scales::comma)+
#   xlab("") + ylab("Accuracy (ratio, log scaled)")+ 
#   labs(colour = "Substitution rate")
# 
# df_accuracy2 = df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7,]
# p2 = ggplot(df_accuracy2, aes(x = as.numeric(proportion_seqd_all),
#                               y = as.numeric(accuracy_ratio_uniroot),
#                               colour = as.factor(outbreak_subrate)))+
#   scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
#                      labels = c(2e-04, 0.002)) +
#   geom_hline(yintercept = 1) + 
#   geom_hline(yintercept = mean(as.numeric(df_accuracy2$accuracy_ratio_uniroot)),
#              linetype = "dashed", colour = "grey")+
#   geom_point(alpha = 0.5, size = 2) + theme_bw() +
#   ggtitle(expression(R[0]*" = 1.7; exact method")) +
#   scale_y_continuous(trans = log_trans(), 
#                      breaks = c(1/4,1/2,1,2,4),
#                      limits = c(1/4, 4),
#                      labels = scales::comma)+
#   xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
#   labs(colour = "Substitution rate")
# 
# df_accuracy3 = df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,]
# p3 = ggplot(df_accuracy3, aes(x = as.numeric(proportion_seqd_all),
#                               y = as.numeric(accuracy_ratio_simple),
#                               colour = as.factor(outbreak_subrate)))+
#   scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
#                      labels = c(2e-04, 0.002)) +
#   ggtitle(expression(R[0]*" = 1.05; simple method")) +
#   geom_hline(yintercept = 1) + 
#   geom_hline(yintercept = mean(as.numeric(df_accuracy3$accuracy_ratio_simple)),
#              linetype = "dashed", colour = "grey")+
#   geom_point(alpha = 0.5, size = 2) + theme_bw() +
#   scale_y_continuous(trans = log_trans(), 
#                      breaks = c(1/4,1/2,1,2,4),
#                      limits = c(1/4, 4),
#                      labels = scales::comma)+
#   xlab("") + theme(axis.title.y=element_blank())+ 
#   labs(colour = "Substitution rate")
# 
# df_accuracy4 = df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.7,]
# p4 = ggplot(df_accuracy4, aes(x = as.numeric(proportion_seqd_all),
#                               y = as.numeric(accuracy_ratio_simple),
#                               colour = as.factor(outbreak_subrate)))+
#   scale_color_manual(values = c("#ffcf20FF", "#219aa0FF"),
#                      labels = c(2e-04, 0.002)) +
#   geom_hline(yintercept = 1) + 
#   geom_hline(yintercept = mean(as.numeric(df_accuracy4$accuracy_ratio_simple)),
#              linetype = "dashed", colour = "grey")+
#   geom_point(alpha = 0.5, size = 2) + theme_bw() +
#   ggtitle(expression(R[0]*" = 1.7; simple method")) +
#   scale_y_continuous(trans = log_trans(), 
#                      breaks = c(1/4,1/2,1,2,4),
#                      limits = c(1/4, 4),
#                      labels = scales::comma)+
#   xlab("True proportion sequenced") + theme(axis.title.y=element_blank())+ 
#   labs(colour = "Substitution rate")
# 
# 
# ggpubr::ggarrange(p1,p3,p2,p4, 
#           nrow = 2, ncol = 2, common.legend = T, legend = "bottom",
#           labels = c("A", "B", "C", "D"))

# sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple))^2, na.rm = T))
# sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot))^2, na.rm = T))
# 
# mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple)), na.rm = T)
# mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot)), na.rm = T)
# 
# sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple[df_accuracy_limited$no_seqs < 20]))^2, na.rm = T))
# sqrt(mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot[df_accuracy_limited$no_seqs < 20]))^2, na.rm = T))
# 
# mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_simple[df_accuracy_limited$no_seqs < 20])), na.rm = T)
# mean(log(as.numeric(df_accuracy_limited$accuracy_ratio_uniroot[df_accuracy_limited$no_seqs < 20])), na.rm = T)

#sqrt(mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_simple)^2, na.rm = T))
sqrt(mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_uniroot)^2, na.rm = T))

#mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_simple), na.rm = T)
mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_uniroot), na.rm = T)

# quantile(abs(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_simple)), 
#          probs = c(0.95))
quantile(abs(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_uniroot)), 
         probs = c(0.95))

#sqrt(mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_simple[df_accuracy_limited$no_seqs < 20])^2, na.rm = T))
sqrt(mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_uniroot[df_accuracy_limited$no_seqs < 20])^2, na.rm = T))

#mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_simple[df_accuracy_limited$no_seqs < 20]), na.rm = T)
mean(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_uniroot[df_accuracy_limited$no_seqs < 20]), na.rm = T)

# quantile(abs(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_simple[df_accuracy_limited$no_seqs < 20])), 
#          probs = c(0.95))
quantile(abs(as.numeric(df_accuracy_limited$accuracy_seqd_meanbranch_uniroot[df_accuracy_limited$no_seqs < 20])), 
         probs = c(0.95))

write.csv(df_accuracy_limited, "output/accuracy_uniroot.csv", row.names = F)

accuracy = read.csv("output/accuracy_uniroot.csv")

accuracy$subrate_label[accuracy$outbreak_subrate == 0.002] = "0.002 subs/site/yr"
accuracy$R0_label[accuracy$outbreak_R0 == 1.05] = "R0 = 1.05"
accuracy$subrate_label[accuracy$outbreak_subrate == 2e-04] = "0.0002 subs/site/yr"
accuracy$R0_label[accuracy$outbreak_R0 == 1.7] = "R0 = 1.7"

ggplot(data = accuracy, aes(x = as.numeric(proportion_seqd_all), 
                            y = as.numeric(accuracy_ratio_uniroot),
                            colour = trueSize_all))+
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_point(alpha = 0.6, size = 2)+
  facet_grid(R0_label ~ subrate_label)+
  xlab("True proportion sequenced")+ ylab("Accuracy (ratio, log scaled)")+
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/4,1/2,1,2,4),
                     limits = c(1/4, 4),
                     labels = scales::comma)+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(1500, 3000, 6000, 12000),
                        name = "Outbreak size") +
  theme_bw()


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
tree_length = c()

estimate_N_uniroot = c()
estimate_p_uniroot = c()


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
                treelength = sum(mytree$edge.length)
                tree_length = append(tree_length, treelength)
                
                f = function(p, m = MR, 
                             S = tips, TL = treelength){
                  TL*sqrt(p) - m*(S-p)
                }
                
                estimate_uniroot = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
                estimate_p_uniroot = append(estimate_p_uniroot, estimate_uniroot)
                estimate_N_uniroot = append(estimate_N_uniroot, 
                                                     tips/estimate_uniroot)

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

accuracy_p_uniroot = log(estimate_p_uniroot/proportion_seqd_all)
accuracy_ratio_uniroot = estimate_p_uniroot/proportion_seqd_all
percent_p_uniroot = ((estimate_p_uniroot-proportion_seqd_all)/proportion_seqd_all)*100


df_accuracy = data.frame(cbind(outbreak_id,
                               input_prop,
                               proportion_seqd_all,
                               estimate_N_uniroot,
                               estimate_p_uniroot,
                               accuracy_p_uniroot,
                               percent_p_uniroot,
                               accuracy_ratio_uniroot,
                               trueSize_all,
                               outbreak_subrate,
                               outbreak_R0,
                               tree_length,
                               no_seqs))

`%!in%` = Negate(`%in%`)


write.csv(df_accuracy, "output/accuracy_uniroot.csv", row.names = F)

accuracy = read.csv("output/accuracy.csv")

df_accuracy_limited = df_accuracy[as.numeric(df_accuracy$trueSize_all) > 500,]

nrow(df_accuracy_limited[is.na(df_accuracy_limited$estimate_seqd_meanbranch_uniroot) ==T,])/
  nrow(df_accuracy)*100 #PERCENT!!!

df_accuracy_limited = na.omit(df_accuracy_limited)

sqrt(mean(as.numeric(df_accuracy_limited$accuracy_p_uniroot)^2, na.rm = T))
mean(as.numeric(df_accuracy_limited$accuracy_p_uniroot), na.rm = T)
quantile(abs(as.numeric(df_accuracy_limited$accuracy_p_uniroot)), 
         probs = c(0.95))

sqrt(mean(as.numeric(df_accuracy_limited$
                       accuracy_p_uniroot[df_accuracy_limited$outbreak_R0 == 1.05])^2, 
          na.rm = T))
mean(as.numeric(df_accuracy_limited$
                  accuracy_p_uniroot[df_accuracy_limited$outbreak_R0 == 1.05]), na.rm = T)
quantile(abs(as.numeric(df_accuracy_limited$
                          accuracy_p_uniroot[df_accuracy_limited$outbreak_R0 == 1.05])), 
         probs = c(0.95))

sqrt(mean(as.numeric(df_accuracy_limited$
                       accuracy_p_uniroot[df_accuracy_limited$outbreak_R0 == 1.7])^2, 
          na.rm = T))
mean(as.numeric(df_accuracy_limited$
                  accuracy_p_uniroot[df_accuracy_limited$outbreak_R0 == 1.7]), na.rm = T)
quantile(abs(as.numeric(df_accuracy_limited$
                          accuracy_p_uniroot[df_accuracy_limited$outbreak_R0 == 1.7])), 
         probs = c(0.95))

df_accuracy_limited$subrate_label[df_accuracy_limited$outbreak_subrate == 0.002] = "0.002 subs/site/yr"
df_accuracy_limited$R0_label[df_accuracy_limited$outbreak_R0 == 1.05] = "R0 = 1.05"
df_accuracy_limited$subrate_label[df_accuracy_limited$outbreak_subrate == 2e-04] = "0.0002 subs/site/yr"
df_accuracy_limited$R0_label[df_accuracy_limited$outbreak_R0 == 1.7] = "R0 = 1.7"

ggplot(data = df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all), 
                            y = as.numeric(accuracy_ratio_uniroot),
                            colour = as.numeric(trueSize_all)))+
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

#the old data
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


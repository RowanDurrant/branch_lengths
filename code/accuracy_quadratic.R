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

estimate_N = c()
estimate_p = c()


outbreak_R0 = c()
outbreak_subrate = c()
outbreak_id = c()
no_seqs = c()

est_p <- function(mu, Tp, S){
  rho <- (-Tp + sqrt(Tp^2+4*mu^2*S))/(2*mu)
  return (rho^2)
}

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
              
              estimate = est_p(MR, treelength, tips)
              
              estimate_p = append(estimate_p, estimate)
              estimate_N = append(estimate_N, 
                                          tips/estimate)
              
              outbreak_subrate = append(outbreak_subrate, perTimeRate)
              outbreak_R0 = append(outbreak_R0, r)
              print(estimate)
            }
          }
        }
      }
    }
  }
}

accuracy_p = log(estimate_p/proportion_seqd_all)
accuracy_ratio = estimate_p/proportion_seqd_all
percent_p = ((estimate_p-proportion_seqd_all)/proportion_seqd_all)*100


df_accuracy = data.frame(cbind(outbreak_id,
                               input_prop,
                               proportion_seqd_all,
                               estimate_N,
                               estimate_p,
                               accuracy_p,
                               percent_p,
                               accuracy_ratio,
                               trueSize_all,
                               outbreak_subrate,
                               outbreak_R0,
                               tree_length,
                               no_seqs))

`%!in%` = Negate(`%in%`)


#write.csv(df_accuracy, "output/accuracy_quadratic.csv", row.names = F)

accuracy = read.csv("output/accuracy.csv")

df_accuracy_limited = df_accuracy[as.numeric(df_accuracy$trueSize_all) > 500,]

nrow(df_accuracy_limited[is.na(df_accuracy_limited$estimate_seqd_meanbranch) ==T,])/
  nrow(df_accuracy)*100 #PERCENT!!!

df_accuracy_limited = na.omit(df_accuracy_limited)

sqrt(mean(as.numeric(df_accuracy_limited$accuracy_p)^2, na.rm = T))
mean(as.numeric(df_accuracy_limited$accuracy_p), na.rm = T)
quantile(abs(as.numeric(df_accuracy_limited$accuracy_p)), 
         probs = c(0.95))

sqrt(mean(as.numeric(df_accuracy_limited$
                       accuracy_p[df_accuracy_limited$outbreak_R0 == 1.05])^2, 
          na.rm = T))
mean(as.numeric(df_accuracy_limited$
                  accuracy_p[df_accuracy_limited$outbreak_R0 == 1.05]), na.rm = T)
quantile(abs(as.numeric(df_accuracy_limited$
                          accuracy_p[df_accuracy_limited$outbreak_R0 == 1.05])), 
         probs = c(0.95))

sqrt(mean(as.numeric(df_accuracy_limited$
                       accuracy_p[df_accuracy_limited$outbreak_R0 == 1.7])^2, 
          na.rm = T))
mean(as.numeric(df_accuracy_limited$
                  accuracy_p[df_accuracy_limited$outbreak_R0 == 1.7]), na.rm = T)
quantile(abs(as.numeric(df_accuracy_limited$
                          accuracy_p[df_accuracy_limited$outbreak_R0 == 1.7])), 
         probs = c(0.95))

df_accuracy_limited$subrate_label[df_accuracy_limited$outbreak_subrate == 0.002] = "0.002 subs/site/yr"
df_accuracy_limited$R0_label[df_accuracy_limited$outbreak_R0 == 1.05] = "R0 = 1.05"
df_accuracy_limited$subrate_label[df_accuracy_limited$outbreak_subrate == 2e-04] = "0.0002 subs/site/yr"
df_accuracy_limited$R0_label[df_accuracy_limited$outbreak_R0 == 1.7] = "R0 = 1.7"

ggplot(data = df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all), 
                                       y = as.numeric(accuracy_ratio),
                                       colour = as.numeric(trueSize_all)))+
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_point(alpha = 0.6, size = 2)+
  facet_grid(R0_label ~ subrate_label)+
  xlab("True proportion sequenced")+ ylab("Accuracy (ratio, log scaled)")+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/3, 1/2,1/1.5,1/1.25,1,1.25,1.5,2,3),
                     limits = c(1/3, 3),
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


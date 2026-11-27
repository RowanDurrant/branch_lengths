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
seeds = 1:500
reps = 10

#variables
perTimeRates = c(2*10^-3, 2*10^-4) #subs/site/year
R0s = c(1.05, 1.7)
dispersion = 1.33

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

for(rep in 1:reps){
  for(r in R0s){
    for(g in seeds){
      for(perTimeRate in perTimeRates){
        if(file.exists(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".fasta.treefile"))){
          epidata = read.csv(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".csv"))
          
          MR = perTimeRate * mean(epidata$transD - epidata$infD)/365
          
          full_tree = read.tree(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".fasta.treefile"))
          
          for(proportion in proportions){ 
  
            subsample = sample(full_tree$tip.label, round(proportion*length(full_tree$tip.label)))
            mytree = keep.tip(full_tree, subsample)
            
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

accuracy_p = log(estimate_p/proportion_seqd_all)
accuracy_ratio = estimate_p/proportion_seqd_all
percent_p = ((estimate_p-proportion_seqd_all)/proportion_seqd_all)*100

accuracy_N = log(estimate_N/trueSize_all)
accuracy_ratio_N = estimate_N/trueSize_all
percent_N = ((estimate_N-trueSize_all)/trueSize_all)*100

df_accuracy = data.frame(cbind(outbreak_id,
                               input_prop,
                               proportion_seqd_all,
                               estimate_N,
                               estimate_p,
                               accuracy_p,
                               percent_p,
                               accuracy_ratio,
                               estimate_N,
                               accuracy_N,
                               percent_N,
                               accuracy_ratio_N,
                               trueSize_all,
                               outbreak_subrate,
                               outbreak_R0,
                               tree_length,
                               no_seqs))

`%!in%` = Negate(`%in%`)

df_accuracy_limited = df_accuracy[as.numeric(df_accuracy$trueSize_all) > 500,]

#write.csv(df_accuracy_limited, "output/accuracy_quadratic2.csv", row.names = F)

df_accuracy_limited = read.csv("output/accuracy_quadratic2.csv")

length(unique(df_accuracy_limited$outbreak_id[df_accuracy_limited$outbreak_R0 == 1.05]))
length(unique(df_accuracy_limited$outbreak_id[df_accuracy_limited$outbreak_R0 == 1.7]))

min(as.numeric(df_accuracy_limited$trueSize_all))
max(as.numeric(df_accuracy_limited$trueSize_all))

#R0 = 1.05, subrate = 0.0002
quantile((as.numeric(df_accuracy_limited$
                       accuracy_N[df_accuracy_limited$outbreak_R0 == 1.05 &
                                    df_accuracy_limited$outbreak_subrate == 0.0002])),
         probs = c(0.025,0.975))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.05 &
                                              df_accuracy_limited$outbreak_subrate == 0.0002]),
                    probs = c(0.025)))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.05 &
                                              df_accuracy_limited$outbreak_subrate == 0.0002]),
                    probs = c(0.975)))

#R0 = 1.05, subrate = 0.002
quantile((as.numeric(df_accuracy_limited$
                       accuracy_N[df_accuracy_limited$outbreak_R0 == 1.05 &
                                    df_accuracy_limited$outbreak_subrate == 0.002])),
         probs = c(0.025,0.975))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.05 &
                                              df_accuracy_limited$outbreak_subrate == 0.002]),
                    probs = c(0.025)))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.05 &
                                              df_accuracy_limited$outbreak_subrate == 0.002]),
                    probs = c(0.975)))

#R0 = 1.7, subrate = 0.0002
quantile((as.numeric(df_accuracy_limited$
                       accuracy_N[df_accuracy_limited$outbreak_R0 == 1.7 &
                                    df_accuracy_limited$outbreak_subrate == 0.0002])),
         probs = c(0.025,0.975))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.7 &
                                              df_accuracy_limited$outbreak_subrate == 0.0002]),
                    probs = c(0.025)))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.7 &
                                              df_accuracy_limited$outbreak_subrate == 0.0002]),
                    probs = c(0.975)))

#R0 = 1.7, subrate = 0.002
quantile((as.numeric(df_accuracy_limited$
                       accuracy_N[df_accuracy_limited$outbreak_R0 == 1.7 &
                                    df_accuracy_limited$outbreak_subrate == 0.002])),
         probs = c(0.025,0.975))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.7 &
                                              df_accuracy_limited$outbreak_subrate == 0.002]),
                    probs = c(0.025)))
1000 * exp(quantile(as.numeric(df_accuracy_limited$
                                 accuracy_N[df_accuracy_limited$outbreak_R0 == 1.7 &
                                              df_accuracy_limited$outbreak_subrate == 0.002]),
                    probs = c(0.975)))


# 


df_accuracy_limited$subrate_label[df_accuracy_limited$outbreak_subrate == 0.002] = "0.002 subs/site/yr"
df_accuracy_limited$R0_label[df_accuracy_limited$outbreak_R0 == 1.05] = "R0 = 1.05"
df_accuracy_limited$subrate_label[df_accuracy_limited$outbreak_subrate == 2e-04] = "0.0002 subs/site/yr"
df_accuracy_limited$R0_label[df_accuracy_limited$outbreak_R0 == 1.7] = "R0 = 1.7"

# ggplot(data = df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all), 
#                                        y = as.numeric(accuracy_ratio),
#                                        colour = as.numeric(trueSize_all)))+
#   geom_hline(yintercept = 1, linetype = "dashed") + 
#   geom_point(alpha = 0.6, size = 2)+
#   facet_grid(R0_label ~ subrate_label)+
#   xlab("True proportion sequenced")+ ylab("Estimate ratio (log scaled)")+
#   scale_y_continuous(trans = log_trans(),
#                      breaks = c(1/4, 1/2,1,2,4, 8),
#                      #limits = c(1/3, 2.3),
#                      labels = scales::comma)+
#   scale_color_viridis_c(trans = "log10", direction = -1,
#                         breaks = c(0,750, 1500, 3000, 6000, 12000),
#                         name = "Outbreak size") +
#   theme_bw()

p1 = ggplot(data = df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all), 
                                       y = as.numeric(accuracy_ratio_N),
                                       colour = as.numeric(trueSize_all)))+
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_point(alpha = 0.6, size = 2)+
  facet_grid(R0_label ~ subrate_label)+
  xlab("True proportion sequenced")+ ylab("Outbreak size estimate ratio (log scaled)")+
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/16,1/8,1/4, 1/2,1,2,4, 8),
                     #limits = c(1/3, 2.3),
                     labels = scales::comma)+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(0,750, 1500, 3000, 6000, 12000),
                        name = "Outbreak size") +
  theme_bw()

ggplot(data = df_accuracy_limited, aes(x = as.numeric(trueSize_all), 
                                       y = as.numeric(estimate_N),
                                       colour = as.numeric(proportion_seqd_all)))+
  geom_abline(slope=1, linetype = "dashed") + 
  geom_point(alpha = 0.6, size = 2)+
  ylim(0,6000)+ xlim(0,6000)+
  facet_grid(R0_label ~ subrate_label)+
  xlab("True outbreak size")+ ylab("Estimated outbreak size")+
  theme_bw()

p2 = ggplot(data = df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all), 
                                       y = as.numeric(estimate_p),
                                       colour = as.numeric(trueSize_all)))+
  geom_abline(slope=1, linetype = "dashed") + 
  geom_point(alpha = 0.6, size = 2)+
  ylim(0,1.2)+ xlim(0,1)+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(0,750, 1500, 3000, 6000, 12000),
                        name = "Outbreak size") +
  facet_grid(R0_label ~ subrate_label)+
  xlab("True proportion sequenced")+ ylab("Estimated proportion sequenced")+
  theme_bw()


ggplot(data = df_accuracy_limited[df_accuracy_limited$outbreak_R0 == 1.05,], 
       aes(x = as.numeric(proportion_seqd_all), 
                                       y = as.numeric(estimate_p),
                                       colour = as.numeric(trueSize_all)))+
  geom_abline(slope=1, linetype = "dashed") + 
  geom_point(alpha = 0.6, size = 2)+
  ylim(0,1.2)+ xlim(0,1)+
  scale_color_viridis_c(direction = -1,
                        breaks = c(600, 800, 1000, 1200, 1400, 1600, 1800, 2000),
                        name = "Outbreak size") +
  facet_grid(R0_label ~ subrate_label)+
  xlab("True proportion sequenced")+ ylab("Estimated proportion sequenced")+
  theme_bw()

ggarrange(p1,p2, common.legend = T, legend = "bottom", labels = "AUTO")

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
perTimeRate = 2*10^-4 #subs/site/year
r = 1.7
years_from_start = c(1,2,3)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()
mean_branch_length = c()

estSize_meanbranch_uniroot = c()
estimate_seqd_meanbranch_uniroot = c()

estSize_meanbranch_simple = c()
estimate_seqd_meanbranch_simple = c()

outbreak_year = c()
outbreak_id = c()
no_seqs = c()

for(k in seeds){
    for(g in branches){
        if(file.exists(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))){
          epidata = read.csv(paste0("output/simulation_output/simFullCases_perTime_",r,"_",k,"_",perTimeRate,"_",g,".csv"))
          
          MR = perTimeRate * mean(epidata$transD - epidata$infD)/365
          
          for(proportion in proportions){ 
            for(year in years_from_start){
              if(file.exists(paste0("output/time_biased_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,"_",year,".fasta.treefile"))){
                
                mytree = read.tree(paste0("output/time_biased_trees/simSubsampled_",r,"_",k,"_",perTimeRate,"_",g,"_",proportion,"_",year,".fasta.treefile"))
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
                
                outbreak_year = append(outbreak_year, year)
                tips = append(tips, tips)
                
                print(paste0(r,"_",k,"_",perTimeRate,"_",g,"_", year))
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
                               estimate_seqd_meanbranch_simple,
                               accuracy_seqd_meanbranch_uniroot,
                               accuracy_seqd_meanbranch_simple,
                               percent_seqd_meanbranch_uniroot,
                               percent_seqd_meanbranch_simple,
                               accuracy_ratio_uniroot,
                               accuracy_ratio_simple,
                               trueSize_all,
                               outbreak_year,
                               mean_branch_length,
                               no_seqs))



df_accuracy_limited = na.omit(df_accuracy)
df_accuracy_limited = df_accuracy_limited[as.numeric(df_accuracy_limited$trueSize_all) > 500,]

p1 = ggplot(df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all),
             y = as.numeric(accuracy_ratio_uniroot),
             colour = as.factor(outbreak_year)))+
  scale_color_viridis_d()+
  geom_hline(yintercept = 1) + 
  geom_point(alpha = 0.6, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/4,1/2,1,2,4,8,16,32,64),
                     limits = c(1/4, 40),
                     labels = scales::comma
  )+
  xlab("True proportion sequenced") + ylab("Accuracy (ratio, log scaled)")+ 
  labs(colour = "Sequencing delay (years)")+
  theme(legend.position = "bottom")

p1

write.csv(df_accuracy_limited, "output/accuracy_time_biased.csv")

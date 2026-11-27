#this script tests how accurate the equation is at estimating proportion seq'd
library(ggplot2)
library(ggpubr)
library(ape)
library(scales)
set.seed(78356)

est_p <- function(mu, Tp, S){
  rho <- (-Tp + sqrt(Tp^2+4*mu^2*S))/(2*mu)
  return (rho^2)
}

#how many different proportions of cases to sequence 
proportions = c(0.01, 0.02, 0.05, 0.07, 0.1,
                0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
                0.6, 0.7, 0.8, 0.9)

#which simulated outbreaks to use
seeds = 1:500
reps = 5
#variables
perTimeRate = 2*10^-4 #subs/site/year
r = 1.05
dispersion = 1.33
years_from_start = c(0.5, 1, 2, 3)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()
tree_length = c()

estSize = c()
estimate_seqd = c()

outbreak_year = c()
outbreak_id = c()
no_seqs = c()

for(k in 1:reps){
  for(g in seeds){
    if(file.exists(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".csv"))){
      epidata = read.csv(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".csv"))
      print(nrow(epidata))
      
      hist(epidata$infD, breaks = 100)
      if(max(epidata$transD) > 365*4){
        MR = perTimeRate * mean(epidata$transD - epidata$infD)/365
        
        full_tree = read.tree(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".fasta.treefile"))
        
        for(proportion in proportions){
          
          for(year in years_from_start){
            
            cases_post_year = epidata$caseID[epidata$transD >= year*365]
            subsample = sample(cases_post_year, round(proportion*length(cases_post_year)))
            
            if(length(subsample) >= 5){
              mytree = keep.tip(full_tree, subsample)
              
              tips = length(mytree$tip.label)
              no_seqs = append(no_seqs, tips)
              outbreak_id = append(outbreak_id, paste0(r,"_",g))
              trueSize_all = append(trueSize_all, nrow(epidata))
              proportion_seqd_all = append(proportion_seqd_all, tips/nrow(epidata))
              treelength = sum(mytree$edge.length)
              tree_length = append(tree_length, treelength)
              
              estimate = est_p(MR, treelength, tips)
              estimate_seqd = append(estimate_seqd, estimate)
              estSize = append(estSize, tips/estimate)
              
              outbreak_year = append(outbreak_year, year)
              tips = append(tips, tips)
              
              print(paste0(r,"_",k,"_",perTimeRate,"_",g,"_", year))
            }
            
          }
          
        }
      }
    }
  }
}

accuracy_seqd = log(estimate/proportion_seqd_all)
accuracy_ratio = estimate_seqd/proportion_seqd_all
accuracy_percent = ((estimate-proportion_seqd_all)/proportion_seqd_all)*100

accuracy_N = log(estSize/trueSize_all)
accuracy_ratio_N = estSize/trueSize_all
percent_N = ((estSize-trueSize_all)/trueSize_all)*100

df_accuracy = data.frame(cbind(outbreak_id,
                               proportion_seqd_all,
                               accuracy_seqd,
                               accuracy_percent,
                               accuracy_ratio,
                               estSize,
                               accuracy_N,
                               percent_N,
                               accuracy_ratio_N,
                               trueSize_all,
                               outbreak_year,
                               tree_length,
                               no_seqs))



df_accuracy_limited = na.omit(df_accuracy)
df_accuracy_limited = df_accuracy_limited[as.numeric(df_accuracy_limited$trueSize_all) > 500,]

p1 = ggplot(df_accuracy_limited, aes(x = outbreak_year,
                                     y = as.numeric(accuracy_ratio_N)))+
  geom_hline(yintercept = 1) + 
  geom_boxplot(outlier.size = 0)+
  scale_color_viridis_c()+
  geom_jitter(aes(colour = as.numeric(proportion_seqd_all)),
              width = 0.3, alpha = 0.5, size = 2, stroke = 0) + 
    theme_bw() +
  scale_y_continuous(trans = log_trans(), 
                     breaks = c(1/64,1/32,1/16,1/8,1/4,1/2,1,2,4),
                     #limits = c(1/4, 40),
                     labels = scales::comma
  )+
  xlab("Sequencing delay (years)") + 
  ylab("Outbreak size estimate ratio (log scaled)")+ 
  labs(colour = "True proportion sequenced")+
  theme(legend.position = "bottom")

p1

write.csv(df_accuracy_limited, "output/accuracy_time_biased2.csv")

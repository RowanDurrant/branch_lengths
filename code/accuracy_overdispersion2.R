#this script tests how accurate the equation is at estimating proportion seq'd
library(ggplot2)
library(ggpubr)
library(ape)
library(scales)
library(egg)
set.seed(745)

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
reps = 10

#variables
R0s = c(1.05,1.7)
perTimeRate = 2e-04
nbinom_sizes = c(0.25,0.5,1,1.33,2)

#set up vectors for df
trueSize_all = c()
proportion_seqd_all = c()
tree_length = c()

estSize = c()
estimate_seqd = c()

nbinom_size = c()
outbreak_id = c()
no_seqs = c()
outbreak_R0 = c()

for(rep in 1:reps){
  for(r in R0s){
    for(g in seeds){
      for(dispersion in nbinom_sizes){
    if(file.exists(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".csv"))){
      epidata = read.csv(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".csv"))
      
      MR = perTimeRate * mean(epidata$transD - epidata$infD)/365
      
      full_tree = read.tree(paste0("output/rabies_alt/rabies_",r,"_",dispersion,"_",perTimeRate,"_",g,".fasta.treefile"))
      
      for(proportion in proportions){ 
        
        subsample = sample(full_tree$tip.label, round(proportion*length(full_tree$tip.label)))
        mytree = keep.tip(full_tree, subsample)
          
          tips = length(mytree$tip.label)
          no_seqs = append(no_seqs, tips)
          outbreak_id = append(outbreak_id, paste0(r,"_",dispersion))
          trueSize_all = append(trueSize_all, nrow(epidata))
          proportion_seqd_all = append(proportion_seqd_all, tips/nrow(epidata))
          treelength = sum(mytree$edge.length)
          tree_length = append(tree_length, treelength)
          
          estimate = est_p(MR, treelength, tips)
          estimate_seqd = append(estimate_seqd, estimate)
          estSize = append(estSize, tips/estimate)
          nbinom_size = append(nbinom_size, dispersion)
          outbreak_R0 = append(outbreak_R0, r)
          
          print(paste0(r,"_",perTimeRate,"_", dispersion))
        }
      }
      
    }    
    
  }
  
  }
}

accuracy_seqd = log(estimate_seqd/proportion_seqd_all)
accuracy_ratio = estimate_seqd/proportion_seqd_all
accuracy_ratio_N = (no_seqs/estimate_seqd)/trueSize_all
accuracy_percent = ((estimate_seqd-proportion_seqd_all)/proportion_seqd_all)*100

df_accuracy = data.frame(cbind(outbreak_id,
                               proportion_seqd_all,
                               estimate_seqd,
                               accuracy_ratio_N,
                               accuracy_seqd,
                               accuracy_percent,
                               accuracy_ratio,
                               trueSize_all,
                               nbinom_size,
                               tree_length,
                               no_seqs,
                               outbreak_R0))



df_accuracy_limited = na.omit(df_accuracy)
df_accuracy_limited = df_accuracy_limited[as.numeric(df_accuracy_limited$trueSize_all) > 500,]

df_accuracy_limited$nbinom_lab = NA
df_accuracy_limited$nbinom_lab[df_accuracy_limited$nbinom_size == 0.25] = "κ = 4"
df_accuracy_limited$nbinom_lab[df_accuracy_limited$nbinom_size == 0.5] = "κ = 2"
df_accuracy_limited$nbinom_lab[df_accuracy_limited$nbinom_size == 1] = "κ = 1"
df_accuracy_limited$nbinom_lab[df_accuracy_limited$nbinom_size == 1.33] = "κ = 0.75"
df_accuracy_limited$nbinom_lab[df_accuracy_limited$nbinom_size == 2] = "κ = 0.5"

df_accuracy_limited$R0_lab = NA
df_accuracy_limited$R0_lab[df_accuracy_limited$outbreak_R0 == 1.05] = "R0 = 1.05"
df_accuracy_limited$R0_lab[df_accuracy_limited$outbreak_R0 == 1.7] = "R0 = 1.7"

# dat <- data.frame(offspring = 0:10,
#                   cond = factor(rep(c("4","2","1","0.5"), each=11)), 
#                   rating = c(dnbinom(0:10, size = 0.25, mu = 1.7),
#                              dnbinom(0:10, size = 0.5, mu = 1.7),
#                              dnbinom(0:10, size = 1, mu = 1.7),
#                              dnbinom(0:10, size = 2, mu = 1.7)))

# p3 = ggplot(dat, aes(x=offspring, y = rating, colour = cond)) +
#   geom_line()+
#   geom_point()+
#   scale_colour_viridis_d(name = "Overdispersion")+
#   theme_bw()+
#   xlab("No. secondary cases")+
#   ylab("Density")+
#   theme(legend.position = "bottom")

df_accuracy_limited$nbinom_size = 1/as.numeric(df_accuracy_limited$nbinom_size)

p2 = ggplot(df_accuracy_limited, aes(x = as.numeric(proportion_seqd_all),
                                     y = as.numeric(accuracy_ratio_N),
                                     colour = as.numeric(trueSize_all)))+
  scale_color_viridis_c(trans = "log10", direction = -1,
                        breaks = c(0,750, 1500, 3000, 6000, 12000),
                        name = "Outbreak size")+
  geom_hline(yintercept = 1, linetype = "dashed") + 
  geom_point(alpha = 0.2, stroke = 0, size = 2) + theme_bw() +
  scale_y_continuous(trans = log_trans(),
                     breaks = c(1/32,1/16,1/8,1/4,1/2,1,2,4,8,16),
                     labels = scales::comma
  )+
  facet_grid(R0_lab ~ nbinom_lab)+
  xlab("True proportion sequenced") + ylab("Outbreak size estimate ratio (log scaled)")+
  theme(legend.position = "bottom")

p2

ggpubr::ggarrange(p3,p2, labels = "AUTO", common.legend = T, legend = "bottom")


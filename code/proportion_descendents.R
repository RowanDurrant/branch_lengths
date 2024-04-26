#this script plots mean branch length against proportion of cases sequenced
library(ggplot2)
library(viridis)
library(ape)
library(dplyr)
library(ggpubr)

#how many different proportions of cases to sequence
proportions = c(0.01,
                0.02,
                0.05,
                0.07,
                0.1,
                0.15,
                0.2,
                0.25,
                0.3,
                0.4,
                0.5,
                0.6,
                0.7,
                0.8,
                0.9)

#which simulated outbreaks to use
seeds = 1
branches = 1:273

#variables
perTimeRates = c(2 * 10 ^ -4) #subs/site/year
R0s = c(1.05, 1.7)

#set up vectors for df
mean_branchlength = c()
var_branchlength = c()
proportion_seqd = c()
outbreak_size = c()
outbreak_R0 = c()
outbreak_subrate = c()
prop_seq_child = c()
prop_seq_parent = c()
prop_seq_descendent = c()
prop_int_ext = c()

for (k in seeds) {
  for (r in R0s) {
    for (g in branches) {
      for (perTimeRate in perTimeRates) {
        if (file.exists(
          paste0(
            "output/simulation_output/simFullCases_perTime_",
            r,
            "_",
            k,
            "_",
            perTimeRate,
            "_",
            g,
            ".csv"
          )
        )) {
          epidata = read.csv(
            paste0(
              "output/simulation_output/simFullCases_perTime_",
              r,
              "_",
              k,
              "_",
              perTimeRate,
              "_",
              g,
              ".csv"
            )
          )
          
          for (proportion in proportions) {
            if (file.exists(
              paste0(
                "output/simulation_trees/simSubsampled_",
                r,
                "_",
                k,
                "_",
                perTimeRate,
                "_",
                g,
                "_",
                proportion,
                ".fasta.treefile"
              )
            )) {
              mytree = read.tree(
                paste0(
                  "output/simulation_trees/simSubsampled_",
                  r,
                  "_",
                  k,
                  "_",
                  perTimeRate,
                  "_",
                  g,
                  "_",
                  proportion,
                  ".fasta.treefile"
                )
              )
              
              any_descendent = c()
              
              for (j in mytree$tip.label) {
                has_descendent = 0
                descendents = epidata$caseID[epidata$parentID == j]
                if (length(descendents) > 0) {
                  while (length(descendents) > 0) {
                    if (any(descendents %in% mytree$tip.label)) {
                      has_descendent = 1
                      any_descendent = append(any_descendent, 1)
                      break()
                    }
                    else{
                      new_descendents = c()
                      for (l in descendents) {
                        new_descendents = append(new_descendents,
                                                 epidata$caseID[epidata$parentID == l])
                      }
                      descendents = new_descendents
                    }
                    if (length(descendents) == 0) {
                      any_descendent = append(any_descendent, 0)
                    }
                  }

                }
                else{
                  any_descendent = append(any_descendent, 0)
                }

              }
              
              prop_int_ext = append(prop_int_ext, 
                                    mean(mytree$edge.length[mytree$edge[,2] > Ntip(mytree)])/
                                      mean(mytree$edge.length[mytree$edge[,2] <= Ntip(mytree)]))
              
              prop_seq_descendent = append(prop_seq_descendent, mean(any_descendent))
              mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
              proportion_seqd = append(proportion_seqd, (length(mytree$tip.label) /
                                                           nrow(epidata)))
              outbreak_size = append(outbreak_size, nrow(epidata))
              outbreak_subrate = append(outbreak_subrate, perTimeRate)
              outbreak_R0 = append(outbreak_R0, r)
              
            }
          }
        }
      }
    }
  }
}

df_curve = data.frame(
  cbind(
    proportion_seqd,
    mean_branchlength,
    outbreak_size,
    outbreak_subrate,
    outbreak_R0,
    prop_seq_descendent,
    prop_int_ext
  )
)
df_curve = mutate_all(df_curve, function(x)
  as.numeric(as.character(x)))

ggplot(data = df_curve,
       aes(x = proportion_seqd, y = prop_seq_descendent, colour = as.factor(outbreak_R0))) +
  geom_point() +
  ylab("Proportion of sequenced cases with a sequenced descendent") +
  xlab("Proportion of cases sequenced") +
  labs(colour = "Outbreak R0") +
  scale_color_viridis_d() +
  theme_bw() 

# ggplot(data = df_curve,
#        aes(x = proportion_seqd, y = prop_int_ext, colour = outbreak_R0)) +
#   geom_point() +
#   ylab("Ratio internal:external branch lengths") +
#   xlab("Proportion of cases sequenced") +
#   labs(colour = "Outbreak size") +
#   scale_color_viridis_c() +
#   theme_bw()

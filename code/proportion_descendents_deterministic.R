#this script plots mean branch length against proportion of cases sequenced
library(ggplot2)
library(viridis)
library(ape)
library(dplyr)
library(ggpubr)

prop_seq_child = c()
prop_seq_parent = c()
prop_seq_descendent = c()
prop_int_ext = c()
proportion_seqd = c()

cases_0_descendent = c()
cases_1_descendent = c()
cases_2_plus_descendent = c()

          epidata = read.csv(
              "output/deterministic/116_cases.csv"
            )

          
for (p in 116:2) {
            if (file.exists(
              paste0(
                "output/deterministic/",
                p,
                "_cases.fasta.treefile"
              )
            )) {
              mytree = read.tree(
                paste0(
                  "output/deterministic/",
                  p,
                  "_cases.fasta.treefile"
                )
              )
              
              any_descendent = c()
              case = c()
              for (j in mytree$tip.label) {
                has_descendent = 0
                descendents = epidata$caseID[epidata$parentID == j]
                if (length(descendents) > 0) {
                  while (length(descendents) > 0) {
                    if (any(descendents %in% mytree$tip.label)) {
                      has_descendent = 1
                      any_descendent = append(any_descendent, 1)
                      if(length(descendents %in% mytree$tip.label) > 1){
                        case = append(case, "2+")
                      }else{case = append(case, "1")}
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
                      case = append(case, "0")
                    }
                  }
                  
                }
                else{
                  any_descendent = append(any_descendent, 0)
                  case = append(case, "0")
                }
                
              }
              
              prop_int_ext = append(prop_int_ext, 
                                    mean(mytree$edge.length[mytree$edge[,2] > Ntip(mytree)])/
                                      mean(mytree$edge.length[mytree$edge[,2] <= Ntip(mytree)]))
              
              cases_1_descendent = append(cases_1_descendent, length(case[case == "1"]))
              cases_0_descendent = append(cases_0_descendent, length(case[case == "0"]))
              cases_2_plus_descendent = append(cases_2_plus_descendent, length(case[case == "2+"]))
              
              prop_seq_descendent = append(prop_seq_descendent, mean(any_descendent))
              mean_branchlength = append(mean_branchlength, mean(mytree$edge.length))
              proportion_seqd = append(proportion_seqd, p)
              print(p)
              
            }
          }


df_curve = data.frame(
  cbind(
    proportion_seqd,
    prop_seq_descendent,
    prop_int_ext
  )
)
df_curve = mutate_all(df_curve, function(x)
  as.numeric(as.character(x)))

ggplot(data = df_curve,
       aes(x = proportion_seqd, y = prop_seq_descendent)) +
  geom_point() +
  ylab("Proportion of sequenced cases with a sequenced descendent") +
  xlab("No. cases sequenced (of 116)") +
  labs(colour = "Outbreak size") +
  scale_color_viridis_c() +
  theme_bw() 

plot(cases_0_descendent/(cases_0_descendent+cases_1_descendent+cases_2_plus_descendent) 
     ~ proportion_seqd, ylim = c(0,1),
     ylab = "Prob. case has N descendants",
     xlab = "No. cases sequenced")
points(cases_1_descendent/(cases_0_descendent+cases_1_descendent+cases_2_plus_descendent)
       ~ proportion_seqd, col = "red")
points(cases_2_plus_descendent/(cases_0_descendent+cases_1_descendent+cases_2_plus_descendent)
       ~ proportion_seqd, col = "blue")
legend(95, 1, legend=c("no descendants", "1 descendant", "2+ descendants"),
       col=c("black","red", "blue"), pch = 1)

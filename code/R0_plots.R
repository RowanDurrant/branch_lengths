library(ape)
library(ggplot2)
`%!in%` = Negate(`%in%`)

#deterministic
R0s = c(1.05,1.2,1.5,1.7,2,3,4,5,6)
reps = 10

tips = c()
treelength = c()
meanlength = c()
r0 = c()
d_0 = c()

for(j in 1:length(R0s)){
  if(file.exists(paste0("output/deterministic/deterministic_",R0s[j],".fasta.treefile"))){
      tree = read.tree(paste0("output/deterministic/deterministic_",R0s[j],".fasta.treefile"))
      meta = read.csv(paste0("output/deterministic/deterministic_",R0s[j],".csv"))
      tips = append(tips, Ntip(tree))
      d_0_init = length(meta$caseID[meta$caseID %!in% meta$parentID])/nrow(meta)
      d_0 = append(d_0, d_0_init)
      n = Ntip(tree)
      treelength = append(treelength, sum(tree$edge.length))
      meanlength = append(meanlength, mean(tree$edge.length))
      r0 = append(r0, R0s[j])
      for(i in 1:length(5:n)){
        to_remove = sample(tree$tip.label,1)
        tree = drop.tip(tree, to_remove)
        r0 = append(r0, R0s[j])
        d_0 = append(d_0, d_0_init)
        tips = append(tips, Ntip(tree))
        treelength = append(treelength, sum(tree$edge.length))
        meanlength = append(meanlength, mean(tree$edge.length))
      }
    }
  }

df = data.frame(cbind(r0, d_0, tips, treelength, meanlength))
df$prop_T = NA
df$p = NA
df$pred_curve = NA
df$pred_curve_2 = NA
for(k in 1:nrow(df)){
  df$prop_T[k] = df$treelength[k]/max(df$treelength[df$r0 == df$r0[k]])
  df$p[k] = df$tips[k]/max(df$tips[df$r0 == df$r0[k]])
  df$pred_curve[k] = as.numeric(df$p[k])^as.numeric(df$d_0[k])
  df$pred_curve_2[k] = (1/15000)/(2*(as.numeric(df$p[k])^(1-as.numeric(df$d_0[k]))))
}

dat_text <- data.frame(
  label = paste("z =", round(unique(d_0),3)),
  r0   = R0s,
  x     = c(0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75),
  y     = c(0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25,0.25)
)

ggplot(data = df, aes(x = p, y = prop_T))+
  geom_point(alpha =0.1, colour = "pink")+facet_wrap(~as.numeric(r0))+
  stat_function(fun = function(x) sqrt(x), 
                colour = "darkgrey", linetype = "dashed")+
  theme_bw()+ ylab("Normalised tree length")+
  xlab("Proportion of cases in sequenced")+
  geom_line(aes(x = p, y = pred_curve), colour = "black")+ geom_text(
    data    = dat_text,
    mapping = aes(x = x, y = y, label = label)
  )

dat_text_2 <- data.frame(
  label = paste("z =", round(unique(d_0),3)),
  r0   = R0s,
  x     = c(0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75,0.75),
  y     = c(0.0005,0.0005,0.0005,0.0005,0.0005,0.0005,0.0005,0.0005,0.0005)
)

ggplot(data = df, aes(x = p, y = meanlength))+
  geom_point(alpha =0.1, colour = "pink")+facet_wrap(~as.numeric(r0))+
  stat_function(fun = function(x) (1/15000)/(2*sqrt(x)), 
                colour = "darkgrey", linetype = "dashed")+
  theme_bw()+ ylab("Mean branch length")+
  xlab("Proportion of cases in sequenced")+
  geom_line(aes(x = p, y = pred_curve_2), colour = "black")+ geom_text(
    data    = dat_text_2,
    mapping = aes(x = x, y = y, label = label)
  )+
  scale_y_log10()

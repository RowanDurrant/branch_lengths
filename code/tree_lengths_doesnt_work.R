library(ape)

f = function(p, m = MR, 
             S = tips, L = mean_branchlength){
  2*L*sqrt(p) - (m*(S-p)/(S-1))
}

## Everyone agrees, and this is the robust, simple version
f2 = function(p, m = MR, 
             S = tips, T = treelength){
  ## L - (m*((S/p)-1)*sqrt(p))
  T*sqrt(p) - m*(S-p)
}


tree = read.tree("romblon_data/romblon_n14.nwk")

mean_branchlength = mean(tree$edge.length)
treelength = sum(tree$edge.length)

MR = 2.238026e-05
tips = length(tree$tip.label)


tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
tryCatch(uniroot(f2, c(0,1.5))$root, error=function(err) NA)

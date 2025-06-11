library(ape)
generation_interval = 32/365 #Mike's GI estimate

sub_rate = 0.0003 #Philippines rate?
sub_rate_siaya = 1.2721E-3 #tempest estimate
sub_rate_SEA = 3.064*10^-4
sub_rate_el_pedregal = 6.307E-4

MR = c()
MR[c(1,2,3)] = generation_interval*sub_rate_SEA
MR[4] = generation_interval*sub_rate_siaya
MR[5] = generation_interval*sub_rate_el_pedregal

cambodia_N = read.tree("other_outbreaks/Cambodia_N.fasta.treefile")
cambodia_all = read.tree("other_outbreaks/Cambodia_all.fasta.treefile")
cambodia_WGS = read.tree("other_outbreaks/Cambodia_WGS.fasta.treefile")
siaya = read.tree("other_outbreaks/siaya_af1a_c1.fasta.treefile")
elpedregal = read.tree("other_outbreaks/el_pedregal.fasta.treefile")

mean_branchlength[1] = mean(cambodia_N$edge.length)
mean_branchlength[2] = mean(cambodia_all$edge.length)
mean_branchlength[3] = mean(cambodia_WGS$edge.length)
mean_branchlength[4] = mean(siaya$edge.length)
mean_branchlength[5] = mean(elpedregal$edge.length)

tips[1] = length(cambodia_N$tip.label)
tips[2] = length(cambodia_all$tip.label)
tips[3] = length(cambodia_WGS$tip.label)
tips[4] = length(siaya$tip.label)
tips[5] = length(elpedregal$tip.label)

f = function(p, m = MR[i], 
             S = tips[i], L = mean_branchlength[i]){
  2*L*sqrt(p) - (m*(S-p)/(S-1))
  
}

prop_ests=c()
for(i in 1:length(tips)){
  prop_ests[i] = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
}

tips[1]/prop_ests[1] #Cambodia N:
tips[2]/prop_ests[2] #Cambodia all:
tips[3]/prop_ests[3] #Cambodia WGS:
tips[4]/prop_ests[4] #Siaya: 3630; 0.004408
tips[5]/prop_ests[5] #El Pedregal: 119; 0.084

paste(cambodia_all$tip.label, collapse = ", ")

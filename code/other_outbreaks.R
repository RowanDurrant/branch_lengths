library(ape)
source("code/introduced_error_calc.R")

generation_interval = 32/365 #Mike's GI estimate

sub_rate = 0.0003 #Philippines rate?
sub_rate_siaya = 1.2721E-3 #tempest estimate
sub_rate_SEA = 3.064*10^-4
sub_rate_marinduque = 4.1185E-4
sub_rate_el_pedregal = 6.307E-4

MR = generation_interval*sub_rate
MR_EA = generation_interval*sub_rate_siaya
MR_SEA = generation_interval*sub_rate_SEA
MR_marinduque = generation_interval*sub_rate_marinduque
MR_el_pedregal = generation_interval*sub_rate_el_pedregal

cambodia = read.tree("other_outbreaks/Cambodia_N.fasta.treefile")
siaya = read.tree("other_outbreaks/siaya_af1a_c1.fasta.treefile")
elpedregal = read.tree("other_outbreaks/el_pedregal.fasta.treefile")
marinduque = read.tree("other_outbreaks/301024-marinduque-select-outlier-removed.fasta.treefile")

mean_cambodia = mean(cambodia$edge.length)
mean_siaya = mean(siaya$edge.length)
mean_elpedregal = mean(elpedregal$edge.length)
mean_marinduque = mean(marinduque$edge.length)

e_cambodia = mean(introduced_error(length(cambodia$tip.label), 20000000))
e_siaya = mean(introduced_error(length(siaya$tip.label), 100000))
e_elpedregal = mean(introduced_error(length(elpedregal$tip.label), 100000))
e_marinduque = mean(introduced_error(length(marinduque$tip.label), 100000))

prop_seqd_cambodia = (MR_SEA/(2*e_cambodia*mean_cambodia))^2
prop_seqd_siaya = (MR_EA/(2*e_siaya*mean_siaya))^2
prop_seqd_elpedregal = (MR_el_pedregal/(2*e_elpedregal*mean_elpedregal))^2
prop_seqd_marinduque = (MR_marinduque/(2*e_marinduque*mean_marinduque))^2

total_cases_cambodia = length(cambodia$tip.label)/prop_seqd_cambodia
total_cases_siaya = length(siaya$tip.label)/prop_seqd_siaya
total_cases_elpedregal = length(elpedregal$tip.label)/prop_seqd_elpedregal
total_cases_marinduque = length(marinduque$tip.label)/prop_seqd_marinduque
set.seed(429053)

library(seqinr)
library(stringr)
source("code/estimate_function.R")
accuracy_df = read.csv("output/accuracy.csv")

seqs = read.fasta("other_outbreaks/BEAST_DTA_SEA_Cambodian-clade.fasta")

meta = data.frame(seq_name = rep(NA, length(seqs)),
                  date = rep(NA, length(seqs)),
                  year = rep(NA, length(seqs)))

for(i in 1:length(seqs)){
  meta$seq_name[i] = names(seqs)[i]
  meta$date[i] = str_split(meta$seq_name[i], "_")[[1]][3]
  meta$year[i] = str_split(meta$date[i], "-")[[1]][1]
}

hist(as.numeric(meta$year), breaks = min(as.numeric(meta$year)):max(as.numeric(meta$year)))


#run trees

BEAST_log = read.table("other_outbreaks/BEAST_DTA_SEA.log", header = T)
#remove burn-in
BEAST_log = BEAST_log[round(nrow(BEAST_log)/10):nrow(BEAST_log),]

generation_interval = 28/365

mutation_BEAST = mean(BEAST_log$default.meanRate) * generation_interval

years = 2010:min(as.numeric(meta$year))

years_df = data_frame(year = years, n_seqs = NA, 
                      mean_branch_length = NA,
                      cumulative_mean = NA, 
                      cumulative_lower = NA, cumulative_upper = NA,
                      annual_mean = NA, annual_lower = NA, annual_upper = NA)

full_tree = read.tree("other_outbreaks/Cambodia_aligned.fasta.treefile")

for(i in 1:nrow(years_df)){
  seqs_subset = names(seqs[names(seqs) %in% meta$seq_name[as.numeric(meta$year) > years_df$year[i]]])
  subtree = drop.tip(full_tree, seqs_subset)
  ests = estimate_Size(subtree, mutation_BEAST, accuracy_df)
  
  years_df$cumulative_mean[i] = ests$mean_estimate_N
  years_df$cumulative_lower[i] = ests$lower_estimate_N
  years_df$cumulative_upper[i] = ests$upper_estimate_N
  
  years_df$mean_branch_length[i] = ests$mean_branch_length
}

for(i in 1:nrow(years_df)){
  years_df$n_seqs[i] = nrow(meta[meta$year == years_df$year[i],])
  if(years_df$year[i] == min(as.numeric(meta$year))){
    years_df$annual_mean[i] = years_df$cumulative_mean[i]
    years_df$annual_lower[i] = years_df$cumulative_lower[i]
    years_df$annual_upper[i] = years_df$cumulative_upper[i]
  }
  else{
    years_df$annual_mean[i] = years_df$cumulative_mean[i] - years_df$cumulative_mean[i+1]
    years_df$annual_lower[i] = years_df$cumulative_lower[i] - years_df$cumulative_lower[i+1]
    years_df$annual_upper[i] = years_df$cumulative_upper[i] - years_df$cumulative_upper[i+1]
  }
}

years_df$annual_p_mean = years_df$n_seqs/years_df$annual_mean
years_df$annual_p_upper = years_df$n_seqs/years_df$annual_lower
years_df$annual_p_lower = years_df$n_seqs/years_df$annual_upper

p1 = ggplot(data = years_df, aes(x = year, y = n_seqs))+
  geom_point()+
  geom_line(linetype = "dashed")+
  theme_bw()+
  xlab("Year") + ylab("No. sequences")

p2 = ggplot(data = years_df, aes(x = year, y = annual_mean))+
  geom_errorbar(aes(ymin = annual_lower, ymax = annual_upper), 
                width = 0.2, colour = "darkgrey")+
  geom_point()+
  geom_line(linetype = "dashed")+
  theme_bw()+
  xlab("Year") + ylab("Estimated number of cases (log scaled)")+
  scale_y_continuous(transform = "log",
                     breaks = c(1000,2000,4000,8000,16000,
                                32000,64000, 128000, 256000,
                                512000, 1240000))

p3 = ggplot(data = years_df, aes(x = year, y = annual_p_mean))+
  geom_errorbar(aes(ymin = annual_p_lower, ymax = annual_p_upper), 
                width = 0.2, colour = "darkgrey")+
  geom_point()+
  geom_line(linetype = "dashed")+
  theme_bw()+
  xlab("Year") + ylab("Estimated proportion of cases sequenced")

ggarrange(p1,p3,p2,
          nrow = 1)

plot(data = years_df, cumulative_mean ~ year)
plot(data = years_df, raw_est ~ year)
plot(data = years_df, mean_branch_length ~ year)

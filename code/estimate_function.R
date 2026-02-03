library(glmmTMB)

f = function(p, m = MR, 
             S = tips, L = mean_branchlength){
  2*L*sqrt(p) - (m*(S-p)/(S-1))
}

estimate_Size = function(tree, MR, accuracy_data){
  
  mean_branchlength = mean(tree$edge.length)
  tips = length(tree$tip.label)
  
  treelength = sum(tree$edge.length)
  
  prop_ests = tryCatch(uniroot(f, c(0,1.5))$root, error=function(err) NA)
  
  #bring in uncertainty from method itself
  gtfit <- glmmTMB(accuracy_ratio_uniroot~bs(estimate_seqd_meanbranch_uniroot, 4)
                   , dispformula = ~bs(estimate_seqd_meanbranch_uniroot, 4)
                   , data = accuracy_data
  )
  
  df = data.frame(estimate_seqd_meanbranch_uniroot = prop_ests)
  df$error_sd = predict(gtfit, df, type = "disp")
  df$error_mean = predict(gtfit, df)
  
  ci_2.5_50_97.5 = qnorm(c(0.025, 0.5, 0.975), mean = df$error_mean, sd = df$error_sd)
  p_2.5_50_97.5 = df$estimate_seqd_meanbranch_uniroot/ci_2.5_50_97.5
  N_2.5_50_97.5 = tips/p_2.5_50_97.5
  
  df$adjusted_estimate_p = p_2.5_50_97.5[2]
  df$lower_estimate_p = p_2.5_50_97.5[3]
  df$upper_estimate_p = p_2.5_50_97.5[1]
  
  df$adjusted_estimate_N = N_2.5_50_97.5[2]
  df$lower_estimate_N = N_2.5_50_97.5[1]
  df$upper_estimate_N = N_2.5_50_97.5[3]
  
  colnames(df)[1] = "raw_estimate_p"
  return(df)
}

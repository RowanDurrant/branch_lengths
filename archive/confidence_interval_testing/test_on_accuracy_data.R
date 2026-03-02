library(glmmTMB)

accuracy_data = read.csv("output/accuracy.csv")
accuracy_data = accuracy_data[accuracy_data$outbreak_R0 == 1.7 &
                                accuracy_data$outbreak_subrate == 2e-04,]

plot(data = accuracy_data, accuracy_ratio_uniroot ~ estimate_seqd_meanbranch_uniroot)

gtfit <- glmmTMB(accuracy_ratio_uniroot~bs(estimate_seqd_meanbranch_uniroot, 4)
                 , dispformula = ~bs(estimate_seqd_meanbranch_uniroot, 4)
                 , data = accuracy_data
)

props = c(0.01,0.02,0.05,0.1,
          0.15,0.2,0.25,0.3,0.4,
          0.5,0.6,0.7,0.8,0.9)
 
df = data.frame(estimate_seqd_meanbranch_uniroot = props)

#predict standard deviation
df$prediction = pred_se <- predict(gtfit, df, type = "disp")

#plot(df, prediction ~ estimate_seqd_meanbranch_uniroot)

df$data_sd = NA

for(i in props){
  df$data_sd[df$estimate_seqd_meanbranch_uniroot == i] = 
    sd(accuracy_data$accuracy_ratio_uniroot[
    accuracy_data$input_prop == i])
}

plot(data = df, prediction ~ data_sd)
abline(a = 0, b = 1)

sqrt(mean((df$prediction/df$data_sd)^2))

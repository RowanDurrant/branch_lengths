remove_tip = function(T_0, t_0){ #T_0 is tree length, t_0 is no. tips
  T_t = numeric(length(t_0:5))
  T_t[1] = T_0
  t = t_0:4
  for(i in 1:length(t_0:5)){
    T_t[i+1] = T_t[i] - (T_t[i]/(2*t[i] - 2))
  }
  T_p = T_t / T_t[1]
  t_p = t/t[1]
  df = cbind(T_p, t_p)
  return(df)
} 
  
df = remove_tip(10, 400)

plot(data = df, T_p ~ t_p, xlim = c(0,1), ylim = c(0,1))

for(j in 1:5){
  df = remove_tip(sample(5:20, 1), sample(100:1000, 1))
  points(data = df, T_p ~ t_p, col = j)
  
}
curve(sqrt(x), from=0, to=1, add = T)


# prop = function(R, G){
#   (R^G * (1 - R^-1))/(R^G - R^-1)
# }
# prop(7/4, 4)

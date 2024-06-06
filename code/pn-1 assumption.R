sizes = seq(50, 1000, by = 5)
prop = seq(0.02,0.3, by = 0.001)

N = c()
p = c()
z = c()
one_over_p = c()
complicated = c()

for(i in sizes){
  for(j in prop){
    one_over_p = append(one_over_p, 1/j)
    complicated = append(complicated, (i-1)/((j*i)-1))
    z = append(z, (1/j)/((i-1)/((j*i)-1)))
    N = append(N, i)
    p = append(p, j)
  }
}

df = as.data.frame(cbind(one_over_p, complicated,z, N, p))

library(ggplot2)
library(viridis)
ggplot(data = df, aes(x = N, y = p,
                      z = z))+
  geom_contour_filled(binwidth  = 0.05)+
  theme_minimal() +
  xlab("outbreak size (N)") + ylab("proportion sequenced (\u03C1)")+
  scale_fill_viridis_d(name = "ratio (1/\u03C1):(N-1)/(\u03C1N-1)")+
  stat_function(fun = function(x) (20/x), colour = "black",
                lty = "dotted")+
  stat_function(fun = function(x) (10/x), colour = "black",
                lty = "dashed")+
  annotate("text", x = 900, y = 0.03, label = "\u03C1N=20")+
  annotate("text", x = 500, y = 0.03, label = "\u03C1N=10")+
  scale_x_continuous(breaks = round(seq(min(df$N), max(df$N), by = 50),1),
                     limits = c(50,1000)) +
  scale_y_continuous(breaks = seq(min(df$p), max(df$p), by = 0.01),
                     limits = c(0.02, 0.3))


df2 = df[df$z > 0.95,]
min(df2$N*df2$p)            #14.5

df3 = df[df$z < 0.95,]
max(df3$N*df3$p)          #19.6

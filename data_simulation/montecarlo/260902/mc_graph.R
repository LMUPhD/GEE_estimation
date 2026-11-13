library(ggplot2)

#bias plots
n = c(2000,1500,1000,900,700,500,300,200,100,50,20)

gee_bias_tab = gee_se_bias_tab = gee_conv_tab = gee_time_tab = data.frame()
wls_bias_tab = wls_se_bias_tab = wls_conv_tab = wls_time_tab = data.frame()

for(i in montecarlo_results){
  
  wls_bias_tab = rbind(wls_bias_tab, i$wls$bias)
  wls_se_bias_tab = rbind(wls_se_bias_tab, i$wls$bias_se)
  wls_time_tab = rbind(wls_time_tab, mean(i$wls$times))
  wls_conv_tab = rbind(wls_conv_tab, i$wls$convergence_rate)
  
  gee_bias_tab = rbind(gee_bias_tab, i$gee$bias)
  gee_se_bias_tab = rbind(gee_se_bias_tab, i$gee$bias_se)
  gee_time_tab = rbind(gee_time_tab, mean(i$gee$times))
  gee_conv_tab = rbind(gee_conv_tab, i$gee$convergence_rate)
  
}

rownames(wls_bias_tab) = rownames(wls_se_bias_tab) = rownames(wls_time_tab) = rownames(wls_conv_tab) = 
  rownames(gee_bias_tab) = rownames(gee_se_bias_tab) = rownames(gee_time_tab) = rownames(gee_conv_tab) = paste("n=",n)
colnames(wls_bias_tab) = colnames(wls_se_bias_tab) = 
  colnames(gee_bias_tab) = colnames(gee_se_bias_tab) = names(montecarlo_results[[1]]$wls$bias)
colnames(wls_time_tab) = colnames(gee_time_tab) = "in sec."
colnames(wls_conv_tab) = colnames(gee_conv_tab) = "conversion rate"


################# draw graph
library(ggplot2)


type = "se_bias"
param_num = 1
# Combine the data


df_combined <- data.frame(
  x = n,
  WLSMV = abs(get(paste0("wls_",type,"_tab"))[[param_num]]),
  GEE = abs(get(paste0("gee_",type,"_tab"))[[param_num]])
)

# Get the column name (assuming you want the name from df1)
title_name <- paste(type, ":",names(get(paste0("wls_",type,"_tab")))[param_num])  

# Create the plot
ggplot(df_combined, aes(x = x)) +
  
  geom_line(aes(y = WLSMV, color = "WLSMV", group = 1), size = 0.9) +
  geom_point(aes(y = WLSMV, color = "WLSMV")) +
  geom_line(aes(y = GEE, color = "GEE", group = 1), size = 0.9) +
  geom_point(aes(y = GEE, color = "GEE")) +
  scale_color_manual(values = c("GEE" = "darkred", "WLSMV" = "darkblue")) + 
  labs(
    title = title_name,
    x = "Sample Size",
    y = "Value",
    color = "Estimator"
  ) +
  theme_minimal()

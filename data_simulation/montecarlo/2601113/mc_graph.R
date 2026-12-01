
#bias plots
n = c(2000,1500,1000,900,700,500)
r = c(0.1, 0.2, 0.3, 0.4)

gee_bias_tab = gee_se_bias_tab = gee_conv_tab = gee_time_tab = data.frame()
wls_bias_tab = wls_se_bias_tab = wls_conv_tab = wls_time_tab = data.frame()
pml_bias_tab = pml_se_bias_tab = pml_conv_tab = pml_time_tab = data.frame()


for(i in montecarlo_results){
  
  wls_bias_tab = rbind(wls_bias_tab, i$wls$bias)
  wls_se_bias_tab = rbind(wls_se_bias_tab, i$wls$bias_se)
  wls_time_tab = rbind(wls_time_tab, mean(i$wls$times))
  wls_conv_tab = rbind(wls_conv_tab, i$wls$convergence_rate)
  
  pml_bias_tab = rbind(pml_bias_tab, i$pml$bias)
  pml_se_bias_tab = rbind(pml_se_bias_tab, i$pml$bias_se)
  pml_time_tab = rbind(pml_time_tab, mean(i$pml$times))
  pml_conv_tab = rbind(pml_conv_tab, i$pml$convergence_rate)
  
  gee_bias_tab = rbind(gee_bias_tab, i$gee$bias)
  gee_se_bias_tab = rbind(gee_se_bias_tab, i$gee$bias_se)
  gee_time_tab = rbind(gee_time_tab, mean(i$gee$times))
  gee_conv_tab = rbind(gee_conv_tab, i$gee$convergence_rate)
  
}

rownames(wls_bias_tab) = rownames(wls_se_bias_tab) = rownames(wls_time_tab) = rownames(wls_conv_tab) = 
  rownames(gee_bias_tab) = rownames(gee_se_bias_tab) = rownames(gee_time_tab) = rownames(gee_conv_tab) =
  rownames(pml_bias_tab) = rownames(pml_se_bias_tab) = rownames(pml_time_tab) = rownames(pml_conv_tab)= 
  paste("n =", outer( n, r, paste, sep = ", r = "))
colnames(wls_bias_tab) = colnames(wls_se_bias_tab) = 
  colnames(gee_bias_tab) = colnames(gee_se_bias_tab) = 
  colnames(pml_bias_tab) = colnames(pml_se_bias_tab) = names(montecarlo_results[[1]]$wls$bias)
colnames(wls_time_tab) = colnames(gee_time_tab) = colnames(pml_time_tab) = "in sec."
colnames(wls_conv_tab) = colnames(gee_conv_tab) = colnames(pml_conv_tab) = "conversion rate"


################# draw graph
library(ggplot2)


type = "se_bias"
param_num = 1
# Combine the data


df_combined <- data.frame(
  rate = rep(r, each = 6),
  x = n,
  WLSMV = abs(get(paste0("wls_",type,"_tab"))[[param_num]]),
  GEE = abs(get(paste0("gee_",type,"_tab"))[[param_num]]) ,
  PML = abs(get(paste0("pml_",type,"_tab"))[[param_num]])
  
)

##subset only for rate = 0.4...
df_combined = df_combined[df_combined$rate == 0.4, ]


# Get the column name (assuming you want the name from df1)
title_name <- paste(type, ":",names(get(paste0("wls_",type,"_tab")))[param_num])  

# Create the plot
ggplot(df_combined, aes(x = x)) +
  
  geom_line(aes(y = WLSMV, color = "WLSMV", group = 1), size = 0.7, linetype="longdash") +
  geom_point(aes(y = WLSMV, color = "WLSMV")) +
  geom_line(aes(y = PML, color = "PML", group = 1), size = 0.7, linetype="twodash") +
  geom_point(aes(y = PML, color = "PML")) +
  geom_line(aes(y = GEE, color = "GEE", group = 1), size = 0.7) +
  geom_point(aes(y = GEE, color = "GEE")) +
  scale_color_manual(values = c("GEE" = "darkred", "WLSMV" = "darkblue", "PML" = "darkgreen")) + 
  labs(
    title = title_name,
    x = "Sample Size",
    y = "Value",
    color = "Estimator"
  ) +
  theme_minimal()

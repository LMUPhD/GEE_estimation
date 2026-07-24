setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")
source("data_simulation/multi_simu.R") #simulate data (multivariate model)
model_lav = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9'

#model_lav = '
#  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
#  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
#  Eta3 =~ simuvar7 + simuvar8 + simuvar9
#  simuvar1|0*t1
#  simuvar4|0*t1
#  simuvar7|0*t1
#  Eta1 ~ 1
#  Eta2 ~ 1
#  Eta3 ~ 1'

model = model_lav
fits_random <- datagen(model=model_lav, schwellen = 4, ID=2000, times=1, items=3,latvar=3) 
Data = fits_random[["data"]][["data1"]]
Data$rand1 = rnorm(2000)

model = '
  Eta1 =~ simuvar1 + simuvar2 + simuvar3 
  Eta2 =~ simuvar4 + simuvar5 + simuvar6 
  Eta3 =~ simuvar7 + simuvar8 + simuvar9
  rand1 ~ Eta1'
object = lavaan::sem(model, data = Data, estimator = "WLS",ordered = paste0("simuvar",1:9), std.lv=T)
summary(object, fit.measures=T) #beta matrix erscheint, lambda und psi verändern sich...

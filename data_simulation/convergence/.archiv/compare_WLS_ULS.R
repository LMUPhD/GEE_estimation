setwd("C:\\Users\\classe\\Desktop\\Diss\\GEE_estimation")

############################################################
#####   unidimensional model
source("data_simulation/convergence/univ_conv.R") #simulate data (univariate model)
fits_random <- datagen(schwellen = 4, ID=43, times=1, items=9)
model = fits_random[["model"]][["model1"]]

error_count = 0
for(i in 1:100){
  Data = fits_random[["data"]][[i]]
  object = try({lavaan::sem(model, data = Data, estimator = "WLSMV",ordered = T, std.lv=F)}, silent = T)
  if (inherits(object, "try-error")) {
    error_count <- error_count + 1
  }
}


Data = fits_random[["data"]][[1]]
obj = lavaan::sem(model, data = Data, estimator = "ULS",ordered = T, std.lv=F)
summary(obj, fit.measures=T)


### no errors for ULS!
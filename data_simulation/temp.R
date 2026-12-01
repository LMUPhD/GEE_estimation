setwd("C:\\Users\\classe\\Desktop\\Forschung\\GEE_estimation")
# Combined simulation function


# Combined simulation function
simulate_datasets <- function(model_type = c("unidimensional", "multidimensional", "pieg"),
                              ID = 2000,
                              schwellen = 1,
                              times = 1) {
  
  model_type <- match.arg(model_type)
  
  # Source the appropriate file based on model type
  if (model_type == "unidimensional") {
    source("data_simulation/univ_sim.R", local = TRUE)
  } else if (model_type == "multidimensional") {
    source("data_simulation/multi_sim.R", local = TRUE)
  } else if (model_type == "pieg") {
    source("data_simulation/pieg_sim.R", local = TRUE)
  }
  
  # Generate data based on model type
  result <- switch(model_type,
                   "unidimensional" = {
                     fits_random <- datagen(
                       times = times,
                       ID = ID,
                       schwellen = schwellen,
                       mode= 'none'                                             #MonteCarlo Simulation!
                     )
                     
                     model <- fits_random[["model"]][[1]]
                     params = list(fits_random[["kappas"]],fits_random[["betas"]],fits_random[["vars"]])
                     names(params) = c("kappas","betas","vars")
                     
                     list(
                       data = fits_random[["data"]],
                       model = model,
                       model_type = "unidimensional",
                       hyper_params = list(ID = ID, schwellen = schwellen, times = times),
                       params = params
                     )
                   },
                   
                   "multidimensional" = {
                     items <- 3
                     model_lav <- paste0(
                       'Eta1 =~ ', paste0('simuvar', 1:items, collapse = ' + '), '\n',
                       'Eta2 =~ ', paste0('simuvar', (items+1):(2*items), collapse = ' + '), '\n',
                       'Eta3 =~ ', paste0('simuvar', (2*items+1):(3*items), collapse = ' + ')
                     )
                     
                     fits_random <- datagen(
                       times = times,
                       ID = ID,
                       schwellen = schwellen,
                       mode = 'none'                                            #MonteCarlo Simulation!
                     )
                     
                     params = list(fits_random[["kappas"]],fits_random[["betas"]],fits_random[["covs"]])
                     names(params) = c("kappas","betas","covs")
                     
                     list(
                       data = fits_random[["data"]],
                       model = model_lav,
                       model_type = "multidimensional",
                       hyper_params = list(ID = ID, schwellen = schwellen, times = times),
                       params = params
                     )
                   },
                   
                   "pieg" = {
                     model_pieg <- paste0(
                       'Eta1 =~ 1*simuvar1 + 1*simuvar2 + 1*simuvar3 + 1*simuvar4 + 1*simuvar5\n',
                       'Eta2 =~ 1*simuvar6 + 1*simuvar7 + 1*simuvar8 + 1*simuvar9 + 1*simuvar10\n',
                       'Eta3 =~ 1*simuvar11 + 1*simuvar12 + 1*simuvar13 + 1*simuvar14 + 1*simuvar15\n',
                       'Beta2 =~ 1*simuvar2 + 1*simuvar7 + 1*simuvar12\n',
                       'Beta3 =~ 1*simuvar3 + 1*simuvar8 + 1*simuvar13\n',
                       'Beta4 =~ 1*simuvar4 + 1*simuvar9 + 1*simuvar14\n',
                       'Beta5 =~ 1*simuvar5 + 1*simuvar10 + 1*simuvar15'
                     )
                     
                     fits_random <- datagen(
                       model = model_pieg,
                       times = times,
                       ID = ID,
                       schwellen = schwellen,
                       mode = "none"                                            #MonteCarlo Simulation!
                     )
                     
                     params = list(fits_random[["kappas"]],fits_random[["covs"]])
                     names(params) = c("kappas","covs")
                     
                     list(
                       data = fits_random[["data"]],
                       model = model_pieg,
                       model_type = "pieg",
                       hyper_params = list(ID = ID, schwellen = schwellen, times = times),
                       params = params
                     )
                   }
  )
  
  
  class(result) <- "simulation_data"
  return(result)
}


datasets <- simulate_datasets(
  model_type = "multidimensional",
  ID = 500,
  schwellen = 4,
)


### PML scores??
model_lav = datasets[["model"]]
fit = lavaan::cfa(model_lav, data = datasets$data$data1, estimator = "PML", ordered = T)
summary(fit, fit.measures = T)
lavScores(fit)

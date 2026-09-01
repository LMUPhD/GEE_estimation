
Rcpp::sourceCpp("Rcpp/gee_rcpp_support.cpp")
estfun.GEE <- function(object){
 
   
  # shortcuts
  lavdata        <- object@Data
  lavmodel       <- object@Model
  lavsamplestats <- object@SampleStats
  lavoptions     <- object@Options
  
  
  ntab <- unlist(lavdata@norig)
  ntot <- sum(ntab)
  npar <- sum(object@ParTable$free > 0L & !duplicated(object@ParTable$free))
  nvar <- ncol(lavsamplestats@cov[[1]])
  
  #params
  idx <- which(object@ParTable$free > 0L)
  est <- object@Fit@est
  params <- est[idx]
  
  #moments <- lavaan::fitted(object)
  X <- lavdata@X[[1]]
  Score.mat <- matrix(NA, ntot, npar) #empty matrix
  
  #levels and values 
  lv = lavdata@ov[["nlev"]]
  catvals = get_unique_values_per_column(X)  
  
  #dummies
  Xd = createDummies(X,lv)
  
  #model context for compute.moments
  model.context = list()
  model.context[["data"]] = X
  model.context[["data_dummies"]] = Xd
  model.context[["m.free.idx"]] <- lavmodel@m.free.idx
  model.context[["x.free.idx"]] <- lavmodel@x.free.idx
  model.context[["GLIST.template"]] <- lavmodel@GLIST
  model.context[["isSymmetric"]] <- lavmodel@isSymmetric
  model.context[["lv"]] = lv
  model.context[["nvar"]] = nvar
  model.context[["catvals"]] = catvals
  
  
  ################################################################################
  ################################# GEE ##########################################
  ################################################################################
  
  #c++ function
  Score_mat = compute_scores(params, model.context)[[1]]

  # provide column names
  colnames(Score_mat) <- lav_partable_labels(object@ParTable, type = "free")
  
  return(Score_mat)
  
}






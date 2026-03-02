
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
  Score_mat = compute_scores(params,model.context)[[1]]

  # provide column names
  colnames(Score_mat) <- names(lav_object_inspect_coef(object,
                                                       type = "free", add.labels = TRUE))
  
  return(Score_mat)
  
}



################ lavaan functions
lav_object_inspect_coef <- function(object, type = "free",
                                    add.labels = FALSE, add.class = FALSE) {
  
  if(type == "user" || type == "all") {
    type <- "user"
    idx <- 1:length( object@ParTable$lhs )
  } else if(type == "free") {
    #idx <- which(object@ParTable$free > 0L & !duplicated(object@ParTable$free))
    idx <- which(object@ParTable$free > 0L)
  } else {
    stop("lavaan ERROR: argument `type' must be one of free or user")
  }
  EST <- lav_object_inspect_est(object)
  cof <- EST[idx]
  
  # labels?
  if(add.labels) {
    names(cof) <- lav_partable_labels(object@ParTable, type = type)
  }
  
  # class
  if(add.class) {
    class(cof) <- c("lavaan.vector", "numeric")
  }
  
  cof
}


lav_object_inspect_est <- function(object, unrotated = FALSE) {
  
  if(inherits(object, "lavaan")) {
    # from 0.5-19, they are in the partable
    if(!is.null(object@ParTable$est)) {
      if(unrotated) {
        OUT <- object@ParTable$est.unrotated
      } else {
        OUT <- object@ParTable$est
      }
    } else if(.hasSlot(object, "Fit")) {
      # in < 0.5-19, we should look in @Fit@est
      OUT <- object@Fit@est
    } else {
      PT <- parTable(object)
      OUT <- rep(as.numeric(NA), length(PT$lhs))
    }
  } else {
    # try generic coef()
    OUT <- coef(object, type = "user")
    if(is.matrix(OUT)) {
      # lavaanList?
      OUT <- rowMeans(OUT)
    }
  }
  
  OUT
}
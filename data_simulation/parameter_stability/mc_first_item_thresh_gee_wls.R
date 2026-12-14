library("psych")
library("resample")
library("mvtnorm")
library("faux")
#####

library(doParallel)
library(foreach)
#setwd(r"{C:\Users\classe\Desktop\Forschung\Paper Invariance ISRD\invariance_isrd}") #default

source("data_simulation/parameter_stability/data_simu.R")
objs_before <- ls()
source("rcpp/apply_GEE_rcpp.R")          # fit_GEE() + Rcpp wrappers (only valid in THIS process)
gee_objs <- setdiff(ls(), c(objs_before, "objs_before"))   # never export these to workers
estimators <- c("wls", "gee")


################################################################################
######################### Ordinal Data #########################################
################################################################################

getDataSimulation <- function(model, mode, latvars, items, n, schwellen,
                              dif_items, dif_size = NULL){

  #fluctuation
  fits_random <- datagen(model = model, mode = mode, schwellen = schwellen,
                         ID = n/2, times = 2, items = items, latvar = latvars,
                         dif_items = dif_items, dif_size = dif_size)
  simu1 <- fits_random[["data"]][["data1"]]
  simu1$ord <- replicate(nrow(simu1),sample(c(1,2,3),1,prob=c(0.25,0.5,0.25)))    #ordinal
  simu1$cat <- replicate(nrow(simu1),sample(c(1,3,5),1,prob=c(0.25,0.25,0.5)))    #nominal
  simu1$num <- round(runif(nrow(simu1),min=100,max=200),2)                        #metric
  simu1$group <- 0

  simu2 <- fits_random[["data"]][["data2"]]
  simu2$ord <- replicate(nrow(simu2),sample(c(4,5,6),1,prob=c(0.25,0.5,0.25)))    #ordinal
  simu2$cat <- replicate(nrow(simu2),sample(c(2,4,6),1,prob=c(0.25,0.25,0.5)))    #nominal
  simu2$num <- round(runif(nrow(simu2),min=200.1,max=400),2)                      #metric
  simu2$group <- 1

  simu <- rbind(simu1,simu2)
  simu$ord <- factor(simu$ord, ordered =T, levels = c(1,2,3,4,5,6))
  simu$cat <- factor(simu$cat, ordered=F)
  simu$num <- as.numeric(simu$num)
  simu <- simu[sample(nrow(simu)),] ## Shuffle rows

  kap1 <- fits_random[["kappas"]][["kappa1"]]   # group 1
  kap2 <- fits_random[["kappas"]][["kappa2"]]   # group 2
  thresholds <- cbind(item1_g1 = kap1[, 1], item1_g2 = kap2[, 1],
                      item2_g1 = kap1[, 2], item2_g2 = kap2[, 2])
  rownames(thresholds) <- paste0("t", seq_len(nrow(thresholds)))

  return(list(simu, model, schwellen, thresholds = thresholds))
}


################################################################################
############################### Models #########################################
################################################################################

# Fits WLS and GEE on the SAME data set. Each fit is wrapped separately, so a
# failure of one estimator does not discard the other one.
getModelsSimulation <- function(x_simus){

  dat <- x_simus[[1]]

  fit_one <- function(expr) {
    t0 <- Sys.time()
    fit <- tryCatch(expr, error = function(e) e)
    attr(fit, "fit_time") <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    fit
  }

  wls <- fit_one(lavaan::cfa(x_simus[[2]], data = dat, ordered = TRUE,
                             estimator = "WLS", std.lv = TRUE))

  gee <- fit_one({
    f <- fit_GEE(x_simus[[2]], dat, diagonal_weight = TRUE,
                 std.lv = TRUE, verbose = FALSE)
    # scores of a non-converged fit do not sum to zero -> invalid process
    if (!isTRUE(f$fitting_process$converged)) stop("GEE did not converge")
    f
  })

  list(wls = wls, gee = gee)
}

# case-wise score contributions for either estimator
scores_fun <- function(model) {
  if (inherits(model, "lavaan")) lavaan::lavScores
  else function(x, ...) x$matrices$Scores
}


################################################################################
########################## strucchange #########################################
################################################################################

getFlucsSimulation <- function(model, simus, schwellen){

  sf <- scores_fun(model)

  fluc_one <- function(by, parm) {
    start_time <- Sys.time()
    fluc <- strucchange::gefp(model, fit = NULL, scores = sf,
                              order.by = simus[[1]][, by], parm = parm)
    list(fluc, as.numeric(Sys.time() - start_time))
  }

  params1 <- paste0("simuvar1|t", 1:schwellen)   # parameters with fluc
  params2 <- paste0("simuvar2|t", 1:schwellen)   # parameters without fluc

  flucs1 <- list(fluc_one("ord", params1), fluc_one("ord", params2))  # ordinal
  flucs2 <- list(fluc_one("num", params1), fluc_one("num", params2))  # numeric
  flucs3 <- list(fluc_one("cat", params1), fluc_one("cat", params2))  # nominal

  return(list(flucs1,flucs2,flucs3))

  #[[1]][[1]][[1]] ordinal,fluc
  #[[1]][[2]][[1]] ordinal,nonfluc
  #[[2]][[1]][[1]] metric,fluc
  #[[2]][[2]][[1]] metric,nonfluc
  #[[3]][[1]][[1]] nominal,fluc
  #[[3]][[2]][[1]] nominal,nonfluc
}

################################################################################
############################## results #########################################
################################################################################

## Splitpoints
getSplitpointsSimulation <- function(model,simus,flucs,schwellen){

  sctest_continuous <- function(cov_sort, scus, from, to, min.bucket) {

    # round so that duplicated works as expected
    cov_sort2 <- round(cov_sort, digits = 14)

    # increase from and to according to min.bucket
    CSP <- as.matrix(scus$process)
    CSP <- CSP[-1, , drop = FALSE]
    n <- NROW(CSP)
    n1 <- floor(from * n)
    if (n1 < min.bucket) {
      from <- min.bucket / n
      n1 <- min.bucket
    }
    n2 <- floor(to * n)
    if (n - n2 < min.bucket) {
      to <- (n - min.bucket) / n
      n2 <- n - min.bucket
    }

    # abort if the sample is too small
    if (from >= to) {
      return(list(statistic = NA,
                  p.value = 1,
                  cutpoint = NA,
                  par.contrib = NA))
    }

    ## select subset (considering possible bins with identical values)
    CSP_sub <- CSP[n1:n2, , drop = FALSE]
    CSP2_sub <- CSP_sub^2
    tt <- n1:n2 / n
    CSP2_sub <- CSP2_sub / (tt * (1 - tt))
    cov_sort2_sub <- cov_sort2[n1:n2]
    rows <- rowSums(CSP2_sub)
    max_row <- which.max(rows)
    max_cov <- cov_sort2_sub[max_row]
    # check (potential) bin borders of max_row
    tab <- table(cov_sort2)
    freq <- proportions(tab)
    cum_prop <- cumsum(freq)
    # largest accepted unique value of the covariate
    first_outside <- cov_sort2[!duplicated(cov_sort2)][cum_prop > to][1]
    if (max_cov >= first_outside) {
      first_inside <- rev(cov_sort2[!duplicated(cov_sort2)][cum_prop <= to])[1]
      if (is.na(first_inside)) {
        return(list(statistic = NA,
                    p.value = 1,
                    cutpoint = NA,
                    par.contrib = NA))
      }
      n2 <- sum(cov_sort2 <= first_inside)
      to <- n2 / n
      if (from >= to) {
        return(list(statistic = NA,
                    p.value = 1,
                    cutpoint = NA,
                    par.contrib = NA))
      }
      CSP_sub <- CSP[n1:n2, , drop = FALSE]
      CSP2_sub <- CSP_sub^2
      tt <- n1:n2 / n
      CSP2_sub <- CSP2_sub / (tt * (1 - tt))
      cov_sort2_sub <- cov_sort2[n1:n2]
      rows <- rowSums(CSP2_sub)
      max_row <- which.max(rows)
      max_cov <- cov_sort2_sub[max_row]
    }
    par_contrib <- CSP2_sub[max_row, ]
    test_statistic <- rows[max_row]
    # This is needed because relations is > in reality and not >= as under rule
    max_cov_plus_one <- cov_sort2[which(cov_sort2 > max_cov)[1]]
    cutpoint <- (max_cov + max_cov_plus_one) / 2
    functional <- strucchange::supLM(from = from, to = to)
    p_value <- functional$computePval(x = test_statistic,
                                      nproc = NCOL(scus$process))

    res <- list(statistic = test_statistic,
                p.value = p_value,
                cutpoint = cutpoint,
                par.contrib = par_contrib,
                btn.matrix = NA)

  }
  sctest_ordinal <- function(cov_sort, scus, nrep, min.bucket) {

    cov_sort <- droplevels(cov_sort) # drop unused levels
    cov_levels <- levels(cov_sort)
    n_levels <- length(cov_levels)
    CSP <- as.matrix(scus$process)
    CSP <- CSP[-1, , drop = FALSE]
    # min.bucket
    tab <- table(cov_sort)
    cum_sum <- cumsum(tab)
    low_pass <- names(which(cum_sum >= min.bucket))
    cum_sum_rev <- cumsum(rev(tab))
    not_enough_high <- which(cum_sum_rev < min.bucket)
    n_not_enough_high <- length(not_enough_high)
    if (n_not_enough_high > 0) {
      if ((n_not_enough_high + 2) <= n_levels) {
        high_pass <- names(cum_sum_rev)[(n_not_enough_high + 2):n_levels]
      } else {
        high_pass <- c()
      }
    } else {
      high_pass <- names(cum_sum_rev)
    }
    passed_levels <- intersect(low_pass, high_pass)
    if (length(passed_levels) <= 1) {
      return(list(statistic = NA,
                  p.value = 1,
                  cutpoint = NA,
                  par.contrib = NA))
    }
    # remove last level of predictor from passed levels
    passed_levels <- intersect(passed_levels, cov_levels[-n_levels])
    freq <- proportions(tab)
    ncat <- length(freq)
    tcat <- cumsum(freq[-ncat])
    n <- NROW(CSP)
    tt <- 1:n / n
    ix <- round(tcat * n)
    CSP <- CSP[ix, , drop = FALSE]
    tt <- tt[ix]
    CSP2 <- CSP^2
    CSP2 <- CSP2 / (tt * (1 - tt))
    rownames(CSP2) <- cov_levels[-n_levels]
    CSP2_passed <- CSP2[passed_levels, , drop = FALSE]
    rows <- rowSums(CSP2_passed)
    names(rows) <- passed_levels
    max_row <- which.max(rows)
    par_contrib <- CSP2[max_row, ]
    test_statistic <- rows[max_row]
    cutpoint <- names(max_row)
    functional <- strucchange::ordL2BB(factor(cov_sort),
                                       nproc = NCOL(scus$process),
                                       nobs = NULL,
                                       nrep = nrep)
    p_value <- functional$computePval(x = test_statistic,
                                      nproc = NCOL(scus$process))

    res <- list(statistic = test_statistic,
                p.value = p_value,
                cutpoint = cutpoint,
                par.contrib = par_contrib,
                btn.matrix = NA)

  }
  gefp_semtree <- function(..., fit = NULL, scores, vcov = NULL,decorrelate = TRUE, sandwich = TRUE, order.by = NULL,fitArgs = NULL, parm = NULL, data = list()) {
    vcov. <- vcov
    fm <- list(...)
    fm <- fm[[1]]
    n <- NROW(scores)
    k <- NCOL(scores)
    z <- order.by
    order.name <- deparse(substitute(order.by))
    if (is.factor(z)) {
      z <- as.numeric(z)
    }
    scores <- as.matrix(scores)
    if (inherits(z, "POSIXt")) {
      z <- suppressWarnings(c(z[1] + as.numeric(difftime(z[1],
                                                         z[2],
                                                         units = "secs"
      )), z))
    } else {
      z <- suppressWarnings(c(
        z[1] - as.numeric(diff(z[1:2])),
        z
      ))
    }
    process <- scores / sqrt(n)
    if (is.null(vcov.)) {
      J <- crossprod(process)
      J12 <- strucchange::root.matrix(J)
    } else {
      if (sandwich) {
        Q <- chol2inv(chol(bread(fm) / n))
        J <- (Q %*% vcov.(fm, order.by = order.by, data = data) %*%
                Q) / n
        J12 <- strucchange::root.matrix(J)
      } else {
        J12 <- vcov.
      }
    }
    process <- rbind(0, process)
    process <- apply(process, 2, cumsum)
    if (decorrelate) {
      process <- t(chol2inv(chol(J12)) %*% t(process))
    } else {
      process <- t(1 / sqrt(diag(J)) * t(process))
      if (length(parm) > 1) {
        stop("limiting process is not a Brownian bridge")
      }
    }
    colnames(process) <- colnames(scores)
    if (!is.null(parm)) {
      if (!all(parm %in% colnames(process)))
        stop("Unknown parameter chosen for score process computation: ",parm,". Compare to your model parameters: ", paste0(colnames(process),collapse=","),".")
      process <- process[, parm]
    }
    retval <- list(
      process = suppressWarnings(zoo::zoo(process, z)),
      nreg = k, nobs = n, call = match.call(), fit = fit, scores = scores,
      fitted.model = fm, par = NULL, lim.process = "Brownian bridge",
      type.name = "M-fluctuation test", order.name = order.name,
      J12 = J12
    )
    class(retval) <- "gefp"
    return(retval)
  }
  recodeAllSubsets <- function(v,name = "unknown",id = NA,growbool = F,use.levels = F) {
    if (use.levels & is.factor(v)) {
      values_set <- levels(v)
    } else {
      values_set <- sort(unique(v))
    }

    num_sets <- 2 ** (length(values_set) - 1)

    if (num_sets == 1) {
      return (NULL)

    }

    if (all(is.na(v))) {
      return(NULL)
    }

    names <- c()
    columns <- c()
    expressions <- c()

    for (i in 1:(num_sets - 1))
    {
      temp_set <- c()
      complement <- c()
      for (j in 1:length(values_set))
      {
        if (floor(i / 2^(j-1)) %% 2 > 0) {
          temp_set <- append(temp_set, values_set[j])
        }	else {
          complement <- append(complement, values_set[j])
        }
      }

      column <- v %in% temp_set
      columns <- cbind(columns, column)
      if (growbool) {
        names <- append(names, paste(name, " in [", toString(temp_set), "]"))
      }
      else {
        names <- append(names, paste(name, i, sep = ""))
      }

      exp <- list()
      exp$value <- temp_set
      exp$type <- "in"
      exp$id <- id
      expressions <- append(expressions, exp)

    }

    for (i in 1:length(column)) {
      if (num_sets < 3) {
        if (is.na(v[i])) {
          columns[i] <- NA
        }
      }
      else
        for (j in 1:(num_sets - 1)) {
          if (is.na(v[i])) {
            columns[i, j] <- NA
          }
        }
    }

    columns <- data.frame(columns)
    names(columns) <- names

    result <- c()
    result$values <- c(temp_set)
    result$columns <- columns
    result$expressions <- expressions
    result$num_sets <- (num_sets - 1)

    return(result)

  }
  sctest_multinomial <- function(covariate, cov_name, min.bucket, model, vcov, scores, parm, cur_col, cov_sort, scus) {

    # get btn.matrix
    result <- recodeAllSubsets(covariate, cov_name)
    n_obs <- length(covariate)
    n_var <- ncol(result$columns)
    test1 <- c()
    test2 <- rep(NA, times = n_obs)

    for (j in 1:n_var) {
      for (i in seq_len(n_obs)) {
        if (isTRUE(result$columns[i, j])) {
          test1[i] <- 1
        }
        else if (!is.na(result$columns[i, j])) {
          test1[i] <- 0
        }
        else{
          test1[i] <- NA
        }
      }
      test1 <- as.factor(test1)
      test2 <- data.frame(test2, test1)
    }
    test2 <- test2[, -1]

    LL.within <- NULL
    within.split <- NULL

    # check if minimal group sizes are reached
    passed_min_bucked <- apply(
      apply(test2, MARGIN = 2, FUN = table) >= min.bucket, MARGIN = 2, FUN = all)

    for (i in seq_len(n_var)) {
      if (passed_min_bucked[i]) {
        cov_temp <- test2[, i]
        index_temp <- order(cov_temp)
        scores_sorted <- scores[index_temp, , drop = FALSE]
        cov_temp_sort <- cov_temp[index_temp]

        scus_temp <- gefp_semtree(x = model, order.by = cov_temp_sort, vcov = vcov,
                                  scores = scores_sorted, decorrelate = TRUE,
                                  sandwich = FALSE, parm = parm, cur_col = cur_col)

        functional_temp <- strucchange::catL2BB(cov_temp)
        test_statistic_temp <- functional_temp$computeStatistic(scus_temp$process)
      } else {
        test_statistic_temp <- 0
      }
      LL.within <- c(LL.within, test_statistic_temp)
      within.split <- c(within.split, i)
    }

    btn.matrix <- rbind(LL.within,
                        rep(cov_name, times = n_var),
                        rep(cur_col, times = n_var),
                        within.split)
    colnames(btn.matrix) <- c(paste("var", seq(1, n_var), sep = ""))
    rownames(btn.matrix) <- c("LR", "variable", "column", "split val")


    # ordinary lm test
    cov_sort <- droplevels(cov_sort) # drop unused levels
    levels_cov <- levels(cov_sort)
    n_levels <- length(levels_cov)

    # check bin.size if any partition reached min.bucket
    if (all(!passed_min_bucked)) {
      return(list(statistic = NA,
                  p.value = 1,
                  cutpoint = NA,
                  par.contrib = NA,
                  btn.matrix = NA))
    }

    # Get p-value, test statistic and parameter contributions
    CSP <- as.matrix(scus$process)
    CSP <- CSP[-1, , drop = FALSE]
    freq <- proportions(table(cov_sort))
    n <- NROW(CSP)
    d <- diff(rbind(0, CSP[round(cumsum(freq) * n), ]))
    par_contrib <- apply(X = d, MARGIN = 2, FUN = function(x) {sum(x^2 / freq)})
    functional <- strucchange::catL2BB(cov_sort)
    test_statistic <- sum(par_contrib)
    p_value <- functional$computePval(x = test_statistic,
                                      nproc = NCOL(scus$process))
    max_LL.within <- which.max(LL.within)

    res <- list(statistic = test_statistic,
                p.value = p_value,
                cutpoint = btn.matrix["split val", max_LL.within],
                par.contrib = par_contrib,
                btn.matrix = btn.matrix,
                best_partition = test2[, max_LL.within] == 1)

  }

  ### fluc ord
  covariate <- simus[[1]][,"ord"]
  #order cov
  index <- order(covariate)
  cov_sort <- covariate[index]
  #default arguments
  nrep = 50000
  min.bucket = 100 #minimal node size
  #code from manu
  cutpoint_ord = sctest_ordinal(cov_sort, flucs[[1]][[1]][[1]], nrep, min.bucket)$cutpoint
  #split sample
  simus[[1]][,"partition_ord"] = as.numeric(simus[[1]]$ord > cutpoint_ord)
  percentage_correct_ord = sum(simus[[1]]$partition_ord == simus[[1]]$group)/nrow(simus[[1]])  #percentage of cases that are partitioned correctly


  ### fluc num
  covariate <- simus[[1]][,"num"]
  #order cov
  index <- order(covariate)
  cov_sort <- covariate[index]
  #default arguments
  from = 0.15
  to = 1 - from
  # code from manu
  cutpoint_num = sctest_continuous(cov_sort, flucs[[2]][[1]][[1]], from, to, min.bucket)$cutpoint
  #split sample
  simus[[1]][,"partition_num"] = as.numeric(simus[[1]]$num > cutpoint_num)
  percentage_correct_num = sum(simus[[1]]$partition_num == simus[[1]]$group)/nrow(simus[[1]])  #percentage of cases that are partitioned correctly

  ### fluc cat
  covariate <- simus[[1]][,"cat"]
  #order cov
  index <- order(covariate)
  cov_sort <- covariate[index]
  #default arguments
  cov_name = "cat"
  vcov = NULL
  scores = scores_fun(model)(model)          # WLS: lavScores(), GEE: returned Scores
  parm = paste0("simuvar1|t", 1:schwellen)
  cur_col = which(colnames(simus[[1]])=="num")
  # code from manu
  simus[[1]][,"partition_cat"] = sctest_multinomial(covariate, cov_name, min.bucket, model, vcov,
                                                    scores, parm, cur_col, cov_sort, flucs[[3]][[1]][[1]])$best_partition
  #table(simus[[1]]$partition_cat,simus[[1]]$cat)
  percentage_correct_cat = sum(!simus[[1]]$partition_cat == simus[[1]]$group)/nrow(simus[[1]])

  #final reslts
  return(list(percentage_correct_num,percentage_correct_ord,percentage_correct_cat))
}

## Tests
getResultsSimulation <- function(g,.flucs){

  p_maxBB    <- strucchange::sctest(.flucs[[2]][[g]][[1]], functional = strucchange::maxBB)$p.value #dm
  p_meanL2BB <- strucchange::sctest(.flucs[[2]][[g]][[1]], functional = strucchange::meanL2BB)$p.value #cvm
  p_sumlm    <- strucchange::sctest(.flucs[[2]][[g]][[1]], functional=  strucchange::supLM(from = 0.15, to = NULL))$p.value #suplm
  p_ordwmax  <- strucchange::sctest(.flucs[[1]][[g]][[1]], functional = strucchange::ordwmax(.flucs[[1]][[g]][[1]]))$p.value[1]  #wdmo
  p_ordL2BB  <- strucchange::sctest(.flucs[[1]][[g]][[1]], functional = strucchange::ordL2BB(.flucs[[1]][[g]][[1]]))$p.value[1]  #LMo
  p_catl2bb  <- strucchange::sctest(.flucs[[3]][[g]][[1]], functional = strucchange::catL2BB(.flucs[[3]][[g]][[1]]))$p.value  #LMuo

  c(p_maxBB,p_meanL2BB,p_sumlm,p_ordL2BB,p_ordwmax,p_catl2bb)
}

## Full analysis for ONE fitted model (WLS or GEE)
analyseModel <- function(model, simus, sc) {
  tryCatch({
    if (inherits(model, "condition")) stop(conditionMessage(model))
    flucs     <- getFlucsSimulation(model, simus, sc)
    res_split <- getSplitpointsSimulation(model, simus, flucs, simus[[3]])
    names(res_split) <- c("num", "ord", "cat")
    res_test  <- sapply(1:2, function(g) getResultsSimulation(g, .flucs = flucs))
    dimnames(res_test) <- list(c("maxBB","meanL2BB","supLM","ordL2BB","ordwmax","catL2BB"),
                               c("item fluc","item nonfluc"))
    list(tests = res_test, split = res_split, error = NA_character_,
         fit_time = attr(model, "fit_time"))
  }, error = function(e) list(tests = NULL, split = NULL, error = conditionMessage(e),
                              fit_time = NA_real_))
}


################################################################################
################################################################################
################################################################################
all_results <- list()
for(nn in c(500,1000,2000)){ #500,1000,2000
  for(sc in c(1,3,4,6)) { #1,3,4,6
    ### hyperparameters:
    ii = 5;lvv = 1; ds = 0.4
    ###

    model_lav = 'Eta1 =~ simuvar1 + simuvar2 + simuvar3 + simuvar4 + simuvar5'

    iters = 500
    cl <- parallel::makeCluster(detectCores() - 1)
    parallel::clusterSetRNGStream(cl, iseed = 2026)
    # load GEE and data generation on the workers ONE AT A TIME:
    # the Rcpp build is already in Rcpp/cache (compiled by the master), but
    # sourceCpp() reads/writes its cache index, which breaks if workers do it simultaneously
    for (w in seq_along(cl)) {
      parallel::clusterEvalQ(cl[w], {
        source("data_simulation/parameter_stability/data_simu.R")
        source("rcpp/apply_GEE_rcpp.R")
        NULL
      })
    }
    doParallel::registerDoParallel(cl)

    result <- foreach(x = 1:iters, .packages = c("lavaan","psych","resample","strucchange"),
                      .noexport = gee_objs,
                      .errorhandling = "pass") %dopar% {
                        simus <- getDataSimulation(model = model_lav, mode = 'thresholds', items = ii, latvars = lvv,
                                                   n = nn, schwellen = sc, dif_items = 1, dif_size = ds)

                        # both estimators on the same data -> paired comparison
                        models <- getModelsSimulation(simus)

                        c(list(thresholds = simus$thresholds),
                          lapply(models, analyseModel, simus = simus, sc = sc))
                      }

    parallel::stopCluster(cl)


    # summarise per estimator
    per_est <- lapply(setNames(estimators, estimators), function(est) {

      ok <- sapply(result, function(r) !inherits(r, "error") && is.na(r[[est]]$error))
      result_ok <- result[ok]

      # test summary
      res_test_arr <- simplify2array(lapply(result_ok, function(r) r[[est]]$tests))   # 6 x 2 x n_ok
      resu_test <- data.frame(
        beta_error_fluc     = apply(res_test_arr[, 1, , drop = FALSE], 1, function(p) mean(p > .05, na.rm = TRUE)),
        alpha_error_nonfluc = apply(res_test_arr[, 2, , drop = FALSE], 1, function(p) mean(p < .05, na.rm = TRUE)),
        row.names = dimnames(res_test_arr)[[1]]
      )

      # split results as numeric vectors (one value per successful iteration)
      split <- lapply(c(num = "num", ord = "ord", cat = "cat"),
                      function(ty) unlist(lapply(result_ok, function(r) r[[est]]$split[[ty]])))

      list(
        n_ok         = sum(ok),
        errors       = table(vapply(result[!ok], function(r)
          if (inherits(r, "error")) conditionMessage(r) else r[[est]]$error,
          character(1))),
        test_summary = resu_test,
        split        = split,
        fit_time     = mean(sapply(result_ok, function(r) r[[est]]$fit_time), na.rm = TRUE)
      )
    })

    all_results[[paste0("n", nn, "_k", sc)]] <- c(
      list(n = nn, k = sc, n_iter = length(result), dif_size = ds),
      per_est,                              # $wls, $gee
      list(iterations = result)             # raw per-iteration output incl. thresholds
    )

    print(paste("n =",nn,"; k =",sc,
                "| ok WLS:", per_est$wls$n_ok, "| ok GEE:", per_est$gee$n_ok))
  }
}

thr_long <- do.call(rbind, lapply(all_results, function(cond) {
  do.call(rbind, lapply(seq_along(cond$iterations), function(i) {
    r <- cond$iterations[[i]]
    if (inherits(r, "error")) return(NULL)
    data.frame(n = cond$n, k = cond$k, iter = i, threshold = rownames(r$thresholds),
               r$thresholds, row.names = NULL)
  }))
}))
thr_long$diff_item1 <- thr_long$item1_g2 - thr_long$item1_g1
thr_long$diff_item2 <- thr_long$item2_g2 - thr_long$item2_g1   # should be 0 everywhere

save(all_results, thr_long, file="data_simulation/parameter_stability/res/261202_univ_parm_wls_gee.RData")


################################################################################
############################## Heatmaps ########################################
################################################################################

library(ggplot2)
library(ComplexHeatmap)
library(circlize)
out_dir <- "data_simulation/parameter_stability/res"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

anzahl    <- c("500","1000","2000")
schwellen <- c("1","3","4","6")

######################## Heatmap splitpoints ###################################

plot_splits <- function(est) {

  type <- c("num","ord","cat")
  tabs <- list()
  for (cc in 1:3) for (t in 1:2) {
    resu <- matrix(NA, 4, 3,
                   dimnames = list(c("k=1","k=3","k=4","k=6"), c("n=500","n=1000","n=2000")))
    for (n in 1:3) for (s in 1:4) {
      r <- all_results[[paste0("n", anzahl[n], "_k", schwellen[s])]][[est]]$split[[type[cc]]]
      resu[s, n] <- if (t == 1) mean(as.numeric(r)) else sum(as.numeric(r) == 1) / length(r)
    }
    tabs[[paste0(c("people","wrongsplit")[t], "_", type[cc])]] <- resu
  }

  col_fun <- colorRamp2(c(1, 0.5, 0), c("green","yellow", "red"))
  cell <- function(m) function(j, i, x, y, width, height, fill)
    grid.text(round(m[i, j], 2), x, y, gp = gpar(fontsize = 10))
  hm <- function(m, top = NULL, left = NULL)
    Heatmap(m, border = TRUE, col = col_fun, show_heatmap_legend = FALSE,
            cluster_rows = FALSE, cluster_columns = FALSE,
            rect_gp = gpar(col = "white", lwd = 2),
            top_annotation = top, left_annotation = left, cell_fun = cell(m))
  lab <- function(x) rowAnnotation(foo = anno_block(labels = x, gp = gpar(fill = "lightgrey")))

  jpeg(filename = file.path(out_dir, paste0("univ_splitpoints_heatmap_", est, ".jpg")),
       width = 5500, height = 3250, res = 600)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nr = 1, nc = 3, widths = c(1, 1, 0.2))))

  ha1 <- HeatmapAnnotation(foo = anno_block(labels = paste0("Sample portion correct classification (", toupper(est), ")"),
                                            gp = gpar(fill = "lightgrey")))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  draw(hm(tabs$people_num, ha1, lab("num")) %v% hm(tabs$people_ord, left = lab("ord")) %v%
         hm(tabs$people_cat, left = lab("cat")), newpage = FALSE)
  upViewport()

  ha2 <- HeatmapAnnotation(foo = anno_block(labels = "Split portion exact splits", gp = gpar(fill = "lightgrey")))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  draw(hm(tabs$wrongsplit_num, ha2) %v% hm(tabs$wrongsplit_ord) %v% hm(tabs$wrongsplit_cat),
       newpage = FALSE)
  upViewport()

  lgd <- Legend(at = c(0, 1), col_fun = col_fun, legend_height = unit(5, "cm"), title = "Percentage")
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 3))
  draw(lgd, x = unit(0.5, "npc"), y = unit(0.5, "npc"), just = "center")
  upViewport()
  upViewport()
  dev.off()
}

######################## Heatmap: tests (alpha/beta) ###########################

tests  <- c("maxBB", "meanL2BB", "supLM", "ordL2BB", "ordwmax", "catL2BB")
labels <- c("DM", "CvM", "maxLM", "maxLMo", "WDMo", "LMuo")
ns <- c(500, 1000, 2000)
ks <- c(1, 3, 4, 6)

# 4 x 3 matrix (k x n) of one error rate for one test and one estimator
getTestTab <- function(test, col, est) {
  m <- sapply(ns, function(nn) sapply(ks, function(sc)
    all_results[[paste0("n", nn, "_k", sc)]][[est]]$test_summary[test, col]))
  dimnames(m) <- list(paste0("k=", ks), paste0("n=", ns))
  m
}

col_fun_alpha <- colorRamp2(c(0, 0.05, 0.1, 0.3), c("yellow", "green", "yellow", "red"))
col_fun_beta  <- colorRamp2(c(0, 0.2, 0.4), c("green", "yellow", "red"))

hm_test <- function(mat, col_fun, top = NULL, left = NULL) {
  Heatmap(mat, col = col_fun, border = TRUE, show_heatmap_legend = FALSE,
          cluster_rows = FALSE, cluster_columns = FALSE,
          rect_gp = gpar(col = "white", lwd = 2),
          top_annotation = top, left_annotation = left,
          cell_fun = function(j, i, x, y, width, height, fill)
            grid.text(sprintf("%.2f", mat[i, j]), x, y, gp = gpar(fontsize = 10)))
}

plot_tests <- function(est) {

  tab_alpha <- lapply(setNames(tests, tests), getTestTab, col = "alpha_error_nonfluc", est = est)
  tab_beta  <- lapply(setNames(tests, tests), getTestTab, col = "beta_error_fluc",     est = est)

  ht_alpha <- NULL
  ht_beta  <- NULL
  for (i in seq_along(tests)) {
    left  <- rowAnnotation(foo = anno_block(labels = labels[i], gp = gpar(fill = "lightgrey")))
    top_a <- if (i == 1) HeatmapAnnotation(foo = anno_block(labels = paste0("Alpha error (", toupper(est), ")"), gp = gpar(fill = "lightgrey")))
    top_b <- if (i == 1) HeatmapAnnotation(foo = anno_block(labels = paste0("Beta error (", toupper(est), ")"),  gp = gpar(fill = "lightgrey")))
    ht_alpha <- ht_alpha %v% hm_test(tab_alpha[[tests[i]]], col_fun_alpha, top_a, left)
    ht_beta  <- ht_beta  %v% hm_test(tab_beta[[tests[i]]],  col_fun_beta,  top_b)
  }

  jpeg(filename = file.path(out_dir, paste0("univ_tests_heatmap_", est, ".jpg")),
       width = 5500, height = 6500, res = 600)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(nr = 1, nc = 3, widths = c(1, 1, 0.2))))

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
  draw(ht_alpha, newpage = FALSE)
  upViewport()

  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 2))
  draw(ht_beta, newpage = FALSE)
  upViewport()

  lgd_list <- packLegend(
    Legend(at = c(0, 0.05, 0.1, 0.3), col_fun = col_fun_alpha, legend_height = unit(5, "cm"), title = "Alpha\nerror"),
    Legend(at = c(0, 0.1, 0.3),       col_fun = col_fun_beta,  legend_height = unit(5, "cm"), title = "Beta\nerror"),
    direction = "vertical")
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 3))
  draw(lgd_list, x = unit(0.5, "npc"), y = unit(0.5, "npc"), just = "center")
  upViewport()

  upViewport()
  dev.off()
}

for (est in estimators) {
  plot_splits(est)
  plot_tests(est)
}

# quick side-by-side table: GEE minus WLS (negative = GEE better for beta,
# closer to 0.05 is better for alpha)
diff_beta <- lapply(setNames(tests, tests), function(t)
  getTestTab(t, "beta_error_fluc", "gee") - getTestTab(t, "beta_error_fluc", "wls"))
diff_beta

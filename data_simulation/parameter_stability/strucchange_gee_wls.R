############################################################
#### Score-based parameter instability tests (strucchange)
#### WLS (lavaan) vs. GEE fitted ordinal CFA models
############################################################
library("psych")
library("resample")
library("mvtnorm")
library("faux")
library(lavaan)
library(strucchange)
library(doParallel)
library(foreach)

source("rcpp/apply_GEE_rcpp.R")          # fit_GEE() (also loaded on the workers, see below)
source("data_simulation/parameter_stability/data_simu.R")

################################################################################
################################################################################
model_lav = 'Eta1 =~ simuvar1 + simuvar2 + simuvar3 + simuvar4 + simuvar5'

fits_random <- datagen(model = model_lav, mode = 'thresholds', items = 5, latvar = 1,
                       ID = 500, times = 2, schwellen = 6, dif_items = 1, dif_size = 0.4)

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

# ------------------------------------------------------------------------------
# Fit both models and run the tests
# ------------------------------------------------------------------------------
items <- paste0("simuvar", 1:5)

# parm_pattern: "simuvar1|" -> thresholds of the DIF item,
#               "simuvar2|" -> thresholds of an invariant item
# nrep: Monte Carlo replications for the p-values of ordL2BB / ordwmax
run_tests <- function(dat, parm_pattern = "simuvar1|", nrep = 1e5) {

  # --- WLS (lavScores() supports estimator = "WLS"; not "DWLS"/"WLSMV")
  fit_wls <- cfa(model_lav, data = dat[, items], ordered = TRUE,
                 estimator = "WLS", std.lv = TRUE)

  # --- GEE: case-wise estimating functions are returned directly
  fit_gee <- fit_GEE(model_lav, dat[, items], diagonal_weight = TRUE,
                     std.lv = TRUE, verbose = FALSE)
  if (!isTRUE(fit_gee$fitting_process$converged))
    warning("GEE did not converge: its scores do not sum to zero")

  fits <- list(
    WLS = list(fit = fit_wls, scores = lavScores),
    GEE = list(fit = fit_gee, scores = function(x, ...) x$matrices$Scores)
  )

  # one empirical fluctuation process per estimator and covariate
  # (rows of dat, of the scores and of order.by are aligned: no rows are dropped)
  make_gefp <- function(f, by) {
    sc   <- f$scores(f$fit)
    parm <- grep(parm_pattern, colnames(sc), fixed = TRUE)
    gefp(f$fit, fit = NULL, scores = f$scores,
         order.by = dat[[by]], parm = parm, sandwich = FALSE)
  }

  gefps <- lapply(fits, function(f)
    list(num = make_gefp(f, "num"),
         ord = make_gefp(f, "ord"),
         cat = make_gefp(f, "cat")))

  # all six tests, as in the Monte Carlo study
  p_one <- function(g) {
    c(DM     = sctest(g$num, functional = maxBB)$p.value,                     # double max
      CvM    = sctest(g$num, functional = meanL2BB)$p.value,                  # Cramer-von Mises
      maxLM  = sctest(g$num, functional = supLM(from = 0.15))$p.value,        # supLM
      maxLMo = sctest(g$ord, functional = ordL2BB(g$ord, nrep = nrep))$p.value[1],  # ordinal LM
      WDMo   = sctest(g$ord, functional = ordwmax(g$ord))$p.value[1],         # weighted double max (ordinal)
      LMuo   = sctest(g$cat, functional = catL2BB(g$cat))$p.value)            # unordered LM (nominal)
  }

  p <- t(sapply(gefps, p_one))    # rows: WLS/GEE, columns: the six tests

  list(p = p,
       # diagnostic: should be ~0 for an exact M-estimator
       score_sums = sapply(fits, function(f) max(abs(colSums(f$scores(f$fit))))),
       gefps = gefps)
}

# ------------------------------------------------------------------------------
# Single data set
# ------------------------------------------------------------------------------

dat <- simu

res_dif <- run_tests(dat, parm_pattern = "simuvar1|")   # DIF item: should reject
res_inv <- run_tests(dat, parm_pattern = "simuvar2|")   # invariant item: should not reject

res_dif$p
res_inv$p
res_dif$score_sums   # how close the score sums are to zero at the estimates

par(mfrow = c(1, 2))
plot(res_dif$gefps$WLS$cat, main = "WLS (cat)")
plot(res_dif$gefps$GEE$cat, main = "GEE (cat)")

par(mfrow = c(1, 2))
plot(res_inv$gefps$WLS$cat, main = "WLS (cat)")
plot(res_inv$gefps$GEE$cat, main = "GEE (cat)")

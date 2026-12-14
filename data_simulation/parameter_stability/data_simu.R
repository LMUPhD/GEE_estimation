



datagen <- function(model, mode="all", dif_items=9, times=1, ID=250, 
                    korr="random", schwellen=4, items=3,latvar=3, dif_size=NULL){ 
  l <- schwellen #Anzahl an Schwellen
  m <- items #Anzahl an Items pro latente Variable
  n <- latvar #Anzahl an latente Variablen
  nlatvar = n
  nlatkor = (n^2-n)/2 
  nvar = n*m
  nvarcov = (nvar^2-nvar)/2
  
  randparams <- function(N, num.min, rnd=2, num.max=0.99) {
    random.numbers <- round(runif(min=num.min, max=num.max, N),rnd)
    random.signs   <- sample(c(1,-1), N, replace=TRUE)      
    return(random.numbers * random.signs)
  }
  
  if(mode=="none"){dif_items = 0}
  
  schwellen_probs <- function(schwellen){
    if(schwellen == 6) return(c(0.10, 0.25, 0.40, 0.60, 0.75, 0.90)  )
    if(schwellen == 5) return(c(0.10, 0.30, 0.50, 0.70, 0.90) )
    if(schwellen == 4) return(c(0.15, 0.40, 0.60, 0.85)  )
    if(schwellen == 3) return(c(0.25, 0.5, 0.75)  )
    if(schwellen == 2) return(c(0.30, 0.70)  )
    if(schwellen == 1) return(c(0.50))
    else stop("Error: Function can only produce data with 2 to 7 categories.")
  }
  
  library(plyr)
  library(psych)
  library(lavaan)
  library(faux)
  library(resample)
  
  for(i in c("saved_kappas","saved_data","saved_covs","saved_betas","saved_vars","saved_latvars","saved_errcovs")){assign(i,list())}
  
  #unterschiedliche modes:
  if(mode == "thresholds" | mode == "betas" | mode == "none"){
    if(korr=="high"){mulmin=0.8;mulmax=0.9} else if(korr=="low"){mulmin=0.1;mulmax=0.3} else if(korr=="random"){mulmin=0.1;mulmax=0.9}
    mulpis <- randparams(num.min=mulmin,num.max=mulmax, nlatkor) 
    
    if(mode == "thresholds" | mode == "none"){
      beta <- sapply(1:n, function(x)  round(runif(min=0.3,max=1.6, m),2)) #Discrimination parameter
    }
    
    if(mode == "betas" | mode == "none"){
      kappa_shift <- round(rnorm(n = nvar, mean=0, sd = 1),2) #"Erwartungswert"-Shift pro Item
      perz_kappa <- matrix(NA,ncol = l, nrow = nvar) #Perzentile, um die kappa-Parameter zu bestimmen
      for(i in 1:(nvar)){perz_kappa[i,] <- round(schwellen_probs(l) + randparams(num.min=0.01,num.max=0.05, l) ,2)}
    }
  }
  
  
  #####################################################################################
  ################# Algorithmus
  #####################################################################################
  lat_sd <- sqrt(runif(1, min = .3, max = .9))   # once, shared by both groups #claude told me to apply...
  max_tries <- 10   # per group
  h=1;g=1
  for (h in 1:times) {
    
    
    #Alle Parameter unterschiedlich
    if(mode == "all"){
      if(korr=="high"){mulmin=0.8;mulmax=0.9} else if(korr=="low"){mulmin=0.1;mulmax=0.3} else if(korr=="random"){mulmin=0.1;mulmax=0.9}
      mulpis <- randparams(num.min=mulmin,num.max=mulmax, nlatkor) 
    }
    if(mode=="betas" | mode == "all"){
      beta <- sapply(1:n, function(x)  round(runif(min=0.3,max=1.6, m),2)) #Discrimination parameter
    }
    if(mode == "thresholds" | mode == "all"){
      kappa_shift <- round(rnorm(n = nvar, mean=0, sd = 1),2) #"Erwartungswert"-Shift pro Item
      perz_kappa <- matrix(NA,ncol = l, nrow = nvar) #Perzentile, um die kappa-Parameter zu bestimmen
      for(i in 1:(nvar)){perz_kappa[i,] <- round(schwellen_probs(l) + randparams(num.min=0.01,num.max=0.05, l) ,2)}
    }
    
    #Latente Variablen erstellen
    Psi <- rnorm(ID,0,1)
    if(length(mulpis)==0){data_mtx = t(Psi)} else {
      data_mtx <- mulpis %*% t(Psi)  
    }
    data_mtx <- t(data_mtx) + matrix(rnorm(ID*nlatvar, mean=0, sd=lat_sd), ID, nlatvar) #claude told me to apply 
    Eta <- as.matrix(data_mtx[,1:n]) 
    
    
    ## Kappa Matrix erstellen
    kappa <- matrix(ncol = nvar,nrow = l);v=1 #ncol = L-1 Variablen * Items ; nrow = schwellen
    for(t in 1:n){ #time points
      for(i in 1:m){ # items
        quant <- as.vector(quantile(beta[i,t]*Eta[,t]  , probs= perz_kappa[v,])) - kappa_shift[v] 
        kappa[1:l,v] <- quant 
        v <- v+1
      }}
    kappa <- round(kappa,2)
    
    
    ## Number of dif items
    if(h>1 & dif_items > 0 & dif_items < 5){
      if(mode == "thresholds" | mode == "all"){
        kappa_new = kappa
        kappa = saved_kappas[[h-1]]
        if (is.null(dif_size)) {
          kappa[, 1:dif_items] = kappa_new[, 1:dif_items]            # old behaviour: random redraw
        } else {
          for (v in 1:dif_items) {                                  # uniform DIF of fixed size,
            t_v     <- ceiling(v / m)                               # factor of item v
            i_v     <- (v - 1) %% m + 1                             # item position within factor
            var_eta <- (if (length(mulpis) == 0) 1 else mulpis[t_v]^2) + lat_sd^2
            sd_ystar <- sqrt(beta[i_v, t_v]^2 * var_eta + 1)        # in SD units of y*
            kappa[, v] = kappa[, v] + dif_size * sd_ystar
          }
        }
      }
      if(mode=="betas" | mode == "all"){ #at least dif_items=2 needed 
        beta_new = beta
        beta = saved_betas[[h-1]]
        beta[1:dif_items] = beta_new[1:dif_items]
      }
    }
    
    
    ## Daten generieren
    probitY <- array(NA,c(ID,l,m,n)) #(ID, Schwellen, Items, Lat.Var.)
    PY <-  array(NA,c(ID,l,m,n)) 
    Pis <-  array(NA,c(ID,l+1,m,n))
    Y <- array(NA,c(ID,m,n));v=1 
    
    for (t in 1:n) { #Latvars
      for (i in 1:m) { #Items 
        for (k in 1:l) { #Schwellen
          probitY[,k,i,t] <-   beta[i,t]*Eta[,t] - kappa[k,v]  
          PY[,k,i,t] <- VGAM::probitlink(probitY[,k,i,t],inverse=T) 
          if (k == 1) Pis[,k,i,t] <- 1 - PY[,k,i,t] #P(Y=0)
          if (k > 1) Pis[,k,i,t] <- PY[,k-1,i,t] - PY[,k,i,t] 
          if (k == l) Pis[,k+1,i,t] <- PY[,k,i,t]
        }
        for(j in 1:ID){Y[j,i,t] <- sample(1:(l+1), size=1, replace=TRUE, prob=sapply(1:(l+1), function(x) Pis[j,x,i,t])  )} 
        v <- v+1
      }
    }
    
    
    #### Tabelle erzeugen & Deskriptive Statistik
    table <- matrix(ncol = nvar,nrow = ID)
    v=1
    for (t in 1:n){
      for (i in 1:m){
        table[,v] <- Y[,i,t]
        v <- v+1
      }
    }
    
    
    ############################           Ueberpruefen            ##########################################
    
    output <- sapply(1:(nvar),function(y){paste0("simuvar",y)})
    table <- as.data.frame(table)
    colnames(table) <- c(output)
    
    
    
    ##Ergebnisse Zusammenfügen!
    saved_vars[[h]] <- colVars(Eta); names(saved_vars)[[h]] <- paste0("var",h)
    saved_kappas[[h]] <- kappa; names(saved_kappas)[[h]] <- paste0("kappa",h)
    saved_covs[[h]] <- cov(Eta); names(saved_covs)[[h]] <- paste0("cov",h)
    saved_betas[[h]] <- beta; names(saved_betas)[[h]] <- paste0("beta",h)
    saved_latvars[[h]] <- data_mtx
    saved_data[[h]] <- table; names(saved_data)[[h]] <- paste0("data",h)
    
    h <- h+1
  } 
  
  fits <- list(saved_vars,saved_kappas,saved_covs,saved_errcovs,saved_betas,saved_latvars,saved_data)
  names(fits) <- c("vars","kappas","covs","err_covs","betas","latvars","data")
  return(fits)
}


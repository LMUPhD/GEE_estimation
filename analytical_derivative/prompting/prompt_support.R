#definition: 
#th ist vector of thresholds
#lv is number of categories in item
#nvar is number of items Y_i
#catvals are number of categories per item, like 
#> catvals
#[[1]]
#[1] 1 2 3 4 5
#
#[[2]]
#[1] 1 2 3 4 5
#
#[[3]]
#[1] 1 2 3 4 5
#
#[[4]]
#[1] 1 2 3 4 5
#
#[[5]]
#[1] 1 2 3 4 5
#
#[[6]]
#[1] 1 2 3 4 5
#
#[[7]]
#[1] 1 2 3 4 5
#
#[[8]]
#[1] 1 2 3 4 5
#
#[[9]]
#[1] 1 2 3 4 5

mus = unlist(lapply(1:nvar, function(x) get_mus(x, th, lv, nvar, catvals)   ))
#the values in sigma_hat are included through the combs list:
combs = rbind(  combn(1:nvar,2), lavaan::lav_matrix_vech(sigma_hat,diagonal=FALSE) ) 
joint_exps = apply(combs, 2L, function(x) get_joint_exp(x, th, lv, nvar, catvals)  ) #E(y1y2)
sigma =  joint_exps - t(  lavaan::lav_matrix_vech(tcrossprod(mus) ,diagonal=FALSE) )  #E(y1y2)-mu1mu2


### helper functions

getCols <- function(lv,nvar){
  maxcols = mincols = c()
  maxcol = mincol = 0
  for(i in 1:nvar){
    mincol = maxcol+1
    maxcol = maxcol + lv[i]-1
    mincols = c(mincols,mincol)
    maxcols = c(maxcols,maxcol)
  }
  return(cbind(mincols,maxcols))
}


get_mus <- function(var, th, lv, nvar,  catvals){  
  
  selcols = getCols(lv,nvar)
  cols = selcols[var,1]:selcols[var,2]
  p.item = th[cols] 
  catprobs.item = sapply(1:lv[var], function(x){
    if(x==1) {
      prob_cat = pnorm(p.item[1])
    }
    else if(x==lv[var]) {
      prob_cat = pnorm(tail(p.item, n=1)*-1)
    } else{ 
      prob_cat = pnorm(p.item[x]) - 
        pnorm(p.item[x-1])   
    }
    return(prob_cat)
  }) 
  
  
  
  mu = sum(sapply(1:lv[var], function(y){
    catvals[[var]][y] * catprobs.item[y]
  }))
  
  
  return(mu)
}


pbivnorm_wls <- function(x,y,rho){
  if(x==Inf & y==Inf){return(1)}
  else if(x==-Inf | y==-Inf){return(0)}
  else if(x==Inf){return(   pnorm(y)    )}
  else if(y==Inf){return(   pnorm(x)    )}
  else {return(  pbv::pbvnorm(x = x, y = y, rho = rho)   )} 
}


get_joint_exp <- function(c, th, lv, nvar, catvals){
  
  selcols = getCols(lv,nvar)
  
  #-> Ebene: Item zu Item
  cat_combs = expand.grid(1:lv[c[1]],1:lv[c[2]])
  
  vals_var1 = unlist(catvals[c[1]])
  vals_var2 = unlist(catvals[c[2]])
  
  wth1=selcols[c[1],1]:selcols[c[1],2]
  wth2=selcols[c[2],1]:selcols[c[2],2]
  th_var1 = c(-Inf,th[wth1],Inf)
  th_var2 = c(-Inf,th[wth2],Inf)
  
  #--> Ebene Kategorie-zu-Kategorie
  
  mu_joint = sum( apply(cat_combs, 1L, function(x){
    s = unlist(x+1)
    x = unlist(x)
    p_katkat = sum(pbivnorm_wls(x = th_var1[s[1]], y =th_var2[s[2]], rho = c[3]), 
                   pbivnorm_wls(x = th_var1[s[1]-1], y =th_var2[s[2]], rho = c[3])*-1,
                   pbivnorm_wls(x = th_var1[s[1]], y =th_var2[s[2]-1], rho = c[3])*-1,
                   pbivnorm_wls(x = th_var1[s[1]-1], y =th_var2[s[2]-1], rho = c[3]))
    #print(p_katkat)
    vals_var1[x[1]]*vals_var2[x[2]]*p_katkat
  }) )
  
  return(mu_joint)
}

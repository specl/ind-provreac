require(R2jags,arrow,posterior)

getDat=function(){
  source('~/git/ind-provreac/data/Gonthier16_raw_data/readGonthier16Data.R')
  dat=loadGonthier16Data()
  itemP=dat$listName=="PC50" & dat$itemName=="MC"
  itemN=dat$listName=="PC50" & dat$itemName=="MI"
  listP=dat$listName=="MC" & dat$itemName=="PC50"
  listN=dat$listName=="MI" & dat$itemName=="PC50"
  middle=dat$listName=="PC50" & dat$itemName=="PC50"
  cong=dat$listName=="MC" & dat$itemName=="MC"
  inc=dat$listName=="MI" & dat$itemName=="MI"
  dat$task=listP*1+listN*2+itemP*3+itemN*4+middle*5 + cong*6 + inc*7
  return(dat)}
  
getEmpirical=function(dat){
  m=tapply(dat$y,list(dat$sub,dat$task,dat$cond),mean)
  eff=m[,,2]-m[,,1]
  base=(m[,,1]+m[,,2])/2
  pro=eff[,1]-eff[,2]
  reac=eff[,3]-eff[,4]
  return(cbind(pro,reac))}
  

writeChain <- function(mcmcChain, filename) {
  draws <- posterior::as_draws_df(mcmcChain$BUGSoutput$sims.array)
  param_cols <- setdiff(
    names(draws)[vapply(draws, is.numeric, logical(1))],
    c(".chain", ".iteration", ".draw"))
  fields <- list()
  for (nm in param_cols) {fields[[nm]] <- arrow::field(nm, arrow::float32())}
  fields[[".chain"]]     <- arrow::field(".chain", arrow::int32())
  fields[[".iteration"]] <- arrow::field(".iteration", arrow::int32())
  fields[[".draw"]]      <- arrow::field(".draw", arrow::int32())
  
  schema_spec <- arrow::schema(fields)
  tab <- arrow::Table$create(draws)$cast(schema_spec)
  arrow::write_parquet(
    tab,
    filename,
    compression = "zstd"
  )
}

restore_jags_sims <- function(draws_df) {
  # 1. Convert to the rvars format (which groups alpha[1], alpha[2], etc.)
  drws <- posterior::as_draws_rvars(draws_df)
  
  # 2. Extract raw data from each parameter
  sims_list <- lapply(drws, function(x) {
    raw <- posterior::draws_of(x)
    
    # If it's a simple vector (1D in rvars), draws_of returns a matrix [draws, 1]
    # We want to ensure it feels like a standard JAGS matrix or array
    return(raw)
  })
  
  return(sims_list)
}


runSIWall = function(datC, prior, M){
  I = max(datC$sub)
  x <- c(-0.5, 0.5)
  
  designList <- list(datC$sub, datC$task, datC$cond)
  
  n    <- tapply(datC$y, designList, length)
  ybar <- tapply(datC$y, designList, mean)
  
  cell_means <- ave(datC$y, datC$sub, datC$task, datC$cond, FUN = mean)
  SSE        <- tapply((datC$y - cell_means)^2, designList[1:2], sum)
  
  setup <- list(
    x    = x,
    I    = I,
    n    = n,
    ybar = ybar,
    SSE  = SSE
  )
  
  mod = "
  model {
    for (i in 1:I) {
      for (j in 1:7) {
        for (k in 1:2) {
          ybar[i, j, k] ~ dnorm(alpha[i, j] + x[k] * theta[i, j], n[i, j, k] * pTau2[j])
        }
        SSE[i, j] ~ dgamma(0.5 * (n[i, j, 1] + n[i, j, 2] - 2), 0.5 * pTau2[j])
      }
    }

    for (i in 1:I) {
      theta[i, 1] <- eta[i, 3] + 0.5 * eta[i, 1]
      theta[i, 2] <- eta[i, 3] - 0.5 * eta[i, 1]
      theta[i, 3] <- eta[i, 4] + 0.5 * eta[i, 2]
      theta[i, 4] <- eta[i, 4] - 0.5 * eta[i, 2]
      theta[i, 5] <- eta[i, 5]
      theta[i, 6] <- eta[i, 6]
      theta[i, 7] <- eta[i, 7]
      
      eta[i, 1:7]   ~ dmnorm(mu, omega)
      alpha[i, 1:7] ~ dmnorm(muA, omegaA)
    }

    # Group-level priors
    for (j in 1:7) {
      mu[j]     ~ dnorm(a[j], 1 / b[j]^2)
      muA[j]    ~ dnorm(aA[j], 1 / bA[j]^2)
      pTau2[j]  ~ dgamma(0.5, 0.5 * 150^2)
    }
    
    omega  ~ dscaled.wishart(S, 2)
    omegaA ~ dscaled.wishart(SA, 2)
  }"
  
  pars = c("eta", "alpha", "omega", "omegaA")
  
  return(jags(data       = c(setup, prior), 
              parameters = pars, 
              model.file = textConnection(mod), 
              n.chains   = 4, 
              n.iter     = M, 
              n.burnin   = M / 10, 
              n.thin     = 1,
              DIC        = FALSE))
}


priorSIWall <- list(
  a=c(rep(50,2),rep(100,5)),
  b=c(rep(100,7)),
  aA=rep(700,7),
  bA=rep(1000,7),
  S=c(rep(30,2),rep(60,5)),
  SA=rep(200,7))

getMod=function(dat){
  if (!file.exists("outGonthier.parquet")){
    outGonth=runSIWall(dat,prior=priorSIWall,M=10000)
    writeChain(outGonth,"outGonthier.parquet")
  }
  draws_data <- arrow::read_parquet("outGonthier.parquet")
  outDraws <- posterior::as_draws_df(draws_data)
  outMCMC <- mcmc_list_obj <- coda::as.mcmc(draws_data)
  return(restore_jags_sims(outDraws))
}
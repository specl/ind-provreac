require(R2jags)

runSIW=function(datC,prior,M){
  
  mod = "
    model {
    for (n in 1:N) {
      Y[n] ~ dnorm(center[n], pTau2)
      center[n] <- alpha[sub[n], task[n]] + x[n] * theta[sub[n], task[n]]}

    for (i in 1:I) {
      theta[i,1] <- eta[i,3] + 0.5 * eta[i,1]
      theta[i,2] <- eta[i,3] - 0.5 * eta[i,1]
      theta[i,3] <- eta[i,4] + 0.5 * eta[i,2]
      theta[i,4] <- eta[i,4] - 0.5 * eta[i,2]
      theta[i,5] <- eta[i,5]
      theta[i,6] <- eta[i,6]
      eta[i,1:6]  ~ dmnorm(mu6[1:6], omega6)
      for (j in 1:6) {
        alpha[i,j] ~ dnorm(800, 0.001^2)}}

    for (j in 1:6){
      mu6[j] ~ dnorm(a[j],1/b[j]^2)    }
    omega6~dscaled.wishart(S,2)
    pTau2 ~ dgamma(.5,.5*150^2)
  }"
  
  setup <- list(
    N = length(datC$y),              # total number of observations
    Y = datC$y,                      # numeric vector of responses
    sub = datC$sub,                  # subject index vector (1 to S)
    task = datC$task,                # task index vector (1 to 4)
    x = datC$cond-3/2,            
    I = max(datC$sub)      # total number of subjects
  )
  
  pars = c("eta","theta","alpha","omega6")
  return(jags(data=c(setup,prior), 
              parameters=pars, 
              model.file = textConnection(mod), 
              n.chains=4,n.iter=M,n.burnin=M/10,n.thin=1)$BUGSoutput$sims.list)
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
      for (j in 1:6) {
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
      
      eta[i, 1:6]   ~ dmnorm(mu, omega)
      alpha[i, 1:6] ~ dmnorm(muA, omegaA)
    }

    # Group-level priors
    for (j in 1:6) {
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




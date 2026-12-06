require(R2jags)
require(mvtnorm)

hierExample1Dat=function(I=200,J=10){
  sub=rep(1:I,each=J)
  tMu=sort(rnorm(I,800,100))
  y=rnorm(I*J,tMu[sub],250)
  return(list("dat"=data.frame(sub,y),"true"=tMu))}


hierExample2Dat=function(I=200,J=2,K=10){
  sub=rep(1:I,each=J*K)
  cond=rep(rep(1:J,each=K),I)
  Sigma=matrix(ncol=2,c(100^2,.7*100^2,.7*100^2,100^2))
  tMu=rmvnorm(I,c(800,800),Sigma)
  y=rnorm(I*J*K,tMu[cbind(sub,cond)],250)
  return(list("dat"=data.frame(sub,cond,y),"true"=tMu))}


shrink1.mod="
  model{
    nu ~ dnorm(800,1/1000^2)
    delta ~ dgamma(.5,.5*1000^2)
    ps2 ~ dgamma(.5,.5*1000^2)
    for (i in 1:I){
      mu[i] ~ dnorm(nu,delta)}
    for (n in 1:N){
      y[n] ~ dnorm(mu[sub[n]],ps2)}
  }"

shrink2.mod="
model{
  for (j in 1:2){
    nu[j]   ~ dnorm(800,1/1000^2)}
  delta ~ dwish(R,3)
  ps2 ~ dgamma(.5,.5*250^2)
  for (i in 1:I){
    mu[i,1:2] ~ dmnorm(nu[1:2],delta)}
  for (n in 1:N){
    y[n] ~ dnorm(mu[sub[n],cond[n]],ps2)}
}"

shrink2a.mod="
model{
  for (j in 1:2){
    nu[j]   ~ dnorm(800,1/1000^2)
    delta[j] ~ dgamma(.5,.5*1000^2)}
  ps2 ~ dgamma(.5,.5*250^2)
  for (i in 1:I){
    for (j in 1:2){
      mu[i,j] ~ dnorm(nu[j],delta[j])}}
  for (n in 1:N){
    y[n] ~ dnorm(mu[sub[n],cond[n]],ps2)}
}"


shrink1.run=function(dat,M=2000){
    data=list(
      "y"=dat$y,
      "sub"=dat$sub,
      "I"=max(dat$sub),
      "N"=dim(dat)[1])
    out=jags(data=data, 
           parameters=c("mu"), 
           model.file = textConnection(shrink1.mod), 
           n.chains=1,n.iter=M,n.burnin=M/10,n.thin=1)
    return(out)}


shrink2.run=function(dat,M=2000){
  data=list(
    "y"=dat$y,
    "sub"=dat$sub,
    "cond"=dat$cond,
    "I"=max(dat$sub),
    "N"=dim(dat)[1],
    "R"=matrix(ncol=2,c(100^2,0,0,100^2)))
  out=jags(data=data, 
           parameters=c("mu","delta"), 
           model.file = textConnection(shrink2.mod), 
           n.chains=1,n.iter=M,n.burnin=M/10,n.thin=1)
  return(out)
}


shrink2a.run=function(dat,M=2000){
  data=list(
    "y"=dat$y,
    "sub"=dat$sub,
    "cond"=dat$cond,
    "I"=max(dat$sub),
    "N"=dim(dat)[1])
  out=jags(data=data, 
           parameters=c("mu","delta"), 
           model.file = textConnection(shrink2a.mod), 
           n.chains=1,n.iter=M,n.burnin=M/10,n.thin=1)
  return(out)
}

makeHierExample1=function(){
  all=hierExample1Dat()
  dat=all$dat
  out=shrink1.run(dat)
  pm=apply(out$BUGSoutput$sims.list$mu,2,mean)
  ybar=tapply(dat$y,dat$sub,mean)
  return(list("pm"=pm,"ybar"=ybar,"true"=all$true))
}

makeHierExample2=function(){
  all=hierExample2Dat()
  dat=all$dat
  out=shrink2.run(dat)
  outA=shrink2a.run(dat)
  pm=apply(out$BUGSoutput$sims.list$mu,2:3,mean)
  pmA=apply(outA$BUGSoutput$sims.list$mu,2:3,mean)
  ybar=tapply(dat$y,list(dat$sub,dat$cond),mean)
  return(list(
    "pm"=pm,
    "ybar"=ybar,
    "true"=all$true,
    "chains"=out,
    "pmA"=pmA))
}



plotHierExample1=function(out1){
  I1=length(out1$true)
  par(las=1,mgp=c(2.5,1,0))
  plot(range(out1$ybar),c(0,1),typ='n',axes=F,
       xlab="Response Time",ylab="")
  segments(out1$true,rep(.1,I1),out1$ybar,rep(.5,I1),col='grey')
  segments(out1$pm,rep(.9,I1),out1$ybar,rep(.5,I1),col='grey')
  points(out1$true,rep(.1,I1),pch=19,col='darkblue')
  points(out1$ybar,rep(.5,I1),pch=19,col='darkred')
  points(out1$pm,rep(.9,I1),pch=19,col='darkgreen')
  axis(1)
  axis(2,at=c(.1,.5,.9),lab=c("T","O","H"))
  mtext(side=3,adj=0,cex=1.1,"A.")
  par(las=0,mgp=c(2.5,1,0))
  range=range(out1$ybar)
  o=order(out1$ybar)
  plot(out1$ybar[o],out1$pm[o],xlim=range,ylim=range,
       ylab="Model (Posterior Mean)",
       xlab="Observed (Sample Mean)",pch=19)
  lines(out1$ybar[o],out1$pm[o])
  abline(0,1)
  mtext(side=3,adj=0,cex=1.1,"B.")
  }

  
plotHierExample2=function(out2){    
  par(las=0)
  xl=range(out2$ybar)
  plot(out2$ybar,xlim=xl,ylim=xl,
       ylab="Sample Means, Task 2",
       xlab="Sample Means, Task 1",pch=19,cex=.7,col='darkred')
  mtext(side=3,adj=0,cex=1.1,"A.")
  plot(out2$pmA,xlim=xl,ylim=xl,ylab="Univariate, Task 2",
       xlab="Univariate, Task 1",
       pch=19,cex=.7,col='darkblue')
  center=colMeans(out2$pmA)
  points(center[1],center[2],pch=21,cex=2,bg="yellow")
  mtext(side=3,adj=0,cex=1.1,"B.")
  plot(out2$pm,xlim=xl,ylim=xl,ylab="Bivariate, Task 2",
       xlab="Bivariate, Task 1",
       pch=19,cex=.7,col='darkgreen')
  abline(lm(out2$pm[,2]~out2$pm[,1]),lty=2)
  mtext(side=3,adj=0,cex=1.1,"C.")
}

library(MASS)
#polynomial<-function(){
  x0<-c(1,1,1,1,1)
  x1<-c(7,6,5,5,3)
    x2<-c(4,8,7,4,7)
      x<-matrix(c(x0,x1,x2),ncol=3)
        y<-c(11,28,30,18,13)
          p<-y/100 
          z<-log(y)
            var<-diag(p,ncol=5)
              gsigma<-solve(var)-x0%*%t(x0)
              dsigma<-ginv(gsigma)
              beta1<-solve(t(x)%*%dsigma%*%x)%*%(t(x)%*%dsigma%*%z)
              beta1
              p1<-exp(x%*%beta1)/100
              p1
              berch2<-sum(x1*p1*100)
              berch2
                var1<-diag(p1,ncol=5)
                var1
                  gsigma1<-solve(var1)-x0%*%t(x0)
                  dsigma1<-ginverse(gsigma1)
                  z1<-log(100*p1)+(y-100*p1)/(100*p1*(1-p1))
                  beta2<-ginverse(t(x)%*%dsigma1%*%x)%*%(t(x)%*%dsigma1%*%z1)	
                  return(beta1,dsigma,gsigma,p1,berch2,z,z1,beta2)
#}
################################  
  
  
polynomial()
x0<-c(1,1,1,1,1)
x1<-c(7,6,5,5,3)
x2<-c(4,8,7,4,7)
x<-matrix(c(x0,x1,x2),ncol=3)
y<-c(11,28,30,18,13)
p<-matrix(nrow=5,ncol=10)
berch2<-matrix(nrow=1,ncol=10)
berch4<-matrix(nrow=1,ncol=10,0)
kia2<-matrix(nrow=1,ncol=10,0)
beta1<-c(0.86885421,0.08808185,0.18287076)
kia2<-matrix(nrow=1,ncol=10,0)
beta<-matrix(nrow=3,ncol=10,0)
beta[,1]<-(beta1)
p[ ,1]<-exp(x%*%beta[ ,1])/100
z<-matrix(nrow=5,ncol=10,0)
for (i in 1:9){
  z[ ,i]<-log(100*p[ ,i])+(y-100*p] ,i])/(100*p[ ,i]*(1-p[ ,i]))
  beta[ ,i+1]<-solve(t(x)%*%dsigma[,i]%*%x)%*%(t(x)%*%dsigma[,i]%*%z[ ,i]) 
  p[ ,i+1]<-(exp(x%*%beta[ ,i+1]))/100
  berch1<-sum(y*x1)
  berch2[ ,i]<-sum(100*x1*p[ ,i])
  berch3<-sum(x2*y)
  berch4[ ,i]<-sum(x2*p[ ,i]*100)
  kia2[ ,i]<-sum((100*p[ ,i]-y)^2/100*p] ,i])
}
beta
berch1
berch2
berch3
berch4
z 
###################################################
######################################################3

################################################



BNVSA=function(){
  M=X=y=matrix(c(rep(0,45)),ncol=5)
  y=matrix(c(27,1,15,67,11,34,7,4,10,15,1,4,20,1,10,5,0.025,1,57,13,25,128,25,54,21,1,20,25,
             6,13,176,10,39,14,2,13,834,139,301,2379,291,754,496,63,326),ncol=5)
  yy=y
  ry=0
  wl=lw=c(rep(0,9))
  l=c(10.25,7.25,2.67,2.87,1.35,2.57,1.89,5.46,2.9)
  for (i in 1:9){
    wl[i]=pnorm(l[i],mean(l),sqrt(var(l)))
  }
  ry=sum(wl)
  for(j in 1:9){
    lw[i]=wl[i]/ry
  }
  #return(lw)
  #return(yy)
  r=c(0,0,0,0,0)
  #return(r)
  lkernel=c(rep(0,9))
  x=matrix(c(1,1,1,1,1,1,1,1,1,-1,-1,-1,0,0,0,1,1,1),ncol=2)
  z0=z1=z2=matrix(c(rep(0,36)),ncol=4)
  sigmaeb=matrix(c(rep(0,36)),ncol=4)
  #return(z)
  lkernel[1]=lw[1]
  lkernel[2]=lw[2]
  lkernel[3]=lw[3]
  lkernel[4]=lw[4]
  lkernel[5]=lw[5]
  lkernel[6]=lw[6]
  lkernel[7]=lw[7]
  lkernel[8]=lw[8]
  lkernel[9]=lw[9]
  #return(lkernel)
  gamma=c(rep(0,4))
  gamma1=c(rep(0,4))
  ss=sum(lkernel)
  #return(ss)
  eta=eta1=eata1=eeta=etaeb=etaeb1=etastareb1=matrix(c(rep(0,36)), ncol=4)
  #for(m in 1:2){
  for(i in 1:9){
    for(j in 1:5){
      M[i,j]=y[i,j]/(sum(y[i,]))
      X[i,j]=M[i,j]*(1-M[i,j])}}
  MX=rbind(M,X)
  #return(MX)
  for(j in 1:5){
    r[j]=((sum(M[,j])/9)*(sum(X[,j])/9))/((sum(M[,j])/9)*(1-(sum(M[,j])/9))-(sum(X[,j])/9))}
  #return(r)
  for(i in 1:9){
    for(j in 1:4){
      eta[i,j]=log(y[i,j]/y[i,5])
      etaeb[i,j]=log(r[j]+y[i,j])+(.5/(r[j]+y[i,j]))-log(r[5]+y[i,5])-(0.5/(r[5]+y[i,5]))
      sigmaeb[i,j]=1/(r[j]+y[i,j])+1/(r[5]+y[i,5])}}
  #return(etaeb)
  betaeb0=matrix(c(rep(0,8)),ncol=4)
  pi=c(0,0,0,0)
  for(j in 1:4){
    betaeb0[,j]=solve(t(x)%*%solve(diag(sigmaeb[,j],ncol=9))%*%x)%*%(t(x)%*%solve(diag(sigmaeb[,j],ncol=9))%*%etaeb[,j])
    pi[j]=lkernel^2%*%sigmaeb[,j]
  }
  #eturn(pi)
  #return(betaeb0)
  z0=x%*%betaeb0
  #return(z0)
  #return(sigma)
  #return(etaeb)
  for (j in 1:4){
    gamma[j]=lkernel%*%(eta[,j])
    #-z0[,j])
  }
  #return(gamma)
  for(i in 1:9){
    for (j in 1:4){
      etaeb1[i,j]=etaeb[i,j]
      #-gamma[j]
    }}
  #return(etaeb1)
  betaeb1=matrix(c(rep(0,8)),ncol=4)
  for(j in 1:4){
    betaeb1[,j]=solve(t(x)%*%solve(diag(sigmaeb[,j],ncol=9))%*%x)%*%(t(x)%*%solve(diag(sigmaeb[,j],ncol=9))%*%etaeb1[,j])}
  var1=var2=var3=var4=matrix(c(rep(0,16)),ncol=4)
  var1=solve(t(x)%*%solve(diag(sigmaeb[,1],ncol=9))%*%x)
  var2=solve(t(x)%*%solve(diag(sigmaeb[,2],ncol=9))%*%x)
  var3=solve(t(x)%*%solve(diag(sigmaeb[,3],ncol=9))%*%x)
  var4=solve(t(x)%*%solve(diag(sigmaeb[,4],ncol=9))%*%x)
  varr=rbind(var1,var2,var3,var4)
  #return(varr)
  #return(betaeb1)
  z1=x%*%betaeb1
  #return(z1)
  for (i in 1:9){
    for(j in 1:4){
      etastareb1[i,j]=etaeb1[i,j]-z1[i,j]
    }}
  #return(etastareb1)
  for (j in 1:4){
    gamma1[j]=lkernel%*%etastareb1[,j]}
  #return(gamma)
  #eturn(gamma1)
  li=ui=c(0,0,0,0)
  li=gamma1-sqrt(2*qf(.95,2,7)*pi)
  ui=gamma1+sqrt(2*qf(.95,2,7)*pi)
  i=cbind(li,gamma1,ui)
  #return(i)
  #return(etastareb1)
  betaeb1=matrix(c(rep(0,8)),ncol=4)
  for(i in 1:9){
    for(j in 1:4){
      eta1[i,j]=exp(z1[i,j]+gamma1[j])}}
  #return(eta1)
  b=c(rep(0,9))
  for(i in 1:9){
    b[i]=1/(1+sum(eta1[i,]))}
  #return(b)
  estim=rbind(sigmaeb,betaeb1)
  #return(estim)
  for(i in 1:9){
    for(j in 1:4){
      eta1[i,j]=eta1[i,j]*b[i]}}
  #return(eta1)
  expectvalue=p=matrix(c(rep(0,45)),ncol=5)
  p[,1]=eta1[,1]
  p[,2]=eta1[,2]
  p[,3]=eta1[,3]
  p[,4]=eta1[,4]
  p[,5]=b
  for (i in 1:9){
    for (j in 1:5){
      expectvalue[i,j]=p[i,j]*(sum(y[i,]))}}
  y=expectvalue
  #}
  return(expectvalue)
  #return(p)
  kai2=sum((yy-expectvalue)^2/expectvalue)
  return(kai2)
}
BNVSA()




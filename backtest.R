"backtest" <- function(m1,rt,orig,h,xre=NULL,fixed=NULL,inc.mean=TRUE){
# m1: is a time-series model object
# orig: is the starting forecast origin
# rt: the time series
# xre: the independent variables
# h: forecast horizon
# fixed: parameter constriant
# inc.mean: flag for constant term of the model.
#
# error is the difference between actual value and predicted value.
# fitted value is not a part of the equation
  
regor=c(m1$arma[1],m1$arma[6],m1$arma[2])
seaor=list(order=c(m1$arma[3],m1$arma[7],m1$arma[4]),period=m1$arma[5])
T=length(rt)
if(orig > T)orig=T
if(h < 1) h=1
rmse=rep(0,h)
mabso=rep(0,h)
nori=T-orig
err=matrix(0,nori,h)

forecast = matrix(0,nori,h)
data = matrix(0,nori,h)

jlast=T-1


for (n in orig:jlast){
 jcnt=n-orig+1
 x=rt[1:n]
 if (is.null(xre))
  pretor=NULL else pretor=xre[1:n]
 mm=arima(x,order=regor,seasonal=seaor,xreg=pretor,fixed=fixed,include.mean=inc.mean)
 if (is.null(xre))
 nx=NULL else nx=xre[(n+1):(n+h)]
 fore=predict(mm,h,newxreg=nx)
 kk=min(T,(n+h))
# nof is the effective number of forecats at the forecast origin n.
 nof=kk-n
 pred=fore$pred[1:nof]
 obsd=rt[(n+1):kk]
 err[jcnt,1:nof]=obsd-pred
  forecast[jcnt,1:nof]=pred
  data[jcnt,1:nof]=obsd
}
#
for (i in 1:h){
iend=nori-i+1
tmp=err[1:iend,i]
mabso[i]=sum(abs(tmp))/iend
rmse[i]=sqrt(sum(tmp^2)/iend)
}
print("RMSE of out-of-sample forecasts")
print(rmse)
print("Mean absolute error of out-of-sample forecasts")
print(mabso)
backtest <- list(origin=orig,error=err,data=data,forecast=forecast,rmse=rmse,mabso=mabso)
}


#perform correlation test between each variable
corTestAll <- function(xx)
{
  #init empty columns for results
  column1=character()
  column2=character()
  pvalue=numeric()
  
  #  spearman=numeric()
  
  #loop through all columns doing pairs
  for(x in 1:ncol(xx) ) {
    for(y in x:ncol(xx) ){
      if( x != y ) {
        xname = names(xx[x])
        yname = names(xx[y])
        t = with( xx, cor.test(x=get(xname),y=get(yname), alternative="two.sided",method="pearson",conf.level=.95))
        
        column1 <- c(column1,xname)
        column2 <- c(column2,yname)
        pvalue <- c(pvalue,signif(t$p.value,3))
        
        #t = with( xx, cor.test(x=get(xname),y=get(yname), alternative="two.sided",method="spearman",conf.level=.95))
        #spearman <- c(spearman,signif(t$p.value,3))
      }
    }
  }
  
  #combine into one table
  #rr = data.frame(xnames,ynames,pearson,spearman)
  rr = data.frame(column1,column2,pvalue)
  return(rr)
}

## for smoothing a time series to see trend
## use this in filtered <- filter(data, filter)
make_filter <- function(n){
  
  a = 1 + 2*n
  filter <- rep(1/a,a)
  return (filter)
}


skewnessTest<-function(data) 
{
  rc = list()
  sk = timeDate::skewness(data)
  T = length(data)
  tm3=sk/sqrt(6/T)
  p = 2*(1-pnorm(abs(tm3)))
  
  rc$skewness = sk
  rc$T = T
  rc$t.val = tm3
  rc$p.val = p
  return(rc)
}

kurtosisTest<-function(data,k=NA)
{
  rc = list()
  if( is.na(k) ){
    k = timeDate::kurtosis(data)
  }
  T = length(data)
  tk=k/sqrt(24/T)
  p = 2*(1-pnorm(abs(tk)))
  
  rc$kurtosis = k
  rc$T = T
  rc$t.val = tk
  rc$p.val = p
  return(rc)
}

#test for constant mean by testing 1st difference for mean=0
meanTest<-function(data)
{
  T = length(data)
  midpt = T/2
  
  d1 = data[1:midpt]
  d2 = data[midpt:length(data)]
  
  rc = t.test(d1,d2)
  
  return(rc)
}

varianceTest<-function(data)
{
  #split data into 2 groups, get variance of each, conduct F test of ratio
  #degress of freedom = num-1, denom-1
  
  T = length(data)
  #m = median(data)
  #d1 = data[data < m]
  #d2 = data[data >= m]

  midpt = T/2
  d1 = data[1:midpt]
  d2 = data[midpt:length(data)]
  
  s1 = var(d1)
  df1 = length(d1)-1
  
  s2 = var(d2)
  df2 = length(d2)-1

  #want largest value in numerator so F is an upper tail test
  if( s1>s2) {
    num=s1
    numdf=df1
    denom=s2
    denomdf=df2
  } else {
    num=s2
    numdf=df2
    denom=s1
    denomdf=df1
  }

  F = num/denom
  p = 1-pf(F,numdf,denomdf)
  #two tailed test
  p = p*2   
  
  rc = list()
  rc$T = T
  rc$F = F
  rc$p.value = p

  return(rc)
}

parameterTest <- function(model,data)
{
  #remove insignificant parameters
  #intercept is insignificant
  se = sqrt(diag(model$var.coef))
  t = model$coef/se
  signif(t,3)
  
  len = length(data)
  df = len - 1 - length(t)
  pval = (1-pt(abs(t),df=df))*2
  signif(pval,3)
  
  rc = list()
  rc$t = t
  rc$pval_t = pval
  
  pval = (1-pnorm(abs(t)))*2
  signif(pval,3)

  rc$pval_z = pval
  
  return(rc)
}

largestResidual <- function(model)
{
  min = which.min(model$residuals)
  max = which.max(model$residuals)
  rc = max
  
  if( abs(model$residuals[min]) > abs(model$residuals[max])) {
    rc = min  
  }
  return(rc)
}

acfSimpleTest <- function(m,k)
{
  T = m$n.used
  acf = m$acf
  
  tt = sqrt(T)*acf[k]
  tt
  
  p = 1-pt(abs(tt),df=T-1)
  p
  
  rc = list(t=tt,p.val=p)
  return(rc)
}


acfTest <- function(m,k)
{
  #number of items
  T = m$n.used
  acfk = m$acf[k]
  
  
  if( k == 1) {
    #same as simple
    sum =1/sqrt(T)
  }
  
  else {
    sum = 0
    for(i in 1:(k-1)) {
      a = m$acf[i]
      sum = sum + a^2
    }
    sum = sum * 2
    sum = sum + 1
    sum = sum / T
    sum = sqrt(sum)
  }
  
  tt = acfk/sum
  
  tt
  
  p = 1 - pt(abs(tt),df=T-1)
  p
  
  rc = list(t=tt,p.val=p)
  return(rc)
}

# shows autocorrelation. look for individual lags
acfIndividual <- function(data) {
  
  m = acf(data)
  pp = list() 
  l = length(m$acf)
  for( k in 1:l) {
    pp[[k]] = acfTest(m,k)
  }
  return(pp)
}

# calculate period
period <- function(c) {
  
  #get real and imaginary components
  r = Re(c)
  j = Im(c)
  
  #magnitude
  m = sqrt(r^2 + j^2)
  period = (2 * pi)/acos(r/m)
  
  return( period )
}


#
# tsdata is the original time series data
# mm is the modell from arima()
# mp is the predictions from predict(mm)
# last is to restrict plot to the last n steps of tsdata
plot_arima <- function( tsdata, mm, mp, xlab=NA, ylab=NA, main = NA, last=0, includeFit=1, includeForecast = 0) {
  
  rc = list()
  
  #build new x axis to include forecast
  freq = frequency(tsdata)
  steps = length(mp$pred)
  len = length(tsdata)
  ymin = min(tsdata)
  ymax = max(tsdata)
  
  #convert time series dates
  tt = time(tsdata)
  start = 1
  
  #build subset of series to use
  if( last > 0 ) {
    start = len-last+1
  }
  
  #start and end of time series
  #dx = range of x values of original data
  #px = range of x values of predicted data
  #ax = range of all x values, used for setting limits on plot
  
  dx = tt[start:len]
  data = tsdata[start:len]
  ff = fitted(mm)
  ff = ff[start:len]
  
  #predicted x an y values
  pstart = tt[len] + 1/freq
  px = seq(from = pstart, to = pstart+(steps-1)/freq, by=1/freq)
  
  #all x
  ax = c(dx,px)
  if( includeForecast == 0 ){
    ax = dx
  }
  
  #plot confidence interval
  #make polygon where coordinates start with lower limit and 
  # then upper limit in reverse order
  
  lcl=mp$pred-1.96*mp$se
  lcl
  ucl=mp$pred+1.96*mp$se
  ucl
  
  #for joining data to predictions
  jx = c(dx[length(dx)],px[1])
  jy = c(data[length(data)],mp$pred[1])
  
  jlcl = c(data[length(data)],lcl[1])
  jucl = c(data[length(data)],ucl[1])
  
  
  #plot fitted values
  plot(x=dx,y=data,type="l",ylim=c(ymin,ymax),xlim=c(ax[1],ax[length(ax)]),xlab=xlab,ylab=ylab,main=main)
  
  if( includeFit != 0) {
    lines(x=dx,y=ff,col="red")
  }
  
  if( includeForecast != 0 ) {
    polygon(c(px,rev(px)),c(lcl,rev(ucl)),col = "grey75", border = FALSE)
    polygon(c(jx,rev(jx)),c(jlcl,rev(jucl)),col = "grey75", border = FALSE)
    lines(x=jx,y=jy,col="blue")
    lines(mp$pred, col = "blue")
    
  } else {
    legend("topleft", lty=1, col=c("black","red"), 
           c("Data","Fitted"))
  }
  
  if( includeFit != 0 && includeForecast != 0 ) {
    legend("topleft", lty=1, col=c("black","red","blue"), 
           c("Data","Fitted", "Forecast"))
  
    } else if( includeFit != 0) {
  
      legend("topleft", lty=1, col=c("black","red"), 
             c("Data","Fitted"))
    
    } else if( includeForecast != 0) {
      
      legend("topleft", lty=1, col=c("black","blue"), 
             c("Data","Forecast"))
    }
  
  #add red lines on borders of polygon
  #lines(newx, ucl, col="red",lty=2)
  #lines(newx, lcl, col="red",lty=2)
  
  rc$lcl=lcl
  rc$ucl=ucl
  rc$pred=mp$pred
  
  return(rc)
}

plot_garch <- function( data, mp, xlab=NA, ylab=NA, main = NA, last=0) {
  
  rc = list()
  
  #build new x axis to include forecast
  len = length(data)
  pred = mp$meanForecast
  se = mp$meanError
  
  
  #convert time series dates
  start = 1
  #build subset of series to use
  if( last > 0 ) {
    start = len-last+1
  }
  
  #data values to plot
  d = data[start:len]
  
  #range of x values for predictions
  px = seq( from=length(d)+1, to=length(d)+length(pred), by=1 )
  xx = seq(from=1,to=length(d), by=1)
  
  
  #plot confidence interval
  #make polygon where coordinates start with lower limit and 
  # then upper limit in reverse order
  
  lcl=pred-1.96*se
  lcl
  ucl=pred+1.96*se
  ucl
  
  ymin = min(d,pred,lcl)
  ymax = max(d,pred,ucl)
  
  #plot data values
  #plot(x=xx,y=d,type="l",ylim=c(ymin,ymax),xlim=c(1,length(d)+length(pred)),xlab=xlab,ylab=ylab,main=main)
  plot(x=xx,y=d,type="l",ylim=c(ymin,ymax),xlim=c(1,length(d)+length(pred)),xlab=xlab,ylab=ylab,main=main)
  
  polygon(c(px,rev(px)),c(lcl,rev(ucl)),col = "grey75", border = FALSE)
  #polygon(c(jx,rev(jx)),c(jlcl,rev(jucl)),col = "grey75", border = FALSE)
  #lines(x=jx,y=jy,col="blue")
  lines(x=px,y=pred, col = "blue")
  legend("topleft", lty=1, col=c("black","blue"), 
         c("Data","Forecast"))
  
  rc$lcl=lcl
  rc$ucl=ucl
  rc$pred=pred
  
  return(rc)
}


#
# tsdata is the original time series data
# m = model from arima(tsdata)
# b = results from backtest(tsdata,m, offset, ...)
# offset = number of steps back to predict
# last = number of steps back from offset limit plot
plot_backtest <- function( tsdata, m, b, offset, last=0,xlab=NA,ylab=NA,main=NA) {
  
  #forecast data is in a matrix, columns by step size?
  f = b$forecast[,1]
  start = 1
  
  #last is offset x steps before offset
  if( last != 0) {
    start = offset - last
    if( start < 1) {
      start = 1
    }
  }
  
  #get times
  tt = time(tsdata)
  freq = frequency(tsdata)
  
  #get time at offset
  ox = tt[offset]
  
  #get time at start
  sx = tt[start]
  
  #convert offset into year and month
  oy = trunc(ox)
  om = round((ox-oy)*freq)+1
  
  #convert start into year and month
  sy = trunc(sx)
  sm = round((sx-sy)*freq)+1
  
  #new data series containing subset
  ssdata = tsdata[start:length(tsdata)]
  dts = ts(ssdata,start=c(sy,sm),frequency=freq)
  
  #predicted  time series
  pts = ts(f,start=c(oy,om),frequency=freq)
  ff = fitted(m2)
  fts = ff[start:length(ff)]
  fts = ts(ff,start=c(sy,sm),frequency=freq)
  
  plot(dts,type="l",xlab=xlab,ylab=ylab,main=main)
  lines(fts,type="l",col="red")
  lines(pts,type="l",col="blue")
  legend("topleft", lty=1, col=c("black","red", "blue"), 
         c("Data","Fitted", "Forecast"))
  
}

plot_density <- function(data, title, xlab=NULL, ylab=NULL)
{
  mybinsize <- IQR(data)/4
  mymean <- mean(data)
  mysd <- sd(data)
  mymin <- min(data)-mysd*5
  mymax <- max(data)+mysd*5
  mynorm <- rnorm(10000,mean=mymean,sd=mysd)
  mymin2 <- min(mynorm)
  mymax2 <- max(mynorm)
  if (mymin2<mymin)
  {
    mymin<-mymin2
  }
  if (mymax2>mymax)
  {
    mymax<-mymax2
  }
  mybins <- seq(mymin,mymax,mybinsize)
  
  d1 = density(data)
  plot(d1$x,d1$y,type='l',xlim=c(mymin,mymax),xlab=xlab,ylab=ylab,main=title)
  
  myhist <- hist(mynorm, plot=FALSE, breaks=mybins)
  points(myhist$mids, myhist$density, type="l", col="blue", lwd=2)
}

HistogramResiduals <- function(forecasterrors, title)
{
  mybinsize <- IQR(forecasterrors)/4
  mymean <- mean(forecasterrors)
  mysd <- sd(forecasterrors)
  mymin <- min(forecasterrors)-mysd*5
  mymax <- max(forecasterrors)+mysd*5
  mynorm <- rnorm(10000,mean=mymean,sd=mysd)
  mymin2 <- min(mynorm)
  mymax2 <- max(mynorm)
  if (mymin2<mymin)
  {
    mymin<-mymin2
  }
  if (mymax2>mymax)
  {
    mymax<-mymax2
  }
  mybins <- seq(mymin,mymax,mybinsize)
  hist(forecasterrors, col="red", freq=FALSE, breaks=mybins,main=title)
  myhist <- hist(mynorm, plot=FALSE, breaks=mybins)
  points(myhist$mids, myhist$density, type="l", col="blue", lwd=2)
}

plot_decomp <-function(tdx,data,decomp,xlab="Year",ylab="decomp",main="decomp")
{
  plot(x=tdx,y=data, type="l", xlab=xlab, ylab=ylab,main=main)
  lines(decomp$time.series[,2],col="red")
  lines(decomp$time.series[,1]+mean(data),col="blue")
  legend("topleft", lty=1, col=c("black","blue","red"), 
         c("Data","Seasonal Pattern", "Trend"))
}

plot_smoothed<-function(tdx,data,title) {
  f = make_filter(4)
  trend = filter(data,filter=f)
  plot(x=tdx,y=data,xlab='year',ylab='data',type='l',main=title)
  lines(x=tdx,trend,lwd=2,type="l", col="red")
  legend("topleft", lty=1, col=c("black","red"), 
         c("Data","Smoothed"))
}


#data and forecast are just simple vectors, no models
plot_forecast <- function(data, forecast, last, title, xlab=NULL, ylab=NULL ) {
  
  start=1
  if( last != 0){
    start=length(data)-last+1
  }
  
  dx = seq(start,length(data))
  px = seq(length(data)+1, length(data)+length(forecast))
  toplot = data[start:length(data)]
  ymin = min(toplot,forecast)
  ymax = max(toplot,forecast)
  dx = dx - start+1
  px = px - start+1
  #print(dx)
  #print(px)
  xlim=c(1,length(dx)+length(px))
  dx = dx - length(dx)
  px = px - length(dx)
  xlim = xlim-length(dx)
#  plot(x=dx, y=toplot, type="l",ylim=c(ymin,ymax),xlim=c(1,length(dx)+length(px)),ylab=ylab,xlab=xlab,main=title)
  plot(x=dx, y=toplot, type="l",ylim=c(ymin,ymax),xlim=xlim,ylab=ylab,xlab=xlab,main=title)
  lines(x=px,y=forecast, col = "blue")
  legend("topleft", lty=1, col=c("black","blue"), 
         c("Data","Forecast"))
}

forecast_var <- function(m,h)
{
  data = m$data
  names(data) = names(m$data)
  xy = dim(data)
  nrow = xy[1]
  ncol = xy[2]
  
  #matrix of forecasts
  fm = matrix(ncol=ncol,nrow=h,data=rep(0,ncol*h))
  names(fm) = names(m$data)
  
  order = m$order
  index = nrow-order
  
  #initialize window
  w = matrix(nrow=order,ncol=ncol)
  
  #data used for forecast
  #  w[1:order,] = data[index:nrow,]
  #must do in reverse order (last elements are the newest)
  for( i in 1:order) {
    j = order-i+1
    index = index+1
    #print(j)
    #print(index)
    w[j,] = data[index,]
  }
  
  f = rep(0,ncol)
  
  #build forecast 1 step at a time
  for(i in 1:h) {
    
    if( i > 1) {
      #roll rows down one
      w[2:order,] = w[1:(order-1),]
      
      #last forecast is newest value
      w[1,] = t(f)
    }
    
    #convert to a 1 column vector, but ordered by row (variable), not column
    #want the vector to be ordered
    #[v1(t-1),v2(t-1),..,v1(t-2),v2(t-2),...)]
    w2 = t(w)
    dim(w2) = c(ncol*order,1)  
    
    #calculate the forecast
    f = phi %*% w2
    
    f = f + ph0
    
    #save forecast
    fm[i,] = t(f)
  }
  
  return(fm)
}

roots <- function(m)
{
  poly=c(1,-m$coef)
  s=polyroot(poly)
  signif(s,3)

  return(s)
}


#dummy function to make multi-line comments possible
cc <- function(x) { invisible(x)}



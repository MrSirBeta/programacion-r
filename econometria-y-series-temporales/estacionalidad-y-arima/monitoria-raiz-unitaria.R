library(forecast); library(urca); library(dynlm)

ARIMA1.1.0=ts(scan(file.choose(),skip=1),freq=1)#leer ARIMA110.SIMUL.txt
plot(ARIMA1.1.0); acf(ARIMA1.1.0,ci.type="ma")

####################################################
#Recorte de la serie para usar sólo n= 191 datos
####################################################
n=length(ARIMA1.1.0)-10
yt=ts(ARIMA1.1.0[1:n],freq=1)
plot(yt); acf(yt,ci.type="ma")


#######################################################
#Pruebas de raíz unitaria
#######################################################
DFcaso1=ur.df(yt,lags=0,type="none"); summary(DFcaso1)
mDFcaso1=dynlm(d(yt)~L(yt,1)-1)
AIC(mDFcaso1); BIC(mDFcaso1)

DFcaso2=ur.df(yt,lags=0,type="drift"); summary(DFcaso2)
mDFcaso2=dynlm(d(yt)~L(yt,1))
AIC(mDFcaso2); BIC(mDFcaso2)

DFcaso3=ur.df(yt,lags=0,type="trend"); summary(DFcaso3)
mDFcaso3=dynlm(d(yt)~L(yt,1)+trend(yt,scale=F))
AIC(mDFcaso3); BIC(mDFcaso3)

pmax=floor(n^0.25)+1 #define número máximo de p en testes ADF
ADFcaso1AIC=ur.df(yt,lags=pmax,type="none",selectlags ="AIC"); summary(ADFcaso1AIC)
mADFcaso1AIC=dynlm(d(yt)~L(yt,1)+L(d(yt),1)-1)
AIC(mADFcaso1AIC); BIC(mADFcaso1AIC)

ADFcaso1BIC=ur.df(yt,lags=pmax,type="none",selectlags ="BIC") #da mismo modelo que con AIC
summary(ADFcaso1BIC) 

ADFcaso2AIC=ur.df(yt,lags=pmax,type="drift",selectlags ="AIC"); summary(ADFcaso2AIC)
mADFcaso2AIC=dynlm(d(yt)~L(yt,1)+L(d(yt),1))
AIC(mADFcaso2AIC); BIC(mADFcaso2AIC)

ADFcaso2BIC=ur.df(yt,lags=pmax,type="drift",selectlags ="BIC") #da mismo modelo que con BIC 
summary(ADFcaso2BIC)

ADFcaso3AIC=ur.df(yt,lags=pmax,type="trend",selectlags ="AIC"); summary(ADFcaso3AIC)
mADFcaso3AIC=dynlm(d(yt)~L(yt,1)+L(d(yt),1)+trend(yt,scale=F))
AIC(mADFcaso3AIC); BIC(mADFcaso3AIC)

ADFcaso3BIC=ur.df(yt,lags=pmax,type="trend",selectlags ="BIC"); summary(ADFcaso3BIC)

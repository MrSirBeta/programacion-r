#"EMCM Serie indices ventas reales total nacional segun grupo mercancias-jun2019.csv" columna 9: Productos farmacéuticos y medicinales
Datos21=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",8),"numeric",rep("NULL",10)))
Datos21=ts(Datos21,freq=12,start=c(2003,1))
plot(Datos21,main="Serie Original")
plot(log(Datos21),main="Log(Yt)")
#tendencia del logaritmo natural
Tt.log=decompose(log(Datos21))$trend
plot(Tt.log,ylim=c(min(log(Datos21)),max(log(Datos21))),main="Tt de Log(Yt)")
#Estacionalidad del ln
Est.log = decompose(log(Datos21))$seasonal ;win.graph(width=4,height=3,pointsize=8)
plot(Est.log,main="Estacionalidad de Log(Yt)")
#Error descomposicion del ln
Error.log = decompose(log(Datos21))$random ;win.graph(width=4,height=3,pointsize=8)
plot(Error.log,main="Error aditivo de Log(Yt)")

#Grafica de la descomposicion multiplicativa de la serie
descomp = decompose(Datos21,type="additive")
plot(descomp)

win.graph()
boxplot(Datos21~cycle(Datos21),names=month.abb,main="Boxplot de la serie original")  #Componente Estacional

#periodograma sobre la "serie diferencia" de los logaritmos 
library(TSA)
x=diff(log(Datos21))
plot(x)
periodogram(x,main="Periodograma")
abline(v=c(1:6)/12,col=2,lty=2)

#Librerias
library(fANCOVA)
library(forecast)
library(FitAR) 
library(TSA)
library(car)
library(lmtest) 

#Creando funciï¿½n usuario crit.inf.resid() para calcular C^*_n(p)
crit.inf.resid=function(residuales,n.par,AIC="TRUE"){
if(AIC=="TRUE"){
#Calcula AIC
CI=log(mean(residuales^2))+2*n.par/length(residuales)
}
if(AIC=="FALSE"){
#Calcula BIC
CI=log(mean(residuales^2))+n.par*log(length(residuales))/length(residuales)
}
CI
}

#Funciï¿½n para calcular la amplitud de los I.P
amplitud=function(LIP,LSP){
a=LSP-LIP
am=mean(a)
am
}

#Funciï¿½n para calcular la cobertura de los I.P 
cobertura=function(real,LIP,LSP){
I=ifelse(real>=LIP & real<=LSP,1,0)
p=mean(I)
p
}

#DEFINIENDO FUNCIÓN USUARIO PARA TEST LJUNG-BOX
BP.LB.test=function(serie,maxlag,type="Box"){
aux=floor(maxlag/6); X.squared=c(rep(NA,aux))
df=c(rep(NA,aux)); p.value=c(rep(NA,aux))
for(i in 1:aux){
test=Box.test(serie,lag=(6*i),type=type)
X.squared[i]=test[[1]]; df[i]=test[[2]]
p.value[i]=test[[3]]
}
lag=6*c(1:aux)
teste=as.data.frame(cbind(X.squared,df,p.value))
rownames(teste)=lag; teste
}

library(car)
#DEFINIENDO FUNCI ´ON USUARIO PARA TEST DURBIN-WATSON
pruebaDW1=function(modelo){
dwneg=durbinWatsonTest(modelo,max.lag=1,method="normal",alternative="negative")
dwpos=durbinWatsonTest(modelo,max.lag=1,method="normal",alternative="positive")
res=data.frame(1,dwneg$r,dwneg$dw,dwpos$p,dwneg$p)
names(res)=c("lag","rho estimado","Estad ´istico D-W","VP rho>0","VP rho<0")
res}

#AFC DE LA SERIE. DOS FORMAS DE CONSTRUIRLA
acf(as.numeric(Datos21),lag.max=36,ci.type="ma",ci.col=2,col=4)
acf(as.numeric(Datos21),lag.max=36,ci.col=2,col=4)

plot(decompose(log(Datos21),type="additive")$trend,ylim=c(min(log(Datos21)),max(log(Datos21))))

#Definiendo periodos para ajuste y pronostico
n=length(Datos21)-12 #t segun longitud de serie
t=1:n; t2=t^2; t3=t^3; t4=t^4; t5=t^5; t6=t^6
yt=ts(Datos21[t],freq=12,start=c(2003,1))         #Serie para ajustes
#Festaunciones trigonom´etricas en las frecuencias j/12, j= 2, ..., 5
sen2=sin(pi*t/3)
cos2=cos(pi*t/3)
sen3=sin(pi*t/2)
cos3=cos(pi*t/2)
sen4=sin(2*pi*t/3)
cos4=cos(2*pi*t/3)
sen5=sin(5*pi*t/6)
cos5=cos(5*pi*t/6)

#Valores de las variables en la validaciï¿½n cruzada
tnuevo=(n+1):length(Datos21) #ï¿½ndice de tiempo en los pronï¿½sticos
t2nuevo=tnuevo^2;t3nuevo=tnuevo^3;t4nuevo=tnuevo^4;t5nuevo=tnuevo^5;t6nuevo=tnuevo^6
ytnuevo=ts(Datos21[tnuevo],freq=12,start=c(2018,7)) #valores reales de la serie en 
                                                     #muestra de validaciï¿½n cruzada
#Funciones trigonom´etricas en los per´iodos de pron´ostico
sen2n=sin(pi*tnuevo/3)
cos2n=cos(pi*tnuevo/3)
sen3n=sin(pi*tnuevo/2)
cos3n=cos(pi*tnuevo/2)
sen4n=sin(2*pi*tnuevo/3)
cos4n=cos(2*pi*tnuevo/3)
sen5n=sin(5*pi*tnuevo/6)
cos5n=cos(5*pi*tnuevo/6)

#Definiendo modelos

#Ajuste de los modelos
#Modelo potencia6 estacional
mod5=lm((yt)~t+I(t^2)+I(t^3)+I(t^4)+I(t^5)+I(t^6)+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5)
summary(mod5)

#Cï¿½lculo valores ajustados del modelo 5
yhatmod5=ts(fitted(mod5),freq=12,start=c(2003,1))#Grï¿½ficos de los ajustes#Grï¿½ficos de los ajustes
win.graph()
plot(Datos21,main="Modelo estacional grado 6")
lines(yhatmod5,col=2,lwd=1)
legend("topleft",legend=c("Original","Ajuste Modelo 5"),lty=1,col=c(1,2))

nparmod5=length(coef(mod5)[coef(mod5)!=0]);nparmod5 #Número de parámetros 
AICmod5=exp(crit.inf.resid(residuales=residuals(mod5),n.par=nparmod5));AICmod5
BICmod5=exp(crit.inf.resid(residuales=residuals(mod5),n.par=nparmod5,AIC="FALSE"));BICmod5

#Pronï¿½sticos del modelo 5 en la escala original
pronmod5=(predict(mod5,newdata=data.frame(t=tnuevo,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n),interval="prediction",level=0.95))
pronmod5=ts(pronmod5,freq=12,start=c(2018,7));pronmod5

#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod5=amplitud(LIP=pronmod5[,2],LSP=pronmod5[,3]);amplmod5
cobmod5=cobertura(real=ytnuevo,LIP=pronmod5[,2],LSP=pronmod5[,3]);cobmod5

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
precmod5 = accuracy(pronmod5,ytnuevo)

plot.ts(residuals(mod5),main="Residuos vs. t\nModelo estacional grado 6")
abline(h=c(-2*summary(mod5)$sigma,0,2*summary(mod5)$sigma),col=2)
plot(fitted(mod5),residuals(mod5),main="Residuos vs. ajustados\nModelo estacional grado 6")
abline(h=c(-2*summary(mod5)$sigma,0,2*summary(mod5)$sigma),col=2)

#serie de tiempo de los pronósticos puntuales
ytpron5=ts(pronmod5[,1],frequency=12,start=c(2018,7)) #los pronósticos comienzan desde 2017-july
accuracy(ytpron5,ytnuevo) #Calculando exactitud de los pronósticos puntuales

#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos21,main="Serie real, ajustes y pronósticos\nModelo Log 4 estacional")
lines(yhatmod5,col=2)
lines(ytpron5,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1) 

#ACF PARA LOS RESIDUALES
acf(residuals(mod5),lag.max=36,ci.type="ma")
#PACF PARA LOS RESIDUALES
pacf(residuals(mod5),lag.max=36)
#TEST BOX-PIERCE
BP.LB.test(residuals(mod5),maxlag=36,type="Box")
#TEST LJUNG-BOX
BP.LB.test(residuals(mod5),maxlag=36,type="Ljung")
#TEST DURBIN WATSON DE ORDEN 1
pruebaDW1(mod5)

#ARMASUBSETS
plot(armasubsets(residuals(mod5),nar=12,nma=12,y.name='AR',ar.method='ml'))
plot(armasubsets(residuals(mod5),nar=18,nma=18,y.name='AR',ar.method='ml')) 
plot(armasubsets(residuals(mod5),nar=24,nma=24,y.name='AR',ar.method='ml'))

#SELECT MODEL
SelectModel(residuals(mod5),lag.max=36,Criterion="AIC",ARModel="AR")
SelectModel(residuals(mod5),lag.max=36,Criterion="BIC",ARModel="AR")
#__________________________________________________________

#Identificación modelos sobre Datos21

#EACF
eacf(residuals(mod5),ar.max=36,ma.max=36)

#AUTOARIMA RESIDUALS
auto.arima(residuals(mod5),ic="aic")
auto.arima(residuals(mod5),ic="bic") 

#AUTOARIMA OBJETO
Et=ts(residuals(mod5),freq=12,start=c(2003,1))
auto.arima(Et,ic="aic")
auto.arima(Et,ic="bic")


#Matriz de predictoras de tendencia y estacionalidad
X=cbind(t,t2,t3,t4,t5,t6,sen2,cos2,sen3,cos3,sen4,cos4,sen5,cos5)
X

#ARMA(13,0) con media cero
modautoarima1=Arima(yt,order=c(13,0,0),xreg=X,include.mean=F,method="ML")
k=length(coef(mod5)[coef(mod5)!=0]);k #número de parámetros del modelo
df1=length(yt)-k #Número parámetros 
coeftest(modautoarima1,df=df1)
yhat1=modautoarima1$fitted 

#ARMA(6,5) con media cero
modautoarima2=Arima(yt,order=c(6,0,5),xreg=X,include.mean=F,method="ML")
k=length(coef(mod5)[coef(mod5)!=0]);k #número de parámetros del modelo
df2=length(yt)-k #Número parámetros 
coeftest(modautoarima2,df=df2)
yhat2=modautoarima2$fitted 

#ARMA(1,0)(1,0)[12]
modautoarima3=Arima(yt,order=c(1,0,0),seasonal=list(order=c(1,0,0)),xreg=X,method="ML")
k=length(coef(mod5)[coef(mod5)!=0]);k #número de parámetros del modelo
df3=length(yt)-k #Número parámetros 
coeftest(modautoarima3,df=df3)
yhat3=modautoarima3$fitted 

#ARMA(12,12) CON  Renglón 3 ¿Preguntar?
modsub1=Arima(yt,order=c(12,0,12),xreg=X,fixed=c(NA,rep(0,5),NA,rep(0,2),NA,NA,NA,NA,rep(0,2),NA,rep(0,5),NA,rep(NA,13)),method="ML")
df6=length(yt)-k #Número parámetros es p=21 
coeftest(modsub1,df=df6)
yhat6=modsub1$fitted 

#Ajuste
plot(yt)
lines(yhat1,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2)

plot(datos)
lines(yhat2,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2)

plot(datos)
lines(yhat3,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2)

plot(datos)
lines(yhat6,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2)

#Residuales
plot(residuals(modautoarima1));abline(h=0)
abline(h=c(-2*sqrt(modautoarima1$sigma2),2*sqrt(modautoarima1$sigma2)),lty=2,col=2)
plot(as.numeric(modautoarima1$fitted),residuals(modautoarima1));abline(h=0)
abline(h=c(-2*sqrt(modautoarima1$sigma2),2*sqrt(modautoarima1$sigma2)),lty=2,col=2) 

plot(residuals(modautoarima2));abline(h=0)
abline(h=c(-2*sqrt(modautoarima2$sigma2),2*sqrt(modautoarima2$sigma2)),lty=2,col=2)
plot(as.numeric(modautoarima2$fitted),residuals(modautoarima2));abline(h=0)
abline(h=c(-2*sqrt(modautoarima2$sigma2),2*sqrt(modautoarima2$sigma2)),lty=2,col=2) 

plot(residuals(modautoarima3));abline(h=0)
abline(h=c(-2*sqrt(modautoarima3$sigma2),2*sqrt(modautoarima3$sigma2)),lty=2,col=2)
plot(as.numeric(modautoarima3$fitted),residuals(modautoarima3));abline(h=0)
abline(h=c(-2*sqrt(modautoarima3$sigma2),2*sqrt(modautoarima3$sigma2)),lty=2,col=2) 

plot(residuals(modsub1));abline(h=0)
abline(h=c(-2*sqrt(modsub1$sigma2),2*sqrt(modsub1$sigma2)),lty=2,col=2)
plot(as.numeric(modsub1$fitted),residuals(modsub1));abline(h=0)
abline(h=c(-2*sqrt(modsub1$sigma2),2*sqrt(modsub1$sigma2)),lty=2,col=2) 

#Criterios
AICmodautoarima1=exp(crit.inf.resid(residuales=residuals(modautoarima1),n.par=k))
BICmodautoarima1=exp(crit.inf.resid(residuales=residuals(modautoarima1),n.par=k,AIC="FALSE"))

AICmodautoarima2=exp(crit.inf.resid(residuales=residuals(modautoarima2),n.par=k))
BICmodautoarima2=exp(crit.inf.resid(residuales=residuals(modautoarima2),n.par=k,AIC="FALSE"))

AICmodautoarima3=exp(crit.inf.resid(residuales=residuals(modautoarima3),n.par=k))
BICmodautoarima3=exp(crit.inf.resid(residuales=residuals(modautoarima3),n.par=k,AIC="FALSE"))

AICmodsub1=exp(crit.inf.resid(residuales=residuals(modsub1),n.par=k))
BICmodsub1=exp(crit.inf.resid(residuales=residuals(modsub1),n.par=k,AIC="FALSE"))

#ACFs
win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima1)),ci.type="ma",lag.max=36,main="ACF modelo",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima2)),ci.type="ma",lag.max=36,main="ACF modelo",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima3)),ci.type="ma",lag.max=36,main="ACF modelo",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modsub1)),ci.type="ma",lag.max=36,main="ACF modelo",ci.col=2)

#PACFs
win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima1)),lag.max=36,main="PACF modelo",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima2)),lag.max=36,main="PACF modelo",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima3)),lag.max=36,main="PACF modelo",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modsub1)),lag.max=36,main="PACF modelo",ci.col=2)

#Test
BP.LB.test(residuals(modautoarima1),maxlag=36,type="Ljung") #test Ljung-Box use máximo m igual al de ACF y PACF

BP.LB.test(residuals(modautoarima2),maxlag=36,type="Ljung") #test Ljung-Box use máximo m igual al de ACF y PACF

BP.LB.test(residuals(modautoarima3),maxlag=36,type="Ljung") #test Ljung-Box use máximo m igual al de ACF y PACF

BP.LB.test(residuals(modsub1),maxlag=36,type="Ljung") #test Ljung-Box use máximo m igual al de ACF y PACF

#Normalidad
shapiro.test(residuals(modautoarima1))

shapiro.test(residuals(modautoarima2))

shapiro.test(residuals(modautoarima3))

shapiro.test(residuals(modsub1))

#qqnorm
win.graph()
qqnorm(residuals(modautoarima1),main="Gráfico de normalidad residuos de ajuste modelo")
qqline(residuals(modautoarima1),col=2)

win.graph()
qqnorm(residuals(modautoarima2),main="Gráfico de normalidad residuos de ajuste modelo")
qqline(residuals(modautoarima2),col=2)

win.graph()
qqnorm(residuals(modautoarima3),main="Gráfico de normalidad residuos de ajuste modelo")
qqline(residuals(modautoarima3),col=2)

win.graph()
qqnorm(residuals(modsub1),main="Gráfico de normalidad residuos de ajuste modelo")
qqline(residuals(modsub1),col=2)

#________________________________________________________
Xnuevo=cbind(t=tnuevo,t2=t2nuevo,t3=t3nuevo,t4=t4nuevo,t5=t5nuevo,t6=t6nuevo,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n)
Xnuevo

#Pronostico
predmodel1=ts(as.data.frame(forecast(modautoarima1,xreg=Xnuevo,level=95)),freq=12, start=c(2003,1))
predmodel1
ytpronmodel1=predmodel1[,1] #Tomando el pronóstico puntual. Este objeto tiene fechas

predmodel2=ts(as.data.frame(forecast(modautoarima2,xreg=Xnuevo,level=95)),freq=12, start=c(2003,1))
predmodel2
ytpronmodel2=predmodel2[,1] #Tomando el pronóstico puntual. Este objeto tiene fechas

predmodel3=ts(as.data.frame(forecast(modautoarima3,xreg=Xnuevo,level=95)),freq=12, start=c(2003,1))
predmodel3
ytpronmodel3=predmodel3[,1] #Tomando el pronóstico puntual. Este objeto tiene fechas

predmodels=ts(as.data.frame(forecast(modsub1,xreg=Xnuevo,level=95)),freq=12, start=c(2003,1))
predmodels
ytpronmodels=predmodels[,1] #Tomando el pronóstico puntual. Este objeto tiene fechas

#Medidas precisión pronósticos
ytfar1=ts(Datos21[tnuevo],freq=12,start=c(2003,1)) #los datos no usados en ajuste. Fechas y frecuencias según su caso
accuracy(ytpronmodel1,ytfar1)
amplitud(LIP=predmodel1[,2],LSP=predmodel1[,3])
cobertura(real=ytfar1,LIP=predmodel1[,2],LSP=predmodel1[,3])

ytfar2=ts(Datos21[tnuevo],freq=12,start=c(2003,1)) #los datos no usados en ajuste. Fechas y frecuencias según su caso
accuracy(ytpronmodel2,ytfar2)
amplitud(LIP=predmodel2[,2],LSP=predmodel2[,3])
cobertura(real=ytfar2,LIP=predmodel2[,2],LSP=predmodel2[,3])

ytfar3=ts(Datos21[tnuevo],freq=12,start=c(2003,1)) #los datos no usados en ajuste. Fechas y frecuencias según su caso
accuracy(ytpronmodel3,ytfar3)
amplitud(LIP=predmodel3[,2],LSP=predmodel3[,3])
cobertura(real=ytfar3,LIP=predmodel3[,2],LSP=predmodel3[,3])

ytfars=ts(Datos21[tnuevo],freq=12,start=c(2003,1)) #los datos no usados en ajuste. Fechas y frecuencias según su caso
accuracy(ytpronmodels,ytfars)
amplitud(LIP=predmodels[,2],LSP=predmodels[,3])
cobertura(real=ytfars,LIP=predmodels[,2],LSP=predmodels[,3])


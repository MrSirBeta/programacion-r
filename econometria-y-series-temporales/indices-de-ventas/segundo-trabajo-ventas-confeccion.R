#Para leer "anex-EMM-dic18-ï¿½ndices-enlazados-Confecciï¿½n de prendas de vestir.csv", col 7: ï¿½ndice de ventas nominales
Datos9=read.table(file.choose(),header=T,sep=";",skip=11,dec=",",colClasses=c(rep("NULL",6),"numeric",rep("NULL",4)))
Datos9=ts(Datos9,freq=12,start=c(2001,1))
plot(Datos9,main="Yt")
win.graph()
plot(log(Datos9),main="Log(Yt)")

#Librerias
library(fANCOVA)
library(forecast)
library(TSA)
library(car)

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

#_____________________________________________________________________
library(forecast)
#DEFINIENDO FUNCI´ON USUARIO PARA TESTES BOX-PIERCE Y LJUNG-BOX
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

#FUNCION PARA OBTENER DURBIN-WATSON PARA AUTOCORRELACION DE ORDEN 1
#para autocorrelación de orden 1, positiva y negativa
pruebaDW1=function(mod1){
dwneg=durbinWatsonTest(mod1,max.lag=1,method="normal",alternative="negative")
dwpos=durbinWatsonTest(mod1,max.lag=1,method="normal",alternative="positive")
res=data.frame(1,dwneg$r,dwneg$dw,dwpos$p,dwneg$p)
names(res)=c("lag","rho estimado","Estadístico D-W","VP rho>0","VP rho<0")
res
}


#_________________________________________________________________
plot(decompose(log(Datos9),type="additive")$trend,ylim=c(min(log(Datos9)),max(log(Datos9))))

#Definiendo periodos para ajuste y pronostico

n=length(Datos9)-12 #t segun longitud de serie
t=1:n
yt=ts(Datos9[t],freq=12,start=c(2000,1))         #Serie para ajustes
mes=seasonaldummy(yt) #Matriz con las 11 primeras variables Indicadoras 
mes
#Separando una a una las 11 variables indicadoras
I1=mes[,1]
I2=mes[,2]
I3=mes[,3]
I4=mes[,4]
I5=mes[,5]
I6=mes[,6]
I7=mes[,7]
I8=mes[,8]
I9=mes[,9]
I10=mes[,10]
I11=mes[,11]


#Valores de las variables en la validaciï¿½n cruzada
tnuevo=(n+1):length(Datos9) #ï¿½ndice de tiempo en los pronï¿½sticos
ytnuevo=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #valores reales de la serie en 
                                                     #muestra de validaciï¿½n cruzada
mesnuevo=seasonaldummy(yt,h=12) #matriz con las 11 indicadoras para los tiempos de pronï¿½stico
#Separando una a una las 11 indicadoras para los tiempos de pronóstico
I1n=mesnuevo[,1]
I2n=mesnuevo[,2]
I3n=mesnuevo[,3]
I4n=mesnuevo[,4]
I5n=mesnuevo[,5]
I6n=mesnuevo[,6]
I7n=mesnuevo[,7]
I8n=mesnuevo[,8]
I9n=mesnuevo[,9]
I10n=mesnuevo[,10]
I11n=mesnuevo[,11]

#Definiendo modelos

#____________________________________________________________

#Ajuste de los modelos
#Modelo log-lineal estacional
mod1=lm(log(yt)~t+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
summary(mod1)

summary(mod1)$sigma

#Cï¿½lculo valores ajustados del modelo 7
yhatmod1=ts(exp(fitted(mod1))*exp(summary(mod1)$sigma^2/2),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9,ylab="Ventas en valores nominales")
lines(yhatmod1,col=2,lwd=1)
legend("topleft",legend=c("Original","Ajuste Modelo 1"),lty=1,col=c(1,2))


#Pseudo residuos en escala original del modelo 1
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod1=yt-yhatmod1

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
AICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=13))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=13,AIC="FALSE"))
AICmod1
BICmod1

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 1 en la escala original
pronmod1=exp(predict(mod1,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95))*exp(summary(mod1)$sigma^2/2)
pronmod1=ts(pronmod1,freq=12,start=c(2018,1))
pronmod1


#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod1=amplitud(LIP=pronmod1[,2],LSP=pronmod1[,3]);amplmod1
cobmod1=cobertura(real=ytnuevo,LIP=pronmod1[,2],LSP=pronmod1[,3]);cobmod1

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod1[,1],ytnuevo)

plot.ts(residuals(mod1),ylab="Residuales",xlab="Tiempo")
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)

plot(fitted(mod1),residuals(mod1),ylab="Residuales",xlab="Valores ajustados")
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)

#Prueba Durbin-Watson
pruebaDW1(mod1)
#_____________________________________________________________________________________
#RESIDUALES, SU ACF y PACF
plot.ts(residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot(fitted(mod1),residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
acf(residuals(mod1),ci.type="ma",lag.max=36,main="ACF residuals")
pacf(residuals(mod1),lag.max=36,main="PACF residuals")


#TEST LJUNG-BOX
BP.LB.test(residuals(mod1),maxlag=36,type="Ljung")

#Prueba Durbin-Watson
pruebaDW1(residuals(mod1))

#ARMASUBSETS
plot(armasubsets(residuals(mod1),nar=12,nma=12,y.name='AR',ar.method='ml'))
plot(armasubsets(residuals(mod1),nar=18,nma=18,y.name='AR',ar.method='ml')) 
plot(armasubsets(residuals(mod1),nar=24,nma=24,y.name='AR',ar.method='ml'))

#SELECT MODEL
library(FitAR)
SelectModel(residuals(mod1),lag.max=36,Criterion="AIC",ARModel="AR")
SelectModel(residuals(mod1),lag.max=36,Criterion="BIC",ARModel="AR")
#______________________________________________________________________________________
#tests de normalidad ccccvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvvv 
shapiro.test(residuals(mod1))
#_______________________________________________________________________________
qqnorm(residuals(mod1));qqline(residuals(mod1),col=2)
legend("topleft",legend="Modelo Log-lineal sobre datos") 
library(lmtest) 
#________________________________________________________________________________________
#Identificación modelos sobre Datos9
library(fANCOVA)
library(forecast)
library(FitAR) 

#EACF
eacf(residuals(mod1),ar.max=24,ma.max=24)

#AUTOARIMA RESIDUALS
auto.arima(residuals(mod1),ic="aic")
auto.arima(residuals(mod1),ic="bic") 

#AUTOARIMA OBJETO
Et=ts(residuals(mod1),freq=12,start=c(2001,1))
auto.arima(Et,ic="aic")
auto.arima(Et,ic="bic")


#Matriz de predictoras de tendencia y estacionalidad
X=cbind(t,mes)
X

#ARMA(2,2)(0,1)[12]
modautoarima1=Arima(log(yt),order=c(2,0,2),seasonal=list(order=c(0,0,1)),xreg=X,method="ML")
df1=n-18 #n-Total parámetros
coeftest(modautoarima1, df=df1)
yhat1=modautoarima1$fitted 

#ARMA(2,3) con media cero
modautoarima2=Arima(log(yt),order=c(2,0,3),xreg=X,include.mean=F,method="ML")
df2=length(yt)-18 #Número parámetros es p=18 
coeftest(modautoarima2,df=df2)
yhat2=modautoarima2$fitted 

#ARMA(1,1)(0,1)[12]
modautoarima3=Arima(log(yt),order=c(1,0,1),seasonal=list(order=c(1,0,0)),xreg=X,method="ML")
df3=length(yt)-16 #Número parámetros es p=16
coeftest(modautoarima3,df=df3)
yhat3=modautoarima3$fitted 

#ARMA(14,0) con media cero
modautoarima4=Arima(log(yt),order=c(14,0,0),xreg=X,include.mean=F,method="ML")
df4=length(yt)-27 #Número parámetros es p=27 
coeftest(modautoarima4,df=df4)
yhat4=modautoarima4$fitted 

#ARMA(21,0) con media cero
modautoarima5=Arima(log(yt),order=c(21,0,0),xreg=X,include.mean=F,method="ML")
df5=length(yt)-34 #Número parámetros es p=34 
coeftest(modautoarima5,df=df5)
yhat5=modautoarima5$fitted 

#ARMA(12,10) CON  F1, F7 F10, F11,  F12 y T1,T4,T10
modsub1=Arima(log(yt),order=c(12,0,10),xreg=X,fixed=c(NA,rep(0,5),NA,rep(0,2),NA,NA,NA,NA,rep(0,2),NA,rep(0,5),NA,rep(NA,13)),method="ML")
df6=length(yt)-21 #Número parámetros es p=21 
coeftest(modsub1,df=df6)
yhat6=modsub1$fitted 

#ARMA(12,16) CON  F1, F7 F10, F11,  F12 y T7,T15,T16
modsub2=Arima(log(yt),order=c(12,0,16),xreg=X,fixed=c(NA,0,0,0,0,0,NA,0,0,NA,NA,NA,0,0,0,0,0,0,NA,0,0,0,0,0,0,0,NA,NA,rep(NA,13)),method="ML")
df7=length(yt)-21 #Número parámetros es p=21 
coeftest(modsub2,df=df7)
yhat7=modsub2$fitted 

#ARMA(14,22) CON  F1, F10, F11, F12,  F14 y T13,T22
modsub3=Arima(log(yt),order=c(14,0,22),xreg=X,fixed=c(NA,0,0,0,0,0,0,0,0,NA,NA,NA,0,NA,0,0,0,0,0,0,0,0,0,0,0,0,NA,0,0,0,0,0,0,0,0,NA,rep(NA,13)),method="ML")
df8=length(yt)-20 #Número parámetros es p=20 
coeftest(modsub3,df=df8)
yhat8=modsub3$fitted 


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

plot(residuals(modautoarima4));abline(h=0)
abline(h=c(-2*sqrt(modautoarima4$sigma2),2*sqrt(modautoarima4$sigma2)),lty=2,col=2)
plot(as.numeric(modautoarima4$fitted),residuals(modautoarima4));abline(h=0)
abline(h=c(-2*sqrt(modautoarima4$sigma2),2*sqrt(modautoarima4$sigma2)),lty=2,col=2) 

plot(residuals(modautoarima5));abline(h=0)
abline(h=c(-2*sqrt(modautoarima5$sigma2),2*sqrt(modautoarima5$sigma2)),lty=2,col=2)
plot(as.numeric(modautoarima5$fitted),residuals(modautoarima5));abline(h=0)
abline(h=c(-2*sqrt(modautoarima5$sigma2),2*sqrt(modautoarima5$sigma2)),lty=2,col=2) 

plot(residuals(modsub1));abline(h=0)
abline(h=c(-2*sqrt(modsub1$sigma2),2*sqrt(modsub1$sigma2)),lty=2,col=2)
plot(as.numeric(modsub1$fitted),residuals(modsub1));abline(h=0)
abline(h=c(-2*sqrt(modsub1$sigma2),2*sqrt(modsub1$sigma2)),lty=2,col=2) 

plot(residuals(modsub2));abline(h=0)
abline(h=c(-2*sqrt(modsub2$sigma2),2*sqrt(modsub2$sigma2)),lty=2,col=2)
plot(as.numeric(modsub2$fitted),residuals(modsub2));abline(h=0)
abline(h=c(-2*sqrt(modsub2$sigma2),2*sqrt(modsub2$sigma2)),lty=2,col=2) 

plot(residuals(modsub3));abline(h=0)
abline(h=c(-2*sqrt(modsub3$sigma2),2*sqrt(modsub3$sigma2)),lty=2,col=2)
plot(as.numeric(modsub3$fitted),residuals(modsub3));abline(h=0)
abline(h=c(-2*sqrt(modsub3$sigma2),2*sqrt(modsub3$sigma2)),lty=2,col=2) 

########ACF################
#ACF sobre residuales de ajuste en el modelo. Use valor para m el que se indica en la guía del trabajo
win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima1)),ci.type="ma",lag.max=36,main="ACF ARMA(2,2)(0,1)[12]",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima2)),ci.type="ma",lag.max=36,main="ACF ARMA(2,3)",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima3)),ci.type="ma",lag.max=36,main="ACF ARMA(1,1)(0,1)[12]",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima4)),ci.type="ma",lag.max=36,main="ACF AR(14)",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modautoarima5)),ci.type="ma",lag.max=36,main="ACF AR(21)",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modsub1)),ci.type="ma",lag.max=36,main="ACF ARMA(12,10)",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modsub2)),ci.type="ma",lag.max=36,main="ACF ARMA(12,16)",ci.col=2)

win.graph(width=4.875,height=3.5,pointsize=8)
acf(as.numeric(residuals(modsub3)),ci.type="ma",lag.max=36,main="ACF ARMA(14,22)",ci.col=2)

#########################PACF sobre residuales de ajuste en el modelo. Use valor para m el que se indica en la guía del trabajo
win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima1)),lag.max=36,main="PACF ARMA(2,2)(0,1)[12]",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima2)),lag.max=36,main="PACF ARMA(2,3)",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima3)),lag.max=36,main="PACF ARMA(1,1)(0,1)[12]",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima4)),lag.max=36,main="PACF AR(14)",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modautoarima5)),lag.max=36,main="PACF AR(21)",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modsub1)),lag.max=36,main="PACF ARMA(12,10)",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modsub2)),lag.max=36,main="PACF ARMA(12,16)",ci.col=2) 

win.graph(width=4.875,height=3.5,pointsize=8)
pacf(as.numeric(residuals(modsub3)),lag.max=36,main="PACF ARMA(14,22)",ci.col=2) 

################################################################33
#LJUNG-BOX
BP.LB.test(residuals(modautoarima1),maxlag=36,type="Ljung")

BP.LB.test(residuals(modautoarima2),maxlag=36,type="Ljung")

BP.LB.test(residuals(modautoarima3),maxlag=36,type="Ljung")

BP.LB.test(residuals(modautoarima4),maxlag=36,type="Ljung")

BP.LB.test(residuals(modautoarima5),maxlag=36,type="Ljung")

BP.LB.test(residuals(modsub1),maxlag=36,type="Ljung")

BP.LB.test(residuals(modsub2),maxlag=36,type="Ljung")

BP.LB.test(residuals(modsub3),maxlag=36,type="Ljung")

#Normalidad sobre residuales de ajuste en el modelo. Sólo si no se rechaza supuesto de ruido blanco 
shapiro.test(residuals(modautoarima1)) 
shapiro.test(residuals(modautoarima2)) 
shapiro.test(residuals(modautoarima3)) 
shapiro.test(residuals(modautoarima4)) 
shapiro.test(residuals(modautoarima5)) 
shapiro.test(residuals(modsub1)) 
shapiro.test(residuals(modsub2)) 
shapiro.test(residuals(modsub3)) 

win.graph()
qqnorm(residuals(modautoarima1),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modautoarima1),col=2) 

win.graph()
qqnorm(residuals(modautoarima2),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modautoarima2),col=2) 

win.graph()
qqnorm(residuals(modautoarima3),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modautoarima3),col=2) 

win.graph()
qqnorm(residuals(modautoarima4),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modautoarima4),col=2) 

win.graph()
qqnorm(residuals(modautoarima5),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modautoarima5),col=2) 

win.graph()
qqnorm(residuals(modsub1),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modsub1),col=2) 

win.graph()
qqnorm(residuals(modsub2),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modsub2),col=2) 

win.graph()
qqnorm(residuals(modsub3),main="Gráfico de normalidad residuos de ajuste")
qqline(residuals(modsub3),col=2) 



#Gráficos de los ajustes
win.graph(width=10,height=5)
layout(matrix(c(1,1,2,2),ncol=4))
plot(Datos9)
lines(yhat1,col=2)
legend("topleft",legend=c("Datos 1","Ajuste AR(2)"),col=1:2,lwd=2)
plot(Datos9)
lines(yhat2,col=2)
legend("topleft",legend=c("Datos 1","Ajuste ARMA(1)"),col=1:2,lwd=2)


######################################################################3
#Grafica de ajuste
ythat1=exp(modautoarima1$fitted)*exp(modautoarima1$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat1,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat2=exp(modautoarima2$fitted)*exp(modautoarima2$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat2,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat3=exp(modautoarima3$fitted)*exp(modautoarima3$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat3,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat4=exp(modautoarima4$fitted)*exp(modautoarima4$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat4,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat5=exp(modautoarima5$fitted)*exp(modautoarima5$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat5,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat6=exp(modsub1$fitted)*exp(modsub1$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat6,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat7=exp(modsub2$fitted)*exp(modsub2$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat7,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

ythat8=exp(modsub3$fitted)*exp(modsub3$sigma2/2) 
#Gráfico de la serie y su ajuste
plot(Datos9)
lines(ythat8,col=2)
legend("topleft",legend=c("datos","ajuste modelo"),lty=1,col=1:2) 

#MEDIDAS DE AJUSTE (AIC&BIC)
Res.orig1=yt-ythat1 #Cálculo de pseudo residuales 
Res.orig2=yt-ythat2
Res.orig3=yt-ythat3
Res.orig4=yt-ythat4
Res.orig5=yt-ythat5
Res.orig6=yt-ythat6
Res.orig7=yt-ythat7
Res.orig8=yt-ythat8

aic1=exp(crit.inf.resid(residuales=Res.orig1,n.par=18))
aic2=exp(crit.inf.resid(residuales=Res.orig2,n.par=18))
aic3=exp(crit.inf.resid(residuales=Res.orig3,n.par=16))
aic4=exp(crit.inf.resid(residuales=Res.orig4,n.par=27))
aic5=exp(crit.inf.resid(residuales=Res.orig5,n.par=34))
aic6=exp(crit.inf.resid(residuales=Res.orig6,n.par=21))
aic7=exp(crit.inf.resid(residuales=Res.orig7,n.par=21))
aic8=exp(crit.inf.resid(residuales=Res.orig8,n.par=20))

bic1=exp(crit.inf.resid(residuales=Res.orig1,n.par=18,AIC="FALSE"))
bic2=exp(crit.inf.resid(residuales=Res.orig2,n.par=18,AIC="FALSE"))
bic3=exp(crit.inf.resid(residuales=Res.orig3,n.par=16,AIC="FALSE"))
bic4=exp(crit.inf.resid(residuales=Res.orig4,n.par=27,AIC="FALSE"))
bic5=exp(crit.inf.resid(residuales=Res.orig5,n.par=34,AIC="FALSE"))
bic6=exp(crit.inf.resid(residuales=Res.orig6,n.par=21,AIC="FALSE"))
bic7=exp(crit.inf.resid(residuales=Res.orig7,n.par=21,AIC="FALSE"))
bic8=exp(crit.inf.resid(residuales=Res.orig8,n.par=20,AIC="FALSE"))
criterios=data.frame(AIC=c(aic1,aic2,aic3,aic4,aic5,aic6,aic7,aic8),BIC=c(bic1,bic2,bic3,bic4,bic5,bic6,bic7,bic8),row.names=c("ARMA(2,2)(0,1)[12]","ARMA(2,3)","ARMA(1,1)(0,1)[12]","AR(14)","AR(21)","ARMA(12,10)","ARMA(12,16)","ARMA(14,22)"))
criterios


Xnuevo=cbind(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n) #matriz de predictores en el pronóstico 

##############################################################

predmodelo1=exp(as.data.frame(forecast(modautoarima1,xreg=Xnuevo,level=95)))*exp(modautoarima1$sigma2/2)
predmodelo1=ts(predmodelo1,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo1
ytpronmodelo1=predmodelo1[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo1,ytf)
amplitud(LIP=predmodelo1[,2],LSP=predmodelo1[,3])
cobertura(real=ytf,LIP=predmodelo1[,2],LSP=predmodelo1[,3]) 

predmodelo2=exp(as.data.frame(forecast(modautoarima2,xreg=Xnuevo,level=95)))*exp(modautoarima2$sigma2/2)
predmodelo2=ts(predmodelo2,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo2
ytpronmodelo2=predmodelo2[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo2,ytf)
amplitud(LIP=predmodelo2[,2],LSP=predmodelo2[,3])
cobertura(real=ytf,LIP=predmodelo2[,2],LSP=predmodelo2[,3])

predmodelo3=exp(as.data.frame(forecast(modautoarima3,xreg=Xnuevo,level=95)))*exp(modautoarima3$sigma2/2)
predmodelo3=ts(predmodelo13,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo3
ytpronmodelo3=predmodelo3[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo3,ytf)
amplitud(LIP=predmodelo3[,2],LSP=predmodelo3[,3])
cobertura(real=ytf,LIP=predmodelo3[,2],LSP=predmodelo3[,3])

predmodelo4=exp(as.data.frame(forecast(modautoarima4,xreg=Xnuevo,level=95)))*exp(modautoarima4$sigma2/2)
predmodelo4=ts(predmodelo4,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo4
ytpronmodelo4=predmodelo4[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo4,ytf)
amplitud(LIP=predmodelo4[,2],LSP=predmodelo4[,3])
cobertura(real=ytf,LIP=predmodelo4[,2],LSP=predmodelo4[,3])

predmodelo5=exp(as.data.frame(forecast(modautoarima5,xreg=Xnuevo,level=95)))*exp(modautoarima5$sigma2/2)
predmodelo5=ts(predmodelo5,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo5
ytpronmodelo5=predmodelo5[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo5,ytf)
amplitud(LIP=predmodelo5[,2],LSP=predmodelo5[,3])
cobertura(real=ytf,LIP=predmodelo5[,2],LSP=predmodelo5[,3])

predmodelo6=exp(as.data.frame(forecast(modsub1,xreg=Xnuevo,level=95)))*exp(modsub1$sigma2/2)
predmodelo6=ts(predmodelo6,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo6
ytpronmodelo6=predmodelo6[,1] #Tomando el pronóstico puntual
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo6,ytf)
amplitud(LIP=predmodelo6[,2],LSP=predmodelo6[,3])
cobertura(real=ytf,LIP=predmodelo6[,2],LSP=predmodelo6[,3]) 

predmodelo7=exp(as.data.frame(forecast(modsub2,xreg=Xnuevo,level=95)))*exp(modsub2$sigma2/2)
predmodelo7=ts(predmodelo7,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo7
ytpronmodelo7=predmodelo7[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo7,ytf)
amplitud(LIP=predmodelo7[,2],LSP=predmodelo7[,3])
cobertura(real=ytf,LIP=predmodelo7[,2],LSP=predmodelo7[,3])

predmodelo8=exp(as.data.frame(forecast(modsub3,xreg=Xnuevo,level=95)))*exp(modsub3$sigma2/2)
predmodelo8=ts(predmodelo8,freq=12,start=c(2018,1)) #Fechas y frecuencia según datos en pronósticos
predmodelo8
ytpronmodelo8=predmodelo8[,1] #Tomando el pronóstico puntual 
#Medidas precisión pronósticos
ytf=ts(Datos9[tnuevo],freq=12,start=c(2018,1)) #los datos no usados en ajuste. Fechas y frecuencias según datos
accuracy(ytpronmodelo8,ytf)
amplitud(LIP=predmodelo8[,2],LSP=predmodelo8[,3])
cobertura(real=ytf,LIP=predmodelo8[,2],LSP=predmodelo8[,3])




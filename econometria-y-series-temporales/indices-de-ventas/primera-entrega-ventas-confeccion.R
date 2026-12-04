#Para leer "anex-EMM-dic18-ï¿½ndices-enlazados-Confecciï¿½n de prendas de vestir.csv", col 7: ï¿½ndice de ventas nominales
Datos9=read.table(file.choose(),header=T,sep=";",skip=11,dec=",",colClasses=c(rep("NULL",6),"numeric",rep("NULL",4)))
Datos9=ts(Datos9,freq=12,start=c(2001,1))
plot(Datos9,main="Yt")
win.graph()
plot(log(Datos9),main="Log(Yt)")

#Librerias
library(fANCOVA)
library(forecast)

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


#_____________________________________________________________________________________
#RESIDUALES, SU ACF y PACF
layout(rbind(c(1,2),c(3,4)))
plot.ts(residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot(fitted(mod1),residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
acf(residuals(mod1),ci.type="ma",lag.max=36)
pacf(residuals(mod1),lag.max=36)
#TEST LJUNG-BOX
BP.LB.test(residuals(mod1),maxlag=36,type="Ljung")
#______________________________________________________________________________________
#tests de normalidad
shapiro.test(residuals(mod1))
#_______________________________________________________________________________
win.graph(width=10,height=5)
layout(matrix(c(1,1,2,2),ncol=4))
qqnorm(residuals(mod1));qqline(residuals(mod1),col=2)
legend("topleft",legend="Modelo Log-lineal sobre datos") 
library(lmtest) 
#________________________________________________________________________________________
#Identificación modelos sobre Datos9
eacf(Datos9,ar.max=16,ma.max=16) #EACF
auto.arima(Datos9,ic="aic")
auto.arima(Datos9,ic="bic") 

mod1=Arima(Datos9,order=c(2,0,0),include.mean=F,method="ML")
df1=length(Datos9)-2 #Número parámetros es p=2
coeftest(mod1,df=df1)
yhat1=mod1$fitted 

#ARMA(2,2) con media cero
mod2=Arima(Datos9,order=c(0,0,2),include.mean=F,method="ML")
df2=length(Datos9)-2 #Número parámetros es p=2 
coeftest(mod2,df=df2)
yhat2=mod2$fitted 

#Medidas de ajuste
aic1=exp(crit.inf.resid(residuals(mod1),n.par=2))
aic2=exp(crit.inf.resid(residuals(mod2),n.par=4))
bic1=exp(crit.inf.resid(residuals(mod1),n.par=2,AIC="FALSE"))
bic2=exp(crit.inf.resid(residuals(mod2),n.par=4,AIC="FALSE"))
criterios=data.frame(AIC=c(aic1,aic2),BIC=c(bic1,bic2),row.names=c("AR(2)","ARMA(2,2)"))
criterios

#Gráficos de los ajustes
win.graph(width=10,height=5)
layout(matrix(c(1,1,2,2),ncol=4))
plot(Datos9)
lines(yhat1,col=2)
legend("topleft",legend=c("Datos 1","Ajuste AR(2)"),col=1:2,lwd=2)
plot(Datos9)
lines(yhat2,col=2)
legend("topleft",legend=c("Datos 1","Ajuste ARMA(2,2)"),col=1:2,lwd=2)

#Gráficos residuos
win.graph()
layout(rbind(c(1,1,2,2),c(3,3,4,4)))
plot(residuals(mod1),ylim=c(-2.5,3.1))
abline(h=c(-2*sqrt(mod1$sigma2),0,2*sqrt(mod1$sigma2)),col=2)
plot(residuals(mod2),ylim=c(-2.5,3.1))
abline(h=c(-2*sqrt(mod2$sigma2),0,2*sqrt(mod2$sigma2)),col=2)
plot(as.numeric(yhat1),residuals(mod1),ylim=c(-2.5,3.1))
abline(h=c(-2*sqrt(mod1$sigma2),0,2*sqrt(mod1$sigma2)),col=2)
plot(as.numeric(yhat2),residuals(mod2),ylim=c(-2.5,3.1))
abline(h=c(-2*sqrt(mod2$sigma2),0,2*sqrt(mod2$sigma2)),col=2)

#ACF y PACF residuales
win.graph()
layout(rbind(c(1,1,2,2),c(3,3,4,4)))
acf(as.numeric(residuals(mod1)),ci.type="ma",lag.max=25,main="ACF AR(2) sobre Datos9",ci.col=2)
acf(as.numeric(residuals(mod2)),ci.type="ma",lag.max=25,main="ACF ARMA(2,2) sobre Datos9",ci.col=2)
pacf(as.numeric(residuals(mod1)),lag.max=25,main="PACF modelo AR(2) sobre Datos9",ci.col=2)
pacf(as.numeric(residuals(mod2)),lag.max=25,main="PACF modelo ARMA(2,2) sobre Datos9",ci.col=2)

#Tests Ljun-Box
BP.LB.test(residuals(mod1),maxlag=25,type="Ljung")
BP.LB.test(residuals(mod2),maxlag=25,type="Ljung")

#tests de normalidad
shapiro.test(residuals(mod1))
shapiro.test(residuals(mod2))

#Gráficos de probabilidad normal
win.graph(width=10,height=5)
layout(matrix(c(1,1,2,2),ncol=4))
qqnorm(residuals(mod1));qqline(residuals(mod1),col=2)
legend("topleft",legend="Modelo AR(2) sobre Datos9")
qqnorm(residuals(mod2));qqline(residuals(mod2),col=2)
legend("topleft",legend="Modelo ARMA(2,2) sobre Datos9") 

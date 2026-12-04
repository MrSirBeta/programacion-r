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
t=1:n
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
#____________________________________________________________

#Ajuste de los modelos
#Modelo 4 estacional
mod1=lm((yt)~t+I(t^2)+I(t^3)+I(t^4)+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5)
summary(mod1)

#Cï¿½lculo valores ajustados del modelo 1
yhatmod1=ts(fitted(mod1),freq=12,start=c(2003,1))#Grï¿½ficos de los ajustes#Grï¿½ficos de los ajustes
win.graph()
plot(Datos21,main="Modelo estacional grado 4")
lines(yhatmod1,col=2,lwd=1)
legend("topleft",legend=c("Original","Ajuste Modelo 1"),lty=1,col=c(1,2))

nparmod1=length(coef(mod1)[coef(mod1)!=0]);nparmod1 #Número de parámetros en mod1
AICmod1=exp(crit.inf.resid(residuales=residuals(mod1),n.par=nparmod1));AICmod1
BICmod1=exp(crit.inf.resid(residuales=residuals(mod1),n.par=nparmod1,AIC="FALSE"));BICmod1

#Pronï¿½sticos del modelo 1 en la escala original
pronmod1=(predict(mod1,newdata=data.frame(t=tnuevo,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n),interval="prediction",level=0.95))
pronmod1=ts(pronmod1,freq=12,start=c(2018,7));pronmod1

#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod1=amplitud(LIP=pronmod1[,2],LSP=pronmod1[,3]);amplmod1
cobmod1=cobertura(real=ytnuevo,LIP=pronmod1[,2],LSP=pronmod1[,3]);cobmod1

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
precmod1 = accuracy(pronmod1,ytnuevo)

plot.ts(residuals(mod1),main="Residuos vs. t \nModelo estacional grado 4")
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot(fitted(mod1),residuals(mod1),main="Residuos vs. ajustados\nModelo estacional grado 4")
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)

#serie de tiempo de los pronósticos puntuales
ytpron1=ts(pronmod1[,1],frequency=12,start=c(2018,7)) #los pronósticos comienzan desde 2017-july
accuracy(ytpron1,ytnuevo) #Calculando exactitud de los pronósticos puntuales

#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos21,main="Serie real, ajustes y pronósticos\nModelo Log 4 estacional")
lines(yhatmod1,col=2)
lines(ytpron1,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1) 

#ACF PARA LOS RESIDUALES
acf(residuals(mod1),lag.max=36,ci.type="ma")
#PACF PARA LOS RESIDUALES
pacf(residuals(mod1),lag.max=36)
#TEST BOX-PIERCE
BP.LB.test(residuals(mod1),maxlag=36,type="Box")
#TEST LJUNG-BOX
BP.LB.test(residuals(mod1),maxlag=36,type="Ljung")
#TEST DURBIN WATSON DE ORDEN 1
pruebaDW1(mod1)

#ARMASUBSETS
plot(armasubsets(residuals(mod1),nar=12,nma=12,y.name='AR',ar.method='ml'))
plot(armasubsets(residuals(mod1),nar=18,nma=18,y.name='AR',ar.method='ml')) 
plot(armasubsets(residuals(mod1),nar=24,nma=24,y.name='AR',ar.method='ml'))

#SELECT MODEL
library(FitAR)
SelectModel(residuals(mod1),lag.max=36,Criterion="AIC",ARModel="AR")
SelectModel(residuals(mod1),lag.max=36,Criterion="BIC",ARModel="AR")
#__________________________________________________________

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
library(FitAR)
SelectModel(residuals(mod5),lag.max=36,Criterion="AIC",ARModel="AR")
SelectModel(residuals(mod5),lag.max=36,Criterion="BIC",ARModel="AR")

#____________________________________________________________
#Tabulando resultados de AIC y BIC de los tres modelos
medidasb=data.frame(AIC=c(AICmod1,AICmod5),BIC=c(BICmod1,BICmod5),row.names=c("modelo1","modelo5"))
medidasb

#Tabla comparativa de medidas de precisión de los pronósticos puntuales
precision=rbind(precmod1,precmod5)
rownames(precision)=c("Mod-G4","Mod-G6")
precision[,c(2,3,5)]

medidasb2=data.frame(Ampl=c(amplmod1,amplmod5),Cob=c(cobmod1,cobmod5),row.names=c("Mod-G4","Mod-G6"))
medidasb2

#Patrón estaional estimado
efectosestac1=ts(c(coef(mod1)[(4+2):nparmod1],0),freq=1,start=1) #4 grado
efectosestac5=ts(c(coef(mod5)[(6+2):nparmod5],0),freq=1,start=1) #6 grado
win.graph()
plot(efectosestac1,lwd=4,ylab="",xlab="Periodo del a˜no",main="Patrón estacional")
lines(efectosestac5,lty=2,col=2,lwd=4)
legend("topleft",legend=c("Mod4","Mod6"),col=1:2,lty=1:2,lwd=2)


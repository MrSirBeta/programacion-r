rm(list=ls(all=TRUE))

#Creando función usuario crit.inf.resid() para calcular C^*_n(p)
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

#Función para calcular la amplitud de los I.P
amplitud=function(LIP,LSP){
a=LSP-LIP
am=mean(a)
am
}

#Función para calcular la cobertura de los I.P 
cobertura=function(real,LIP,LSP){
I=ifelse(real>=LIP & real<=LSP,1,0)
p=mean(I)
p
}

library(forecast)
library(TSA)

#SERIE LICOR, LEER ARCHIVO LICOR.TXT
licorUSA=ts(scan(file.choose(),skip=1),freq=12,start=c(1967,1))
plot(licorUSA)
plot(log(licorUSA))
#descomposición aditiva de logaritmo natural de la serie
plot(decompose(log(licorUSA),type="additive"))
#Tendencia de la descomposición aditiva de logaritmo natural de la serie
plot(decompose(log(licorUSA),type="additive")$trend,ylim=c(min(log(licorUSA)),max(log(licorUSA))))
boxplot(log(licorUSA)~cycle(licorUSA),names=month.abb)
x=diff(log(licorUSA)) #Serie dierencia de los logaritmos naturales
plot(x,ylab=expression(log(Y[t])-log(Y[t-1])));abline(h=mean(x))
periodogram(x);abline(v=c(1:6)/12,col=2,lty=2)

#Ajustes con validación cruzada
n=length(licorUSA)-12   #se recorta en 12 datos la serie
t=1:n
yt=ts(licorUSA[t],freq=12,start=c(1967,1))
#Funciones trigonométricas en las frecuencias j/12, j=1, 2, ..., 6
sen1=sin(pi*t/6)
cos1=cos(pi*t/6)
sen2=sin(pi*t/3)
cos2=cos(pi*t/3)
sen3=sin(pi*t/2)
cos3=cos(pi*t/2)
sen4=sin(2*pi*t/3)
cos4=cos(2*pi*t/3)
sen5=sin(5*pi*t/6)
cos5=cos(5*pi*t/6)
cos6=cos(pi*t)

#Definiendo valores de las variables en períodos a pronosticar
tnuevo=(n+1):length(licorUSA) #índice de tiempo en los pronósticos
ytnuevo=ts(licorUSA[tnuevo],freq=12,start=c(1994,1)) #valores reales de la serie en 
                                                     #muestra de validación cruzada
#Funciones trigonométricas en los períodos de pronóstico 
sen1n=sin(pi*tnuevo/6)
cos1n=cos(pi*tnuevo/6)
sen2n=sin(pi*tnuevo/3)
cos2n=cos(pi*tnuevo/3)
sen3n=sin(pi*tnuevo/2)
cos3n=cos(pi*tnuevo/2)
sen4n=sin(2*pi*tnuevo/3)
cos4n=cos(2*pi*tnuevo/3)
sen5n=sin(5*pi*tnuevo/6)
cos5n=cos(5*pi*tnuevo/6)
cos6n=cos(pi*tnuevo)

#Modelo log-cúbico estacional
mod1=lm(log(yt)~t+I(t^2)+I(t^3)+sen1+cos1+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5+cos6)
summary(mod1)
ini=coef(mod1)

#Modelo exponencial cúbico estacional
mod2=nls(yt~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+a1*sen1+g1*cos1+a2*sen2+g2*cos2+a3*sen3+g3*cos3+a4*sen4+g4*cos4+a5*sen5+g5*cos5+g6*cos6),
start=list(b0=ini[1],b1=ini[2],b2=ini[3],b3=ini[4],a1=ini[5],g1=ini[6],a2=ini[7],g2=ini[8],a3=ini[9],g3=ini[10],a4=ini[11],g4=ini[12],a5=ini[13],g5=ini[14],g6=ini[15]))
summary(mod2)

#Análisis de residuos de ajuste
layout(cbind(c(1,2),c(3,4)))
plot.ts(residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot(fitted(mod1),residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot.ts(residuals(mod2))
abline(h=c(-2*summary(mod2)$sigma,0,2*summary(mod2)$sigma),col=2)
plot(fitted(mod2),residuals(mod2))
abline(h=c(-2*summary(mod2)$sigma,0,2*summary(mod2)$sigma),col=2)

#Como hay presencia de ciclos, entonces no hay independencia
#por tanto no se valida la normalidad!!!

#Cálculo valores ajustados del modelo 1
yhatmod1=ts(exp(fitted(mod1))*exp(summary(mod1)$sigma^2/2),freq=12,start=c(1967,1))

#Cálculo valores ajustados del modelo 2
yhatmod2=ts(fitted(mod2),freq=12,start=c(1967,1))

win.graph()
plot(licorUSA)
lines(yhatmod1,col=2,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 1"),lty=1,col=c(1,2))

win.graph()
plot(licorUSA)
lines(yhatmod2,col=4,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 2"),lty=1,col=c(1,4))

#Pseudo residuos en escala original del modelo 1
#Estos residuos son únicamente para cálculo de los criterios de información  en mod1
res.orig.mod1=yt-yhatmod1

#Cálculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
nparmod1=length(coef(mod1)[coef(mod1)!=0]);nparmod1 #Número de parámetros en mod1
nparmod2=length(coef(mod2)[coef(mod2)!=0]);nparmod2 #Número de parámetros en mod2
AICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=nparmod1))
AICmod2=exp(crit.inf.resid(residuales=residuals(mod2),n.par=nparmod2))

#Cálculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=nparmod1,AIC="FALSE"))
BICmod2=exp(crit.inf.resid(residuales=residuals(mod2),n.par=nparmod2,AIC="FALSE"))


#Tabulando medidas de ajuste
medidasajuste=data.frame(AIC=c(AICmod1,AICmod2),BIC=c(BICmod1,BICmod2),row.names=c("mod1","mod2"))
medidasajuste

#pronósticos modelos de regresión
#Pronósticos del modelo 1 en escala original
pronmod1=exp(predict(mod1,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95))*exp(summary(mod1)$sigma^2/2)
pronmod1=ts(pronmod1,freq=12,start=c(1994,1))
pronmod1

#Pronósticos del modelo 2 en escala original
pronmod2=predict(mod2,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95)
pronmod2=ts(pronmod2,freq=12,start=c(1994,1))
pronmod2

#Medidas de precisión de pronósticos por I.P modelo 1
amplmod1=amplitud(LIP=pronmod1[,2],LSP=pronmod1[,3]);amplmod1
cobmod1=cobertura(real=ytnuevo,LIP=pronmod1[,2],LSP=pronmod1[,3]);cobmod1

#Exactitud de los pronósticos puntuales modelos de regresión
accuracy(pronmod1[,1],ytnuevo)
accuracy(pronmod2,ytnuevo)

#Comparación de pronósticos de modelos globales 
plot(ytnuevo,col=1,pch=1,lty=1,type="b",ylab="Ventas licor USA",xaxt="n",ylim=c(1400,2700),cex.axis=0.5,lwd=2)
axis(1,at=time(ytnuevo),labels=c("94-I","94-II","94-III","94-IV","94-V","94-VI","94-VII","94-VIII","94-IX","94-X","94-XI","94-XII"),cex.axis=0.7)
lines(pronmod1[,1],type="b",col=2,pch=2,lwd=2)
lines(pronmod2,type="b",col=4,pch=3,lwd=2)
legend("topleft",legend=c("Original","Pron. Modelo 1","Pron. Modelo 2"),lty=1,col=c(1,2,4),pch=1:3)


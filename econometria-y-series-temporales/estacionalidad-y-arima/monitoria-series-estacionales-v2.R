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
boxplot(log(licorUSA)~cycle(licorUSA),names=month.abb) #Boxplots en escala log
x=diff(log(licorUSA)) #Serie dierencia de los logaritmos naturales
plot(x,ylab=expression(log(Y[t])-log(Y[t-1])));abline(h=mean(x))
periodogram(x);abline(v=c(1:6)/12,col=2,lty=2)

#Ajustes con validación cruzada
#definir variables para el ajuste
n=length(licorUSA)-12
t=1:n
yt=ts(licorUSA[t],freq=12,start=c(1967,1)) #valores de la serie en muestra de ajuste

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

#Valores de las variables en la validación cruzada
tnuevo=(n+1):length(licorUSA) #índice de tiempo en los pronósticos
ytnuevo=ts(licorUSA[tnuevo],freq=12,start=c(1994,1)) #valores reales de la serie en 
                                                     #muestra de validación cruzada
mesnuevo=seasonaldummy(yt,h=12) #matriz con las 11 indicadoras para los tiempos de pronóstico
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


#Ajuste de los modelos
#Modelo log-cúbico estacional
mod1=lm(log(yt)~t+I(t^2)+I(t^3)+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
summary(mod1)

#Guardando coeficientes estimados para inicializar parámetros del modelo que sigue
bin=coef(mod1)

#Modelo exponencial cúbico estacional
mod2=nls(yt~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+d1*I1+d2*I2+d3*I3+d4*I4+d5*I5+d6*I6+d7*I7+d8*I8+d9*I9+d10*I10+d11*I11),
start=list(b0=bin[1],b1=bin[2],b2=bin[3],b3=bin[4],d1=bin[5],d2=bin[6],d3=bin[7],d4=bin[8],d5=bin[9],d6=bin[10],d7=bin[11],d8=bin[12],d9=bin[13],d10=bin[14],d11=bin[15]))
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

#Como hay presencia de ciclos, entonces no hay independencia, por tanto no se valida la normalidad!!!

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

#Comparación efectos estacionales: estimaciones de exp(delta_i)*100%
efectosestac1=ts(c(exp(coef(mod1)[5:15])*100,100),freq=1,start=1)
efectosestac2=ts(c(exp(coef(mod2)[5:15])*100,100),freq=1,start=1)

win.graph()
plot(efectosestac1,lwd=4,ylab="",xlab="Periodo del año")
lines(efectosestac2,lty=2,col=2,lwd=4)
legend("topleft",legend=c("Modelo 1","Modelo 2"),col=1:2,lty=1:2,lwd=2)

#Tabulando medidas de ajuste
medidasajuste=data.frame(AIC=c(AICmod1,AICmod2),BIC=c(BICmod1,BICmod2),row.names=c("Modelo1","Modelo2"))
medidasajuste

#pronósticos modelos de regresión
#Pronósticos del modelo 1 en la escala original
pronmod1=exp(predict(mod1,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95))*exp(summary(mod1)$sigma^2/2)
pronmod1=ts(pronmod1,freq=12,start=c(1994,1))
pronmod1

#Pronósticos del modelo 2 en la escala original
pronmod2=predict(mod2,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95)
pronmod2=ts(pronmod2,freq=12,start=c(1994,1))
pronmod2

#Medidas de precisión de pronósticos por I.P modelo 1
amplmod1=amplitud(LIP=pronmod1[,2],LSP=pronmod1[,3]);amplmod1
cobmod1=cobertura(real=ytnuevo,LIP=pronmod1[,2],LSP=pronmod1[,3]);cobmod1

#Exactitud de los pronósticos puntuales modelos de regresión
accuracy(pronmod1[,1],ytnuevo)
accuracy(pronmod2,ytnuevo)

#Comparación de pronósticos de modelos globales 
win.graph()
plot(ytnuevo,col=1,pch=1,lty=1,type="b",ylab="Ventas licor USA",xaxt="n",ylim=c(1400,2700),cex.axis=0.5,lwd=2)
axis(1,at=time(ytnuevo),labels=c("94-I","94-II","94-III","94-IV","94-V","94-VI","94-VII","94-VIII","94-IX","94-X","94-XI","94-XII"),cex.axis=0.7)
lines(pronmod1[,1],type="b",col=2,pch=2,lwd=2)
lines(pronmod2,type="b",col=4,pch=3,lwd=2)
legend("topleft",legend=c("Original","Pron. Modelo 1","Pron. Modelo 2"),lty=1,col=c(1,2,4),pch=1:3)


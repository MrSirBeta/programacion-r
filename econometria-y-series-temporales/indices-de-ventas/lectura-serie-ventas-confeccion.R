#Para leer "anex-EMM-dic18-ï¿½ndices-enlazados-Confecciï¿½n de prendas de vestir.csv", col 7: ï¿½ndice de ventas nominales
Datos9=read.table(file.choose(),header=T,sep=";",skip=11,dec=",",colClasses=c(rep("NULL",6),"numeric",rep("NULL",4)))
Datos9=ts(Datos9,freq=12,start=c(2001,1))
plot(Datos9,main="Yt")
win.graph()
plot(log(Datos9),main="Log(Yt)")
#tendencia del logaritmo natural
Tt.log=decompose(log(Datos9))$trend
plot(Tt.log,ylim=c(min(log(Datos9)),max(log(Datos9))),main="Tt de Log(Yt)")
#Estacionalidad del ln
Est.log = decompose(log(Datos9))$seasonal ;win.graph(width=4,height=3,pointsize=8)
plot(Est.log,main="Estacionalidad de Log(Yt)")
#Error descomposicion del ln
Error.log = decompose(log(Datos9))$random ;win.graph(width=4,height=3,pointsize=8)
plot(Error.log,main="Error aditivo de Log(Yt)")

#Grafica de la descomposicion multiplicativa de la serie
descomp = decompose(Datos9,type="multiplicative")
plot(descomp)

Tendencia=descomp$trend
win.graph(width=4,height=3,pointsize=8)
plot(Tendencia,main="Tt")    #la tendencia de la serie

Estacionalidad=descomp$seasonal
win.graph(width=4,height=3,pointsize=8)
plot(Estacionalidad,main="Estacionalidad") #la estacionalidad de la serie

Error=descomp$random
win.graph(width=4,height=3,pointsize=8)
plot(Error,main="Error multiplicativo")    #el error en descomp de la serie

Tendencia2 = aggregate(Datos9)
win.graph(width=5,height=4,pointsize=8)
plot(Tendencia2, main="Tendencia sin estacionaliad")  #Tendencia no Estacional

win.graph(width=5,height=4,pointsize=8)
boxplot(Datos9~cycle(Datos9),names=month.abb)  #Componente Estacional

#Boxplots de la distribucion anual para el logaritmo natural
win.graph(width=5,height=4,pointsize=8)
boxplot(log(Datos9)~cycle(log(Datos9)),names=month.abb)

hist(Datos9); hist(log(Datos9))   #Histogramas
acf(Datos9,main="Autocorrelacion"); acf(log(Datos9),main="Autocorrelacion")
#Autocovarianza

#periodograma sobre la "serie diferencia" de los logaritmos 
library(TSA)
x=diff(log(Datos9))
plot(x)
periodogram(x,main="PERIODOGRAMA")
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


#Para leer "anex-EMM-dic18-ï¿½ndices-enlazados-Confecciï¿½n de prendas de vestir.csv", col 7: ï¿½ndice de ventas nominales
Datos9=read.table(file.choose(),header=T,sep=";",skip=11,dec=",",colClasses=c(rep("NULL",6),"numeric",rep("NULL",4)))
Datos9=ts(Datos9,freq=12,start=c(2001,1))
plot(Datos9)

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
#Separando una a una las 11 indicadoras para los tiempos de pronï¿½stico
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
#Modelo log-cuadrï¿½tico estacional
mod1=lm(log(yt)~t+I(t^2)+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
summary(mod1)

#Cï¿½lculo valores ajustados del modelo 1
yhatmod1=ts(exp(fitted(mod1))*exp(summary(mod1)$sigma^2/2),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod1,col=3,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 1"),lty=1,col=c(1,3))


#Pseudo residuos en escala original del modelo 1
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod1=yt-yhatmod1

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
AICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=14))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=14,AIC="FALSE"))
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

plot.ts(residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot(fitted(mod1),residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)

#__________________________________________________________

#Modelo exponencial cuadrï¿½tico estacional
bin=coef(mod1)
mod2=nls(yt~exp(b0+b1*t+b2*I(t^2)+d1*I1+d2*I2+d3*I3+d4*I4+d5*I5+d6*I6+d7*I7+d8*I8+d9*I9+d10*I10+d11*I11),
start=list(b0=bin[1],b1=bin[2],b2=bin[3],d1=bin[4],d2=bin[5],d3=bin[6],d4=bin[7],d5=bin[8],d6=bin[9],d7=bin[10],d8=bin[11],d9=bin[12],d10=bin[13],d11=bin[14]))
summary(mod2)

#Cï¿½lculo valores ajustados del modelo 2
yhatmod2=ts(fitted(mod2),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod2,col=4,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 2"),lty=1,col=c(1,4))

AICmod2=exp(crit.inf.resid(residuales=residuals(mod2),n.par=14))

BICmod2=exp(crit.inf.resid(residuales=residuals(mod2),n.par=14,AIC="FALSE"))
AICmod2
BICmod2
# Grï¿½fico de residuales comunes  versus tiempo
plot.ts(residuals(mod2))
abline(h=c(-2*summary(mod2)$sigma,0,2*summary(mod2)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod2),residuals(mod2),main="Ajustados vs.Residules comunes modelo 2")
abline(h=c(-2*summary(mod2)$sigma,0,2*summary(mod2)$sigma),col=2)


#Pronï¿½sticos del modelo 2 en la escala original
pronmod2=predict(mod2,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95)
pronmod2=ts(pronmod2,freq=12,start=c(2018,1))
pronmod2

#NO LEER
#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 2
amplmod2=amplitud(LIP=pronmod2[,1],LSP=pronmod2[,2]);amplmod2
cobmod2=cobertura(real=ytnuevo,LIP=pronmod2[,2],LSP=pronmod2[,3]);cobmod2
#Medidas de precisiï¿½n pronï¿½sticos puntuales
accuracy(pronmod2,ytnuevo)

#____________________________________________________________


#Ajuste de los modelos
#Modelo log-cubico estacional
mod3=lm(log(yt)~t+I(t^2)+I(t^3)+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
summary(mod3)

#Cï¿½lculo valores ajustados del modelo 3
yhatmod3=ts(exp(fitted(mod3))*exp(summary(mod3)$sigma^2/2),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod3,col=2,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 3"),lty=1,col=c(1,2))


#Pseudo residuos en escala original del modelo 3
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod3=yt-yhatmod3

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
AICmod3=exp(crit.inf.resid(residuales=res.orig.mod3,n.par=14))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod3=exp(crit.inf.resid(residuales=res.orig.mod3,n.par=14,AIC="FALSE"))
AICmod3
BICmod3

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 1 en la escala original
pronmod3=exp(predict(mod3,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95))*exp(summary(mod3)$sigma^2/2)
pronmod3=ts(pronmod3,freq=12,start=c(2018,1))
pronmod3


#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 3
amplmod3=amplitud(LIP=pronmod3[,2],LSP=pronmod3[,3]);amplmod3
cobmod3=cobertura(real=ytnuevo,LIP=pronmod3[,2],LSP=pronmod3[,3]);cobmod3

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod3[,1],ytnuevo)

plot.ts(residuals(mod3))
abline(h=c(-2*summary(mod3)$sigma,0,2*summary(mod3)$sigma),col=2)
plot(fitted(mod3),residuals(mod3))
abline(h=c(-2*summary(mod3)$sigma,0,2*summary(mod3)$sigma),col=2)

#__________________________________________________________

#Modelo exponencial cubico estacional
bin3=coef(mod3)
mod4=nls(yt~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+d1*I1+d2*I2+d3*I3+d4*I4+d5*I5+d6*I6+d7*I7+d8*I8+d9*I9+d10*I10+d11*I11),
start=list(b0=bin3[1],b1=bin3[2],b2=bin3[3],b3=bin3[4],d1=bin3[5],d2=bin3[6],d3=bin3[7],d4=bin3[8],d5=bin3[9],d6=bin3[10],d7=bin3[11],d8=bin3[12],d9=bin3[13],d10=bin3[14],d11=bin3[15]))
summary(mod4)

#Cï¿½lculo valores ajustados del modelo 4
yhatmod4=ts(fitted(mod4),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod4,col=6,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 4"),lty=1,col=c(1,6))

AICmod4=exp(crit.inf.resid(residuales=residuals(mod4),n.par=14))

BICmod4=exp(crit.inf.resid(residuales=residuals(mod4),n.par=14,AIC="FALSE"))
AICmod4
BICmod4
# Gráfico de residuales comunes  versus tiempo
plot.ts(residuals(mod4))
abline(h=c(-2*summary(mod4)$sigma,0,2*summary(mod4)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod4),residuals(mod4),main="Ajustados vs.Residules comunes modelo 4")
abline(h=c(-2*summary(mod4)$sigma,0,2*summary(mod4)$sigma),col=2)


#Pronósticos del modelo 4 en la escala original
pronmod4=predict(mod4,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95)
pronmod4=ts(pronmod4,freq=12,start=c(2018,1))
pronmod4

#NO LEER
#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 4
amplmod4=amplitud(LIP=pronmod4[,2],LSP=pronmod4[,3]);amplmod4
cobmod4=cobertura(real=ytnuevo,LIP=pronmod4[,2],LSP=pronmod4[,3]);cobmod4


#Medidas de precisiï¿½n pronï¿½sticos puntuales
accuracy(pronmod4,ytnuevo)

#____________________________________________________________

#Ajuste de los modelos
#Modelo log-potencia4 estacional
mod5=lm(log(yt)~t+I(t^2)+I(t^3)+I(t^4)+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
summary(mod5)

#Cï¿½lculo valores ajustados del modelo 5
yhatmod5=ts(exp(fitted(mod5))*exp(summary(mod5)$sigma^2/2),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod5,col=2,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 5"),lty=1,col=c(1,2))


#Pseudo residuos en escala original del modelo 5
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod5=yt-yhatmod5

#Cï¿½lculo de los criterios AIC modelos 5, usando exp(C^*_n(p))
AICmod5=exp(crit.inf.resid(residuales=res.orig.mod5,n.par=14))
#Cï¿½lculo de los criterios BIC modelo 5, usando exp(C^*_n(p))
BICmod5=exp(crit.inf.resid(residuales=res.orig.mod5,n.par=14,AIC="FALSE"))
AICmod5
BICmod5

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 5 en la escala original
pronmod5=exp(predict(mod5,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95))*exp(summary(mod5)$sigma^2/2)
pronmod5=ts(pronmod5,freq=12,start=c(2018,1))
pronmod5


#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod5=amplitud(LIP=pronmod5[,2],LSP=pronmod5[,3]);amplmod5
cobmod5=cobertura(real=ytnuevo,LIP=pronmod5[,2],LSP=pronmod5[,3]);cobmod5

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod5[,1],ytnuevo)

plot.ts(residuals(mod5))
abline(h=c(-2*summary(mod5)$sigma,0,2*summary(mod5)$sigma),col=2)
plot(fitted(mod5),residuals(mod5))
abline(h=c(-2*summary(mod5)$sigma,0,2*summary(mod5)$sigma),col=2)

#____________________________________________________________

#Modelo exponencial potencia 4 estacional
bin=coef(mod5)
mod6=nls(yt~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+b4*I(t^4)+d1*I1+d2*I2+d3*I3+d4*I4+d5*I5+d6*I6+d7*I7+d8*I8+d9*I9+d10*I10+d11*I11),
start=list(b0=bin[1],b1=bin[2],b2=bin[3],b3=bin[4],b4=bin[5],d1=bin[6],d2=bin[7],d3=bin[8],d4=bin[9],d5=bin[10],d6=bin[11],d7=bin[12],d8=bin[13],d9=bin[14],d10=bin[15],d11=bin[16]))
summary(mod6)

#Cï¿½lculo valores ajustados del modelo 6
yhatmod6=ts(fitted(mod6),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod6,col=4,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 6"),lty=1,col=c(1,4))

AICmod6=exp(crit.inf.resid(residuales=residuals(mod6),n.par=14))

BICmod6=exp(crit.inf.resid(residuales=residuals(mod6),n.par=14,AIC="FALSE"))
AICmod6
BICmod6
# Grï¿½fico de residuales comunes  versus tiempo
plot.ts(residuals(mod6))
abline(h=c(-2*summary(mod6)$sigma,0,2*summary(mod6)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod6),residuals(mod6),main="Ajustados vs.Residules comunes modelo 6")
abline(h=c(-2*summary(mod6)$sigma,0,2*summary(mod6)$sigma),col=2)


#Pronï¿½sticos del modelo 4 en la escala original
pronmod6=predict(mod6,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95)
pronmod6=ts(pronmod6,freq=12,start=c(2018,1))
pronmod6

#NO LEER
#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 6
amplmod6=amplitud(LIP=pronmod6[,2],LSP=pronmod6[,3]);amplmod6
cobmod6=cobertura(real=ytnuevo,LIP=pronmod6[,2],LSP=pronmod6[,3]);cobmod6


#Medidas de precisiï¿½n pronï¿½sticos puntuales
accuracy(pronmod6,ytnuevo)
#____________________________________________________________
#Ajuste de los modelos
#Modelo log-lineal estacional
mod7=lm(log(yt)~t+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
summary(mod7)

#Cï¿½lculo valores ajustados del modelo 7
yhatmod7=ts(exp(fitted(mod7))*exp(summary(mod7)$sigma^2/2),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod7,col=2,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 7"),lty=1,col=c(1,2))


#Pseudo residuos en escala original del modelo 1
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod7=yt-yhatmod7

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
AICmod7=exp(crit.inf.resid(residuales=res.orig.mod7,n.par=14))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod7=exp(crit.inf.resid(residuales=res.orig.mod7,n.par=14,AIC="FALSE"))
AICmod7
BICmod7

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 1 en la escala original
pronmod7=exp(predict(mod7,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95))*exp(summary(mod7)$sigma^2/2)
pronmod7=ts(pronmod7,freq=12,start=c(2018,1))
pronmod7


#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod7=amplitud(LIP=pronmod7[,2],LSP=pronmod7[,3]);amplmod7
cobmod7=cobertura(real=ytnuevo,LIP=pronmod7[,2],LSP=pronmod7[,3]);cobmod7

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod7[,1],ytnuevo)

plot.ts(residuals(mod7))
abline(h=c(-2*summary(mod7)$sigma,0,2*summary(mod7)$sigma),col=2)

plot(fitted(mod7),residuals(mod7))
abline(h=c(-2*summary(mod7)$sigma,0,2*summary(mod7)$sigma),col=2)

#____________________________________________________________
#Modelo exponencial lineal
bin=coef(mod7)
mod8=nls(yt~exp(b0+b1*t+d1*I1+d2*I2+d3*I3+d4*I4+d5*I5+d6*I6+d7*I7+d8*I8+d9*I9+d10*I10+d11*I11),
start=list(b0=bin[1],b1=bin[2],d1=bin[3],d2=bin[4],d3=bin[5],d4=bin[6],d5=bin[7],d6=bin[8],d7=bin[9],d8=bin[10],d9=bin[11],d10=bin[12],d11=bin[13]))
summary(mod8)

#Cï¿½lculo valores ajustados del modelo 8
yhatmod8=ts(fitted(mod8),freq=12,start=c(2001,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos9)
lines(yhatmod8,col=4,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 8"),lty=1,col=c(1,4))

AICmod8=exp(crit.inf.resid(residuales=residuals(mod8),n.par=14))

BICmod8=exp(crit.inf.resid(residuales=residuals(mod8),n.par=14,AIC="FALSE"))
AICmod8
BICmod8
# Grï¿½fico de residuales comunes  versus tiempo
plot.ts(residuals(mod8))
abline(h=c(-2*summary(mod8)$sigma,0,2*summary(mod8)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod8),residuals(mod8),main="Ajustados vs.Residules comunes modelo 8")
abline(h=c(-2*summary(mod8)$sigma,0,2*summary(mod8)$sigma),col=2)


#Pronï¿½sticos del modelo 2 en la escala original
pronmod8=predict(mod8,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,I10=I10n,I11=I11n),interval="prediction",level=0.95)
pronmod8=ts(pronmod8,freq=12,start=c(2018,1))
pronmod8

#NO LEER
#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 2
amplmod2=amplitud(LIP=pronmod2[,1],LSP=pronmod2[,2]);amplmod2
cobmod2=cobertura(real=ytnuevo,LIP=pronmod2[,2],LSP=pronmod2[,3]);cobmod2


#Medidas de precisiï¿½n pronï¿½sticos puntuales
accuracy(pronmod8,ytnuevo)



#____________________________________________________________

#Tabulando resultados de AIC y BIC de los tres modelos
medidasb=data.frame(AIC=c(AICmod1,AICmod2,AICmod3,AICmod4,AICmod5,AICmod6,AICmod7,AICmod8),BIC=c(BICmod1,BICmod2,BICmod3,BICmod4,BICmod5,BICmod6,BICmod7,BICmod8),row.names=c("modelo1","modelo2","modelo3","modelo4","modelo5","modelo6","modelo7","modelo8"))
medidasb

#tabulando medidas de precisiï¿½n pronï¿½sticos por I.P V1
cobmod1=cobertura(real=ytnuevo,LIP=pronmod1[,2],LSP=pronmod1[,3])
cobmod3=cobertura(real=ytnuevo,LIP=pronmod3[,2],LSP=pronmod3[,3])
cobmod5=cobertura(real=ytnuevo,LIP=pronmod5[,2],LSP=pronmod5[,3])
cobmod7=cobertura(real=ytnuevo,LIP=pronmod7[,2],LSP=pronmod7[,3])
#tabulando medidas de precisiï¿½n pronï¿½sticos por I.P V2
medidasI.P=data.frame(Amplitud=c(amplmod1,amplmod3,amplmod5,amplmod7),Cobertura=c(cobmod1,cobmod3,cobmod5,cobmod7),row.names=c("Mod1","Mod3","Mod5","Mod7"))
medidasI.P

#Comparación de pronósticos de modelos globales 
##Revisar en labels
win.graph()
plot(ytnuevo,col=1,pch=1,lty=1,type="b",ylab="Datos 9",xaxt="n",ylim=c(1400,2700),cex.axis=0.5,lwd=2)
axis(1,at=time(ytnuevo),labels=c("94-I","94-II","94-III","94-IV","94-V","94-VI","94-VII","94-VIII","94-IX","94-X","94-XI","94-XII"),cex.axis=0.7)
lines(pronmod1,type="b",col=2,pch=2,lwd=2)
lines(pronmod2,type="b",col=4,pch=3,lwd=2)
lines(pronmod3,type="b",col=4,pch=3,lwd=2)
lines(pronmod4,type="b",col=4,pch=3,lwd=2)
lines(pronmod5,type="b",col=4,pch=3,lwd=2)
lines(pronmod6,type="b",col=4,pch=3,lwd=2)
legend("topleft",legend=c("Original","Pron. Modelo 1","Pron. Modelo 2","Pron. Modelo 3","Pron. Modelo 4","Pron. Modelo 5","Pron. Modelo 6"),lty=1,col=c(1,2,4),pch=1:3)

#Comparación medidas RMSE,MAE,MAPE



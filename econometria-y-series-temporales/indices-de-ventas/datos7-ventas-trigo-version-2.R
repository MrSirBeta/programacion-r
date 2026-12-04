#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 9: Productos farmacéuticos y medicinales
Datos7=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",8),"numeric",rep("NULL",10)))
Datos7=ts(Datos7,freq=12,start=c(2003,1))
plot(Datos7)
win.graph()
plot(log(Datos7),main="Log(Yt)")

#tendencia del logaritmo natural
Tt.log=decompose(log(Datos7))$trend
plot(Tt.log,ylim=c(min(log(Datos7)),max(log(Datos7))),main="Tt de Log(Yt)")

#Estacionalidad del ln
Est.log = decompose(log(Datos7))$seasonal ;win.graph(width=4,height=3,pointsize=8)
plot(Est.log,main="Estacionalidad de Log(Yt)")

#Error descomposicion del ln
Error.log = decompose(log(Datos7))$random ;win.graph(width=4,height=3,pointsize=8)
plot(Error.log,main="Error aditivo de Log(Yt)")

#Grafica de la descomposicion aditiva de la serie
descomp = decompose(Datos7,type="additive")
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

Tendencia2 = aggregate(Datos7)
win.graph(width=5,height=4,pointsize=8)
plot(Tendencia2, main="Tendencia sin estacionaliad")  #Tendencia no Estacional

win.graph(width=5,height=4,pointsize=8)
boxplot(Datos7~cycle(Datos7),names=month.abb)  #Componente Estacional

#Boxplots de la distribucion anual para el logaritmo natural
win.graph(width=5,height=4,pointsize=8)
boxplot(log(Datos7)~cycle(log(Datos7)),names=month.abb)

hist(Datos7); hist(log(Datos7))   #Histogramas
acf(Datos7,main="Autocorrelacion"); acf(log(Datos7),main="Autocorrelacion")
#Autocovarianza

#periodograma sobre la "serie diferencia" de los logaritmos
library(TSA)
x=diff(log(Datos7))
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

plot(decompose(log(Datos7),type="additive")$trend,ylim=c(min(log(Datos7)),max(log(Datos7))))

#Definiendo periodos para ajuste y pronostico
n=length(Datos7)-12 #t segun longitud de serie
t=1:n
yt=ts(Datos7[t],freq=12,start=c(2003,1))         #Serie para ajustes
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

#Valores de las variables en la validaciï¿½n cruzada
tnuevo=(n+1):length(Datos7) #ï¿½ndice de tiempo en los pronï¿½sticos
ytnuevo=ts(Datos7[tnuevo],freq=12,start=c(2018,1)) #valores reales de la serie en
                                                     #muestra de validaciï¿½n cruzada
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

#Definiendo modelos
#____________________________________________________________

#Ajuste de los modelos
#Modelo log-cuadrï¿½tico estacional
mod1=lm(log(yt)~t+I(t^2)+sen1+cos1+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5+cos6)
summary(mod1)

#Cï¿½lculo valores ajustados del modelo 1
yhatmod1=ts(exp(fitted(mod1))*exp(summary(mod1)$sigma^2/2),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7)
lines(yhatmod1,col=3,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 1"),lty=1,col=c(1,3))

#Pseudo residuos en escala original del modelo 1
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod1=yt-yhatmod1

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
nparmod1=length(coef(mod1)[coef(mod1)!=0]);nparmod1 #Numero de parametros
AICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=nparmod1))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod1=exp(crit.inf.resid(residuales=res.orig.mod1,n.par=nparmod1,AIC="FALSE"))
AICmod1
BICmod1

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 1 en la escala original
pronmod1=exp(predict(mod1,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95))*exp(summary(mod1)$sigma^2/2)
pronmod1=ts(pronmod1,freq=12,start=c(2018,1))
pronmod1

#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod1=amplitud(LIP=pronmod1[,2],LSP=pronmod1[,3]);amplmod1
cobmod1=cobertura(real=ytnuevo,LIP=pronmod1[,2],LSP=pronmod1[,3]);cobmod1

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod1[,1],ytnuevo)

#Análisis de residuos de ajuste
plot.ts(residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
plot(fitted(mod1),residuals(mod1))
abline(h=c(-2*summary(mod1)$sigma,0,2*summary(mod1)$sigma),col=2)
#__________________________________________________________

#Modelo exponencial cuadrï¿½tico estacional
ini=coef(mod1)
mod2=nls(yt~exp(b0+b1*t+b2*I(t^2)+a1*sen1+g1*cos1+a2*sen2+g2*cos2+a3*sen3+g3*cos3+a4*sen4+g4*cos4+a5*sen5+g5*cos5+g6*cos6),
start=list(b0=ini[1],b1=ini[2],b2=ini[3],b3=ini[4],a1=ini[5],g1=ini[6],a2=ini[7],g2=ini[8],a3=ini[9],g3=ini[10],a4=ini[11],g4=ini[12],a5=ini[13],g5=ini[14],g6=ini[15]))
summary(mod2)

#Cï¿½lculo valores ajustados del modelo 2
yhatmod2=ts(fitted(mod2),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7)
lines(yhatmod2,col=4,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 2"),lty=1,col=c(1,4))

nparmod2=length(coef(mod2)[coef(mod2)!=0]);nparmod2 #Numero de parametros
AICmod2=exp(crit.inf.resid(residuales=residuals(mod2),n.par=nparmod2))

BICmod2=exp(crit.inf.resid(residuales=residuals(mod2),n.par=nparmod2,AIC="FALSE"))
AICmod2
BICmod2
# Grï¿½fico de residuales comunes  versus tiempo
plot.ts(residuals(mod2))
abline(h=c(-2*summary(mod2)$sigma,0,2*summary(mod2)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod2),residuals(mod2),main="Ajustados vs.Residules comunes modelo 2")
abline(h=c(-2*summary(mod2)$sigma,0,2*summary(mod2)$sigma),col=2)

#Pronï¿½sticos del modelo 2 en la escala original
pronmod2=predict(mod2,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95)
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
mod3=lm(log(yt)~t+I(t^2)+I(t^3)+sen1+cos1+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5+cos6)
summary(mod3)

#Cï¿½lculo valores ajustados del modelo 3
yhatmod3=ts(exp(fitted(mod3))*exp(summary(mod3)$sigma^2/2),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7)
lines(yhatmod3,col=2,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 3"),lty=1,col=c(1,2))

#Pseudo residuos en escala original del modelo 3
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod3=yt-yhatmod3

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
nparmod3=length(coef(mod3)[coef(mod3)!=0]);nparmod3 #Numero de parametros
AICmod3=exp(crit.inf.resid(residuales=res.orig.mod3,n.par=nparmod3))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod3=exp(crit.inf.resid(residuales=res.orig.mod3,n.par=nparmod3,AIC="FALSE"))
AICmod3
BICmod3

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 1 en la escala original
pronmod3=exp(predict(mod3,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95))*exp(summary(mod3)$sigma^2/2)
pronmod3=ts(pronmod3,freq=12,start=c(2018,1))
pronmod3

#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 3
amplmod3=amplitud(LIP=pronmod3[,2],LSP=pronmod3[,3]);amplmod3
cobmod3=cobertura(real=ytnuevo,LIP=pronmod3[,2],LSP=pronmod3[,3]);cobmod3

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod3[,1],ytnuevo)

#Análisis de residuos de ajuste
plot.ts(residuals(mod3))
abline(h=c(-2*summary(mod3)$sigma,0,2*summary(mod3)$sigma),col=2)
plot(fitted(mod3),residuals(mod3))
abline(h=c(-2*summary(mod3)$sigma,0,2*summary(mod3)$sigma),col=2)
#__________________________________________________________

#Modelo exponencial cubico estacional
ini3=coef(mod3)
mod4=nls(yt~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+a1*sen1+g1*cos1+a2*sen2+g2*cos2+a3*sen3+g3*cos3+a4*sen4+g4*cos4+a5*sen5+g5*cos5+g6*cos6),
start=list(b0=ini3[1],b1=ini3[2],b2=ini3[3],b3=ini3[4],a1=ini3[5],g1=ini3[6],a2=ini3[7],g2=ini3[8],a3=ini3[9],g3=ini3[10],a4=ini3[11],g4=ini3[12],a5=ini3[13],g5=ini3[14],g6=ini3[15]))

summary(mod4)

#Cálculo valores ajustados del modelo 4
yhatmod4=ts(fitted(mod4),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7)
lines(yhatmod4,col=6,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 4"),lty=1,col=c(1,6))

nparmod4=length(coef(mod4)[coef(mod4)!=0]);nparmod4 #Numero de parametros
AICmod4=exp(crit.inf.resid(residuales=residuals(mod4),n.par=nparmod4))

BICmod4=exp(crit.inf.resid(residuales=residuals(mod4),n.par=nparmod4,AIC="FALSE"))
AICmod4
BICmod4
# Gráfico de residuales comunes  versus tiempo
plot.ts(residuals(mod4))
abline(h=c(-2*summary(mod4)$sigma,0,2*summary(mod4)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod4),residuals(mod4),main="Ajustados vs.Residules comunes modelo 4")
abline(h=c(-2*summary(mod4)$sigma,0,2*summary(mod4)$sigma),col=2)

#Pronósticos del modelo 4 en la escala original
pronmod4=predict(mod4,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95)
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
mod5=lm(log(yt)~t+I(t^2)+I(t^3)+I(t^4)+sen1+cos1+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5+cos6)
summary(mod5)

#Cï¿½lculo valores ajustados del modelo 5
yhatmod5=ts(exp(fitted(mod5))*exp(summary(mod5)$sigma^2/2),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7)
lines(yhatmod5,col=2,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 5"),lty=1,col=c(1,2))

#Pseudo residuos en escala original del modelo 5
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod5=yt-yhatmod5

#Cï¿½lculo de los criterios AIC modelos 5, usando exp(C^*_n(p))
nparmod5=length(coef(mod5)[coef(mod5)!=0]);nparmod5 #Numero de parametros
AICmod5=exp(crit.inf.resid(residuales=res.orig.mod5,n.par=nparmod5))
#Cï¿½lculo de los criterios BIC modelo 5, usando exp(C^*_n(p))
BICmod5=exp(crit.inf.resid(residuales=res.orig.mod5,n.par=nparmod5,AIC="FALSE"))
AICmod5
BICmod5

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 5 en la escala original
pronmod5=exp(predict(mod5,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95))*exp(summary(mod5)$sigma^2/2)
pronmod5=ts(pronmod5,freq=12,start=c(2018,1))
pronmod5

#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod5=amplitud(LIP=pronmod5[,2],LSP=pronmod5[,3]);amplmod5
cobmod5=cobertura(real=ytnuevo,LIP=pronmod5[,2],LSP=pronmod5[,3]);cobmod5

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod5[,1],ytnuevo)

#Análisis de residuos de ajuste
plot.ts(residuals(mod5))
abline(h=c(-2*summary(mod5)$sigma,0,2*summary(mod5)$sigma),col=2)
plot(fitted(mod5),residuals(mod5))
abline(h=c(-2*summary(mod5)$sigma,0,2*summary(mod5)$sigma),col=2)
#____________________________________________________________

#Modelo exponencial potencia 4 estacional
ini5=coef(mod5)
mod6=nls(yt~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+b4*I(t^4)+a1*sen1+g1*cos1+a2*sen2+g2*cos2+a3*sen3+g3*cos3+a4*sen4+g4*cos4+a5*sen5+g5*cos5+g6*cos6),
start=list(b0=ini5[1],b1=ini5[2],b2=ini5[3],b3=ini5[4],a1=ini5[5],g1=ini5[6],a2=ini5[7],g2=ini5[8],a3=ini5[9],g3=ini5[10],a4=ini5[11],g4=ini5[12],a5=ini5[13],g5=ini5[14],g6=ini5[15]))

summary(mod6)

#Cï¿½lculo valores ajustados del modelo 6
yhatmod6=ts(fitted(mod6),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7)
lines(yhatmod6,col=4,lwd=2)
legend("topleft",legend=c("Original","Ajuste Modelo 6"),lty=1,col=c(1,4))

nparmod6=length(coef(mod6)[coef(mod6)!=0]);nparmod6 #Numero de parametros
AICmod6=exp(crit.inf.resid(residuales=residuals(mod6),n.par=nparmod6))

BICmod6=exp(crit.inf.resid(residuales=residuals(mod6),n.par=nparmod6,AIC="FALSE"))
AICmod6
BICmod6
# Grï¿½fico de residuales comunes  versus tiempo
plot.ts(residuals(mod6))
abline(h=c(-2*summary(mod6)$sigma,0,2*summary(mod6)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod6),residuals(mod6),main="Ajustados vs.Residules comunes modelo 6")
abline(h=c(-2*summary(mod6)$sigma,0,2*summary(mod6)$sigma),col=2)

#Pronï¿½sticos del modelo 4 en la escala original
pronmod6=predict(mod6,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95)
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
mod7=lm(log(yt)~t+sen1+cos1+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5+cos6)
summary(mod7)

summary(mod7)$sigma

#Cï¿½lculo valores ajustados del modelo 7
yhatmod7=ts(exp(fitted(mod7))*exp(summary(mod7)$sigma^2/2),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7,ylab="Ventas en valores nominales")
lines(yhatmod7,col=2,lwd=1)
legend("topleft",legend=c("Original","Ajuste Modelo 1"),lty=1,col=c(1,2))

#Pseudo residuos en escala original del modelo 1
#Estos residuos son ï¿½nicamente para cï¿½lculo de los criterios de informaciï¿½n  en modelo1
res.orig.mod7=yt-yhatmod7

#Cï¿½lculo de los criterios AIC modelos 1 y 2, usando exp(C^*_n(p))
nparmod7=length(coef(mod7)[coef(mod7)!=0]);nparmod7 #Numero de parametros
AICmod7=exp(crit.inf.resid(residuales=res.orig.mod7,n.par=nparmod7))
#Cï¿½lculo de los criterios BIC modelo 1 y 2, usando exp(C^*_n(p))
BICmod7=exp(crit.inf.resid(residuales=res.orig.mod7,n.par=nparmod7,AIC="FALSE"))
AICmod7
BICmod7

#pronï¿½sticos modelos de regresiï¿½n
#Pronï¿½sticos del modelo 1 en la escala original
pronmod7=exp(predict(mod7,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95))*exp(summary(mod7)$sigma^2/2)
pronmod7=ts(pronmod7,freq=12,start=c(2018,1))
pronmod7

#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 1
amplmod7=amplitud(LIP=pronmod7[,2],LSP=pronmod7[,3]);amplmod7
cobmod7=cobertura(real=ytnuevo,LIP=pronmod7[,2],LSP=pronmod7[,3]);cobmod7

#Exactitud de los pronï¿½sticos puntuales modelos de regresiï¿½n
accuracy(pronmod7[,1],ytnuevo)

#Análisis de residuos de ajuste
plot.ts(residuals(mod7),ylab="Residuales",xlab="Tiempo")
abline(h=c(-2*summary(mod7)$sigma,0,2*summary(mod7)$sigma),col=2)
plot(fitted(mod7),residuals(mod7),ylab="Residuales",xlab="Valores ajustados")
abline(h=c(-2*summary(mod7)$sigma,0,2*summary(mod7)$sigma),col=2)
#____________________________________________________________
#Modelo exponencial lineal
ini7=coef(mod7)
mod8=nls(yt~exp(b0+b1*t+a1*sen1+g1*cos1+a2*sen2+g2*cos2+a3*sen3+g3*cos3+a4*sen4+g4*cos4+a5*sen5+g5*cos5+g6*cos6),
start=list(b0=ini7[1],b1=ini7[2],b2=ini7[3],b3=ini7[4],a1=ini7[5],g1=ini7[6],a2=ini7[7],g2=ini7[8],a3=ini7[9],g3=ini7[10],a4=ini7[11],g4=ini7[12],a5=ini7[13],g5=ini7[14],g6=ini7[15]))

summary(mod8)
summary(mod8)$sigma
#_______________________________________________________________________
#__________________________________________________________________________
#Cálculo valores ajustados del modelo 8
yhatmod8=ts(fitted(mod8),freq=12,start=c(2003,1))
#Grï¿½ficos de los ajustes
win.graph()
plot(Datos7,ylab="Ventas en valores nominales")
lines(yhatmod8,col=2,lwd=1)
legend("topleft",legend=c("Original","Ajuste Modelo 1b"),lty=1,col=c(1,2))

res.orig.mod8=yt-yhatmod8

nparmod8=length(coef(mod8)[coef(mod8)!=0]);nparmod8 #Numero de parametros
AICmod8=exp(crit.inf.resid(residuales=residuals(mod8),n.par=nparmod8))
BICmod8=exp(crit.inf.resid(residuales=residuals(mod8),n.par=nparmod8,AIC="FALSE"))
AICmod8
BICmod8

# Grï¿½fico de residuales comunes  versus tiempo
plot.ts(residuals(mod8))
abline(h=c(-2*summary(mod8)$sigma,0,2*summary(mod8)$sigma),col=2)
# Grï¿½fico de residuales comunes  versus variable respuesta
plot(fitted(mod8),residuals(mod8),main="Ajustados vs.Residules comunes modelo 8")
abline(h=c(-2*summary(mod8)$sigma,0,2*summary(mod8)$sigma),col=2)

#Pronï¿½sticos del modelo 2 en la escala original
pronmod8=predict(mod8,newdata=data.frame(t=tnuevo,sen1=sen1n,cos1=cos1n,sen2=sen2n,cos2=cos2n,sen3=sen3n,cos3=cos3n,sen4=sen4n,cos4=cos4n,sen5=sen5n,cos5=cos5n,cos6=cos6n),interval="prediction",level=0.95)
pronmod8=ts(pronmod8,freq=12,start=c(2018,1))
pronmod8

#NO LEER
#Medidas de precisiï¿½n de pronï¿½sticos por I.P modelo 2
amplmod2=amplitud(LIP=pronmod2[,1],LSP=pronmod2[,2]);amplmod2
cobmod2=cobertura(real=ytnuevo,LIP=pronmod2[,2],LSP=pronmod2[,3]);cobmod2

#Medidas de precisiï¿½n pronï¿½sticos puntuales
accuracy(pronmod8,ytnuevo)

plot.ts(residuals(mod8),ylab="Residuales",xlab="Tiempo")
abline(h=c(-2*summary(mod8)$sigma,0,2*summary(mod8)$sigma),col=2)

plot(fitted(mod8),residuals(mod8),ylab="Residuales",xlab="Valores ajustados")
abline(h=c(-2*summary(mod8)$sigma,0,2*summary(mod8)$sigma),col=2)
#____________________________________________________________

efectosestac1=ts(c(exp(coef(mod7)[3:13])*100,100),freq=1,start=1)
efectosestac1b=ts(c(exp(coef(mod8)[3:13])*100,100),freq=1,start=1)

plot(efectosestac1,lwd=2,las=2,type="b",pch=19,
main="Porcentaje estimado de la media de la serie
en mes i con relación a diciembre",
ylim=c(0,100),xaxt="n",xlab="Meses",ylab=expression(paste(exp(hat(delta)[i]),sep="","*",sep="","100%")))
lines(efectosestac1b,type="b",pch=2,lty=2,col=2,lwd=2)
axis(1,at=1:12,labels=c("1","2","3","4","5","6","7","8","9","10","11","12"))
legend("bottomright",legend=c("Modelo 1","Modelo 1b"),pch=c(19,2:4),col=1:4,lty=1:4,lwd=2)
#_______________________________________________________________________-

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
plot(ytnuevo,type="b",pch=05,lty=1,col=1,lwd=2,ylab="Ventas nominales enero 2018 a diciembre 2018",ylim=c(min(ytnuevo,pronmod1,pronmod2,pronmod3,pronmod4,pronmod5,pronmod6,pronmod7,pronmod8),max(ytnuevo,pronmod1,pronmod2,pronmod3,pronmod4,pronmod5,pronmod6,pronmod7,pronmod8)),xaxt="n")
lines(pronmod2,col=3,pch=3,lty=3,type="b",lwd=2)
lines(pronmod4,col=5,pch=5,lty=5,type="b",lwd=2)
lines(pronmod6,col=7,pch=7,lty=7,type="b",lwd=2)
lines(pronmod8,col=9,pch=9,lty=9,type="b",lwd=2)

legend("topleft",legend=c("Original","Pron. Modelo 1","Pron. Modelo 2","Pron. Modelo 3","Pron. Modelo 4","Pron. Modelo 5","Pron. Modelo 6"," Pron. Modelo 7", "Pron. Modelo 8"),bty="n",col=1:8,pch=c(19,2:6),lty=1:8,lwd=2)

#Etiquetando valores en eje x con las fechas de los m=12 pronósticos
axis(1,at=time(ytnuevo),labels=c("ene-18","feb-18","mar-18","abr-18","may-18","jun-18","jul-18","ago-18","sep-18","oct-18","nov-18","dic-18"))

#DESDE AQUI EMPIEZA LO LOCAL_______________________________________________

m=12 # número de periodos a usar en validación cruzada
s=12 #longitud del periodo estacional
n=length(Datos7)-m   #se recorta en 12 datos la serie
t=1:n
yt=ts(Datos7[t],freq=12,start=c(2003,1))

tnuevo=(n+1):length(Datos7) #´indice de tiempo en los pron´osticos
ytnuevo=ts(Datos7[tnuevo],freq=12,start=c(2018,1)) #valores reales de la serie en
#muestra de validación cruzada

#Descomposición aditiva de la serie
descom=decompose(yt,type="additive")

#Componente estacional de la descomposición
St=descom$seasonal

plot(St)
library(forecast)
library(TSA)
#Creando función para extraer correctamente los valores deltai
factoresdeltai=function(descom,s,estacionini){
if(estacionini==1){
deltasi=descom$figure
}
if(estacionini!=1){
j=estacionini;deltasi=c(descom$figure[(s-j+2):s],descom$figure[1:(s-j+1)])
}
deltasi
}

deltas_i=factoresdeltai(descom=descom,s=12,estacionini=1) #Obteniendo valor de los s factores estacionales estimados
                                                      #el período es s=12 y la serie arranca en estación 1
data.frame(deltas_i)
sum(deltas_i)

#Pronósticos para la componente estacional
i=c(1:12) #identificando la estación correspondiente a los m=13 períodos de pronóstico

Stnuevo=deltas_i[i] #Asignando el valor de St a los períodos a pronosticar
Stnuevo=ts(Stnuevo,frequency=12,start=c(2018,1)) #convirtiendo en serie de tiempo al pronóstico de St
Stnuevo

#Desestacionalizando o ajustando estacionalmente a la serie
ytd=yt-St

#LOESS lineal óptimo (AICC) sobre serie desestacionalizada
ajusteLoess1=loess.as(t,ytd,degree=1,criterion="aicc",family="gaussian",plot=F)
summary(ajusteLoess1)
alfa.optim1=ajusteLoess1$pars$span #guardando el valor óptimo del parámetro alfa

#LOESS lineal óptimo (GCV) sobre serie desestacionalizada
ajusteLoess1b=loess.as(t,ytd,degree=1,criterion="gcv",family="gaussian",plot=F)
summary(ajusteLoess1b)
alfa.optim1b=ajusteLoess1b$pars$span #guardando el valor óptimo del parámetro alfa
alfa.optim1b

#LOESS cuadrático (AICC) sobre serie desestacionalizada
ajusteLoess2=loess.as(t,ytd,degree=2,criterion="aicc",family="gaussian",plot=F)
summary(ajusteLoess2)
alfa.optim2=ajusteLoess2$pars$span #guardando el valor óptimo del parámetro alfa
alfa.optim2

#LOESS cuadrático (GCV) sobre serie desestacionalizada
ajusteLoess2b=loess.as(t,ytd,degree=2,criterion="gcv",family="gaussian",plot=F)
summary(ajusteLoess2b)
alfa.optim2b=ajusteLoess2b$pars$span #guardando el valor óptimo del parámetro alfa

#Series de tiempo de los valores de tendencia ajustada
Tt1=ts(fitted(ajusteLoess1),frequency=12,start=c(2003,1)) #Tendencia ajustada por Modelo 1
Tt1b=ts(fitted(ajusteLoess1b),frequency=12,start=c(2003,1)) #Tendencia ajustada por Modelo 1b
Tt2=ts(fitted(ajusteLoess2),frequency=12,start=c(2003,1)) #Tendencia ajustada por Modelo 2
Tt2b=ts(fitted(ajusteLoess2b),frequency=12,start=c(2003,1)) #Tendencia ajustada por Modelo 2b

#GRÁFICOS DE LA SERIE DESESTACIONALIZADA Y SUS AJUSTES LOESS
plot(ytd)
lines(Tt1,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS lineal Criterio AICC"),col=c(1,2),lty=1)

plot(ytd)
lines(Tt1b,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS lineal, criterio GCV"),col=c(1,2),lty=1)

plot(ytd)
lines(Tt2,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS cuadrático (AICC)"),col=c(1,2),lty=1)

plot(ytd)
lines(Tt2b,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS cuadrático (GCV)"),col=c(1,2),lty=1)

#AJUSTES DE LA SERIE POR DESCOMPOSICIÓN ADITIVA & LOESS
ythat1=Tt1+St #Ajuste en Modelo 1
ythat1b=Tt1b+St #Ajuste en Modelo 1b
ythat2=Tt2+St #Ajuste en Modelo 2
ythat2b=Tt2b+St #Ajuste en Modelo 2b

#GRAFICANDO LA SERIE Y SUS AJUSTES POR DESCOMPOSICIÓN & LOESS
plot(Datos7)
lines(ythat1,col=2)
legend("topleft",legend=c("Original","Ajuste por D&LL (AICC)"),col=c(1,2),lty=1)

plot(Datos7,ylab="Ventas en valores nominales")
lines(ythat1b,col=2)
legend("topleft",legend=c("Original","Ajuste D&LL(GCV)"),col=c(1,2),lty=1)

plot(Datos7)
lines(ythat2,col=2)
legend("topleft",legend=c("Original","Ajuste D&LC(AICC)"),col=c(1,2),lty=1)

plot(Datos7)
lines(ythat2b,col=2)
legend("topleft",legend=c("Original","Ajuste D&LC(GCV)"),col=c(1,2),lty=1)

#Residuales de ajuste del modelo 1
et1=yt-ythat1

df1=n-(round(ajusteLoess1$enp)+s-1) #Grados de libertad aproximados del ajuste modelo 1
MSE1=sum(et1^2)/df1 #MSE aproximado del ajuste total del modelo 1
MSE1

#Residuales de ajuste del modelo 1b
et1b=yt-ythat1b

df1b=n-(round(ajusteLoess1b$enp)+s-1) #Grados de libertad aproximados del ajuste modelo 1b
MSE1b=sum(et1b^2)/df1b #MSE aproximado del ajuste total del modelo 1b
MSE1b

#Residuales de ajuste del modelo 2
et2=yt-ythat2

df2=n-(round(ajusteLoess2$enp)+s-1) #Grados de libertad aproximados del ajuste modelo 2
MSE2=sum(et2^2)/df2 #MSE aproximado del ajuste total del modelo 2
MSE2

#Residuales de ajuste del modelo 2b
et2b=yt-ythat2b

df2b=n-(round(ajusteLoess2b$enp)+s-1) #Grados de libertad aproximados del ajuste modelo 2b
MSE2b=sum(et2b^2)/df2b #MSE aproximado del ajuste total del modelo 2b
MSE2b

#Cálculo AIC y BIC aproximados versión exp(Cn*(p))
p1=round(ajusteLoess1$enp)+s-1 #número aproximado de parámetros en ajuste Modelo 1
p1b=round(ajusteLoess1b$enp)+s-1 #número aproximado de parámetros en ajuste Modelo 1b
p2=round(ajusteLoess2$enp)+s-1 #número aproximado de parámetros en ajuste Modelo 2
p2b=round(ajusteLoess2b$enp)+s-1 #número aproximado de parámetros en ajuste Modelo 2b

AIC1=exp(crit.inf.resid(residuales=et1,n.par=p1));AIC1
AIC1b=exp(crit.inf.resid(residuales=et1b,n.par=p1b));AIC1b
AIC2=exp(crit.inf.resid(residuales=et2,n.par=p2));AIC2
AIC2b=exp(crit.inf.resid(residuales=et2b,n.par=p2b));AIC2b

BIC1=exp(crit.inf.resid(residuales=et1,n.par=p1,AIC="FALSE"));BIC1
BIC1b=exp(crit.inf.resid(residuales=et1b,n.par=p1b,AIC="FALSE"));BIC1b
BIC2=exp(crit.inf.resid(residuales=et2,n.par=p2,AIC="FALSE"));BIC2
BIC2b=exp(crit.inf.resid(residuales=et2b,n.par=p2b,AIC="FALSE"));BIC2b

#GRÁFICOS DE RESIDUALES MODELOS POR DESCOMPOSICIÓN & LOESS
#Residuos vs. tiempo
plot(et1,ylim=c(min(-2*sqrt(MSE1),et1),max(2*sqrt(MSE1),et1)))
abline(h=c(-2*sqrt(MSE1),0,2*sqrt(MSE1)),col=2)
legend("topleft",legend="Modelo 1")

plot(et1b,ylim=c(min(-2*sqrt(MSE1b),et1b),max(2*sqrt(MSE1b),et1b)),ylab="Residuales",xlab="Tiempo")
abline(h=c(-2*sqrt(MSE1b),0,2*sqrt(MSE1b)),col=2)
legend("topleft",legend="DL&LL(GCV)")

plot(et2,ylim=c(min(-2*sqrt(MSE2),et2),max(2*sqrt(MSE2),et2)))
abline(h=c(-2*sqrt(MSE2),0,2*sqrt(MSE2)),col=2)
legend("topleft",legend="Modelo 2")

plot(et2b,ylim=c(min(-2*sqrt(MSE2b),et2b),max(2*sqrt(MSE2b),et2b)))
abline(h=c(-2*sqrt(MSE2b),0,2*sqrt(MSE2b)),col=2)
legend("topleft",legend="Modelo 2b")

#Residuos vs. valores ajustados
plot(as.numeric(ythat1),et1,ylim=c(min(-2*sqrt(MSE1),et1),max(2*sqrt(MSE1),et1)))
abline(h=c(-2*sqrt(MSE1),0,2*sqrt(MSE1)),col=2)
legend("topleft",legend="Modelo 1")

plot(as.numeric(ythat1b),et1b,ylim=c(min(-2*sqrt(MSE1b),et1b),max(2*sqrt(MSE1b),et1b)),ylab="Residuales",xlab="Valores Ajustados")
abline(h=c(-2*sqrt(MSE1b),0,2*sqrt(MSE1b)),col=2)
legend("topleft",legend="DL&LL (GCV)")

plot(as.numeric(ythat2),et2,ylim=c(min(-2*sqrt(MSE2),et2),max(2*sqrt(MSE2),et2)))
abline(h=c(-2*sqrt(MSE2),0,2*sqrt(MSE2)),col=2)
legend("topleft",legend="Modelo 2")

plot(as.numeric(ythat2b),et2b,ylim=c(min(-2*sqrt(MSE2b),et2b),max(2*sqrt(MSE2b),et2b)))
abline(h=c(-2*sqrt(MSE2b),0,2*sqrt(MSE2b)),col=2)
legend("topleft",legend="Modelo 2b")

#PRONÓSTICOS LOESS DE LA TENDENCIA
#Pronósticos de tendencia por loess lineal óptimo (AICC)
Ttnuevo1=predict(loess(ytd~t,span=alfa.optim1,degree=1,control=loess.control(surface="direct")),data.frame(t=tnuevo),se=FALSE)
Ttnuevo1=ts(Ttnuevo1,freq=12,start=c(2018,1))#convirtiendo en serie de tiempo al pronóstico de Tt, modelo 1
Ttnuevo1

#Pronósticos de tendencia por loess lineal óptimo (GCV)
Ttnuevo1b=predict(loess(ytd~t,span=alfa.optim1b,degree=1,control=loess.control(surface="direct")),data.frame(t=tnuevo),se=FALSE)
Ttnuevo1b=ts(Ttnuevo1b,freq=12,start=c(2018,1))#convirtiendo en serie de tiempo al pronóstico de Tt, modelo 1b
Ttnuevo1b

#Pronósticos de la tendencia por loess cuadrático óptimo (AICC)
Ttnuevo2=predict(loess(ytd~t,span=alfa.optim2,degree=2,control=loess.control(surface="direct")),data.frame(t=tnuevo),se=FALSE)
Ttnuevo2=ts(Ttnuevo2,freq=12,start=c(2018,1))#convirtiendo en serie de tiempo al pronóstico de Tt, modelo 2
Ttnuevo2

#Pronósticos de la tendencia por loess cuadrático óptimo (GCV)
Ttnuevo2b=predict(loess(ytd~t,span=alfa.optim2b,degree=2,control=loess.control(surface="direct")),data.frame(t=tnuevo),se=FALSE)
Ttnuevo2b=ts(Ttnuevo2b,freq=12,start=c(2018,1))#convirtiendo en serie de tiempo al pronóstico de Tt, modelo 2b
Ttnuevo2b

#PRONÓSTICOS DE LA SERIE POR DESCOMPOSICIÓN & LOESS
ytpron1=Ttnuevo1*Stnuevo #Pronóstico puntual Modelo 1
ytpron1

#Tabla con pronósticos de las componentes y de la serie, Modelo 1
tablapron1=cbind(Pron_Tt=Ttnuevo1,Pron_St=Stnuevo,Pron_serie=ytpron1)
tablapron1

ytpron1b=Ttnuevo1b*Stnuevo #Pronóstico puntual Modelo 1b
ytpron1b

#Tabla con pronósticos de las componentes y de la serie, Modelo 1b
tablapron1b=cbind(Pron_Tt=Ttnuevo1b,Pron_St=Stnuevo,Pron_serie=ytpron1b)
tablapron1b

ytpron2=Ttnuevo2*Stnuevo #Pronóstico puntual Modelo 2

#Tabla con pronósticos de las componentes y de la serie, Modelo 2
tablapron2=cbind(Pron_Tt=Ttnuevo2,Pron_St=Stnuevo,Pron_serie=ytpron2)
tablapron2

ytpron2b=Ttnuevo2b*Stnuevo #Pronóstico puntual Modelo 2b

#Tabla con pronósticos de las componentes y de la serie, Modelo 2b
tablapron2b=cbind(Pron_Tt=Ttnuevo2b,Pron_St=Stnuevo,Pron_serie=ytpron2b)
tablapron2b

#Calculando medidas de precisión de pronósticos del modelo 1
accuracy(ytpron1,ytnuevo)

#Calculando medidas de precisión de pronósticos del modelo 1b
accuracy(ytpron1b,ytnuevo)

#Calculando medidas de precisión de pronósticos del modelo 2
accuracy(ytpron2,ytnuevo)

#Calculando medidas de precisión de pronósticos del modelo 2b
accuracy(ytpron2b,ytnuevo)
#_____________________________________________________________HW!!!!!

#Suavizamiento exponencial Holt-Winters aditivo
suav=HoltWinters(yt,seasonal="additive")
suav

plot(Datos7,ylab="Ventas en valores nominales")
lines(fitted(suav)[,1],col=2)
legend("topleft",legend=c("Original","Ajuste H-W"),col=c(1,2),lty=1)

#Cálculo de AIC y BIC aproximados con exp(Cn*(p))
p3=(s-1)+2 #Aprox. del número de parámetros del suavizamiento
AIC3=exp(crit.inf.resid(residuales=residuals(suav),n.par=p3)); AIC3
BIC3=exp(crit.inf.resid(residuales=residuals(suav),n.par=p3,AIC="FALSE")); BIC3

df3=n-2*s-((s-1)+2)
MSE3=suav$SSE/df3 #MSE aproximado del ajuste total del Suavizamiento
MSE3

#GRÁFICOS DE RESIDUALES MODELO 3
plot(residuals(suav),ylim=c(min(-2*sqrt(MSE3),residuals(suav)),max(2*sqrt(MSE3),residuals(suav))))
abline(h=c(-2*sqrt(MSE3),0,2*sqrt(MSE3)),col=2)
legend("topleft",legend="Modelo 3")

plot(as.numeric(fitted(suav)[,1]),residuals(suav),ylim=c(min(-2*sqrt(MSE3),residuals(suav)),max(2*sqrt(MSE3),residuals(suav))),ylab="Residuales",xlab="Valores Ajustados")
abline(h=c(-2*sqrt(MSE3),0,2*sqrt(MSE3)),col=2)
legend("topleft",legend="H-W")

#Pronósticos e I.P del 95% del suavizamiento
pronos3=predict(suav, n.ahead=12,prediction=T,level=0.95)
pronos3

ytpron3=pronos3[,1] #sólo los pronósticos puntuales del suavizamiento

accuracy(ytpron3,ytnuevo) #Precisión pronósticos puntuales

#Precisión pronósticos por I.P.
#el Lim. inferior de pronóstico en el pronóstico HoltWinters es la tercera columna de pronos3
#el Lim. superior de pronóstico en el pronóstico HoltWinters es la segunda columna de pronos3

amplitud(LIP=pronos3[,3],LSP=pronos3[,2])
cobertura(real=ytnuevo,LIP=pronos3[,3],LSP=pronos3[,2])

#COMPARACIÓN DE EFECTOS ESTACIONALES ESTIMADOS
#extracción de las estimaciones en t=204 de los efectos estacionales según Holt-Winters
#en el vector de coeficientes (que es de longitud s+2=14 e inicia con los valores de nivel y pendiente),
#los efectos de enero-mayo están en este ejemplo, en las posiciones 10 a 14,
#mientras que los correspondientes a junio-diciembre están en las posiciones 3-9
#Ver Tabla 2 en documento del ejemplo

deltasiHW=ts(suav$coef[c(3:14)],freq=1,start=1)

#Estimaciones de los efectos estacionales según filtro de descomposición
deltasDescomp=ts(deltas_i,freq=1,start=1)

#Gráfico de los efectos estacionales estimados
plot(deltasiHW,lwd=3,ylim=c(min(deltasiHW,deltasDescomp),max(deltasiHW,deltasDescomp)),ylab="",xlab="Mes del año")
lines(deltasDescomp,lty=2,lwd=3,col=2)
legend("topleft",legend=c("Efectos estacionales H-W en t=204","Efectos estacionales Filtro de descomposición"),col=1:2,lty=1:2,lwd=3)

#Tabla número de parámetros y criterios de información
tablacriter=cbind(p=c(p1,p1b,p2,p2b,p3),AIC=c(AIC1,AIC1b,AIC2,AIC2b,AIC3),BIC=c(BIC1,BIC1b,BIC2,BIC2b,BIC3))
rownames(tablacriter)=c("Modelo 1","Modelo 1b","Modelo 2","Modelo 2b","Modelo 3")
tablacriter

#Tabla con medidas de precisión de pronósticos puntuales
tablaprecistodos=rbind(DLLAICC=accuracy(ytpron1,ytnuevo),DLLGCV=accuracy(ytpron1b,ytnuevo),DLCAICC=accuracy(ytpron2,ytnuevo),DLCGCV=accuracy(ytpron2b,ytnuevo),HW=accuracy(ytpron3,ytnuevo))[,c(2,3,5)]
rownames(tablaprecistodos)=c("Modelo 1","Modelo 1b","Modelo 2","Modelo 2b","Modelo 3")
tablaprecistodos

#Comparando los pronósticos de los cuatro ajustes locales por Descomposición & Loess y Holt-Winters aditivo
plot(ytnuevo,type="b",pch=19,lty=1,col=1,lwd=2,ylab="Ventas nominales enero 2018 a diciembre 2018",ylim=c(min(ytnuevo,ytpron1,ytpron1b,ytpron2,ytpron2b,ytpron3),max(ytnuevo,ytpron1,ytpron1b,ytpron2,ytpron2b,ytpron3)),xaxt="n")
lines(ytpron1,col=2,pch=2,lty=2,type="b",lwd=2)
lines(ytpron1b,col=3,pch=3,lty=3,type="b",lwd=2)
lines(ytpron2,col=4,pch=4,lty=4,type="b",lwd=2)
lines(ytpron2b,col=5,pch=5,lty=5,type="b",lwd=2)
lines(ytpron3,col=6,pch=6,lty=6,type="b",lwd=2)

#Colocando leyenda en esquina superior izquierda para identificar las series graficadas
#debe usarse los mismos formatos de color (argumento col), tipo de símbolo gráfico (argumento pch)y tipo de
#líneas (argumento lty) usados para cada serie previamente graficada
#las etiquetas "Real", "D&LL(AICC)", "D&LL(GCV)", "D&LC(AICC)", "D&LC(GCV)","HW", corresponden en su orden a los objetos R ytnuevo, ytpron1, ytpron1b, ytpron2, ytpron2b, ytpron3.

legend("topleft",legend=c("Real","D&LL(AICC)","D&LL(GCV)","D&LC(AICC)","D&LC(GCV)","HW"),bty="n",col=1:6,pch=c(19,2:6),lty=1:6,lwd=2)

#Etiquetando valores en eje x con las fechas de los m=12 pronósticos
axis(1,at=time(ytnuevo),labels=c("ene-18","feb-18","mar-18","abr-18","may-18","jun-18","jul-18","ago-18","sep-18","oct-18","nov-18","dic-18"))

#ESTABILIDAD__________________________________________________________

#DEFINIENDO VARIABLE ASOCIADA A LA ESTACIONALIDAD Y
library(TSA)

#DEFINIENDO ÍNDICE DE TIEMPO PARA TODOS LOS DATOS
t=1:length(log(yt))-12
mod7=lm(log(yt)~t+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)

#FUNCIÓN PARA RECURSIVA PARA ANÁLISIS DE ESTABILIDAD DEL MODELO GLOBAL
estim=function(n){
modelo=lm(log(yt)[1:n]~t[1:n]+I1[1:n]+I2[1:n]+I3[1:n]+I4[1:n]+I5[1:n]+I6[1:n]+I7[1:n]+I8[1:n]+I9[1:n]+I10[1:n]+I11[1:n])
resul=cbind(coef(modelo),confint(modelo))
resul
}

#tomar mínimo n=max(2*s,k+1), s=No. períodos estacionales y k=No. de regresoras
n=matrix(1:length(log(yt)),ncol=1) #matriz columna con los tamaños de muestra a usar en las estimaiones recursivas
n
#Cálculo de las estimaciones recursivas. Las matrices resultantes
#se guardan en un objeto tipo arreglo
#En argumento dim=c(6,3,nrow(n)), la primera cifra (6) es el número de parámetros del modelo
b=array(apply(n,1,estim),dim=c(13,3,nrow(n)))
b

#Separando las estimaciones recursivas por parámetros
#información de los interceptos: fila1: estimación, fila2:LI, fila3:LS
betas0=b[1,,]

#información de beta1: fila1: estimación, fila2:LI, fila3:LS
betas1=b[2,,]

#información de delta1: fila1: estimación, fila2:LI, fila3:LS
deltas1=b[3,,]

#información de delta2: fila1: estimación, fila2:LI, fila3:LS
deltas2=b[4,,]

#información de delta3: fila1: estimación, fila2:LI, fila3:LS
deltas3=b[5,,]

#información de delta4: fila1: estimación, fila2:LI, fila3:LS
deltas4=b[6,,]

#información de delta5: fila1: estimación, fila2:LI, fila3:LS
deltas5=b[7,,]

#información de delta6: fila1: estimación, fila2:LI, fila3:LS
deltas6=b[8,,]

#información de delta7: fila1: estimación, fila2:LI, fila3:LS
deltas7=b[9,,]

#información de delta8: fila1: estimación, fila2:LI, fila3:LS
deltas8=b[10,,]

#información de delta9: fila1: estimación, fila2:LI, fila3:LS
deltas9=b[11,,]

#información de delta10: fila1: estimación, fila2:LI, fila3:LS
deltas10=b[12,,]

#información de delta11: fila1: estimación, fila2:LI, fila3:LS
deltas11=b[13,,]

#Graficando los beta0 y sus I.C del 95%
matplot(n,t(betas0),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(beta)[0]))
abline(h=coef(mod7)[[1]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de beta0
text(80,coef(mod7)[[1]],expression(paste(hat(beta)[0]==4.591855)),pos=3)
#____________________________________________________________________
matplot(n,t(betas0),type='l',lty=c(1,2,2),col=1,ylim=c(4.3,4.8),lwd=1.5,ylab=expression(hat(beta)[0]))
abline(h=coef(mod7)[[1]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de beta0
text(80,coef(mod7)[[1]],expression(paste(hat(beta)[0]==4.591855)),pos=3)
#_____________________________________________________________________

#Graficando los beta1 y sus I.C del 95%. Esta gráfica no resulta con un rango apropiado del eje Y
matplot(n,t(betas1),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(beta)[1]))
abline(h=coef(mod7)[[2]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de beta1
text(80,0.0005,expression(paste(hat(beta)[1]==0.001988391)),pos=3)
#_______________________________________________________
#Graficando los beta1 y sus I.C del 95%. Se ajusta límites eje Y para ver cómo se comporta estimación global de beta1
matplot(n,t(betas1),type='l',lty=c(1,2,2),ylim=c(-0.005,0.01),col=1,lwd=1.5,ylab=expression(hat(beta)[1]))
abline(h=coef(mod7)[[2]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de beta1
text(80,0.025,expression(paste(hat(beta)[1]==0.001988391)),pos=3)
#______________________________________________________________
#Graficando los delta1 y sus I.C del 95%
matplot(n,t(deltas1),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[1]))
abline(h=coef(mod7)[[3]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta1
text(70,-0.13,expression(paste("con todos los datos,",sep=" ",hat(delta)[1]== -0.5547172)),pos=3)

#Graficando los delta2 y sus I.C del 95%
matplot(n,t(deltas2),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[2]))
abline(h=coef(mod7)[[4]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta2
text(70,-0.02,expression(paste("con todos los datos,",sep=" ",hat(delta)[2]==-0.3778822)),pos=3)

#Graficando los delta3 y sus I.C del 95%
matplot(n,t(deltas3),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[3]))
abline(h=coef(mod7)[[5]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[3]==-0.320753)),pos=3)

#Graficando los delta4 y sus I.C del 95%
matplot(n,t(deltas4),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[4]))
abline(h=coef(mod7)[[6]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[4]==-0.3526433)),pos=3)

#Graficando los delta5 y sus I.C del 95%
matplot(n,t(deltas5),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[5]))
abline(h=coef(mod7)[[7]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[5]==-0.2830985)),pos=3)

#Graficando los delta6 y sus I.C del 95%
matplot(n,t(deltas6),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[6]))
abline(h=coef(mod7)[[8]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[6]==-0.2859157)),pos=3)

#Graficando los delta7 y sus I.C del 95%
matplot(n,t(deltas7),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[7]))
abline(h=coef(mod7)[[9]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[7]==-0.2978616)),pos=3)

#Graficando los delta8 y sus I.C del 95%
matplot(n,t(deltas8),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[8]))
abline(h=coef(mod7)[[10]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[8]==-0.3156848)),pos=3)

#Graficando los delta9 y sus I.C del 95%
matplot(n,t(deltas9),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[9]))
abline(h=coef(mod7)[[11]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[9]==-0.1880609)),pos=3)

#Graficando los delta10 y sus I.C del 95%
matplot(n,t(deltas10),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[10]))
abline(h=coef(mod7)[[12]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[10]==-0.1259012)),pos=3)

#Graficando los delt11 y sus I.C del 95%
matplot(n,t(deltas11),type='l',lty=c(1,2,2),col=1,lwd=1.5,ylab=expression(hat(delta)[11]))
abline(h=coef(mod7)[[13]],lty=1,col=2,lwd=2) #línea de referencia horizontal pasando por estimación global de delta3
text(70,0.001,expression(paste("con todos los datos,",sep=" ",hat(delta)[11]==-0.01859329)),pos=3)


#Obtención de residuales recursivos y gráficos CUSUMt con modelo log cuadrático estacional con indicadoras
library(strucchange)
rr=recresid(mod7)
nf=layout(rbind(c(0,1,1,0),c(0,2,2,0)))
plot(rr, type = "l",ylab="Residuales recursivos",xlab="t")
abline(h=0,col=2,lwd=2)

plot(efp(log(yt)~t+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11,type="Rec-CUSUM"),lwd=2)

#Test CUSUM recursivo para cambio estructural del modelo log cuadrático estacional con indicadoras
test=sctest(log(yt)~t+I1+I2+I3+I4+I5+I6+I7+I8+I9+I10+I11)
test
#_____________________________________________________________________________

#Comparando los pronósticos de los cuatro ajustes locales por Descomposición & Loess y Holt-Winters aditivo
plot(ytnuevo,type="b",pch=19,lty=1,col=1,lwd=2,ylab="Ventas nominales enero 2018 a diciembre 2018",ylim=c(min(ytnuevo,ytpron1b,ytpron3,pronmod7,pronmod8),max(ytnuevo,ytpron1b,ytpron3,pronmod7,pronmod8)),xaxt="n")
lines(pronmod7,col=8,pch=8,lty=8,type="b",lwd=2)
lines(pronmod8,col=9,pch=9,lty=9,type="b",lwd=2)
lines(ytpron1b,col=3,pch=3,lty=3,type="b",lwd=2)
lines(ytpron3,col=6,pch=6,lty=6,type="b",lwd=2)

#Colocando leyenda en esquina superior izquierda para identificar las series graficadas
#debe usarse los mismos formatos de color (argumento col), tipo de símbolo gráfico (argumento pch)y tipo de
#líneas (argumento lty) usados para cada serie previamente graficada
#las etiquetas "Real", "D&LL(GCV)", "HW", "Log-lineal estacional","Exponencial-lineal estacional", corresponden en su orden a los objetos R ytnuevo, ytpron1, ytpron1b, ytpron2, ytpron2b, ytpron3.

legend("topleft",legend=c("Real","D&LL(GCV)","HW","Log-lineal","Exponencial-lineal"),bty="n",col=1:6,pch=c(19,2:6),lty=1:6,lwd=2)

#Etiquetando valores en eje x con las fechas de los m=12 pronósticos
axis(1,at=time(ytnuevo),labels=c("ene-18","feb-18","mar-18","abr-18","may-18","jun-18","jul-18","ago-18","sep-18","oct-18","nov-18","dic-18"))

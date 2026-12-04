library(TSA)
library(forecast)
library(lmtest)
library(pdR)

#Creando función usuario para obtener test Box-Pierce y Ljung-Box
BP.LB.test=function(serie,maxlag,type="Box"){
aux=floor(maxlag/6);
X.squared=c(rep(NA,aux))
df=c(rep(NA,aux))
p.value=c(rep(NA,aux))
for(i in 1:aux){
test=Box.test(serie,lag=(6*i),type=type)
X.squared[i]=test[[1]]
df[i]=test[[2]]
p.value[i]=test[[3]]
}
lag=6*c(1:aux)
teste=as.data.frame(cbind(X.squared,df,p.value))
rownames(teste)=lag
teste
}

#Creando función usuario crit.inf.resid() para calcular C*n(p)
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

#monthly international airline passengers, Jan. 1949 - Dec. 1960
#unit: thousands of passengers; January 1949 to December 1960
datos=scan()  
112 118 132 129 121 135 148 148 136 119 104 118 115 126
141 135 125 149 170 170 158 133 114 140 145 150 178 163
172 178 199 199 184 162 146 166 171 180 193 181 183 218
230 242 209 191 172 194 196 196 236 235 229 243 264 272
237 211 180 201 204 188 235 227 234 264 302 293 259 229
203 229 242 233 267 269 270 315 364 347 312 274 237 278
284 277 317 313 318 374 413 405 355 306 271 306 315 301
356 348 355 422 465 467 404 347 305 336 340 318 362 348
363 435 491 505 404 359 310 337 360 342 406 396 420 472
548 559 463 407 362 405 417 391 419 461 472 535 622 606
508 461 390 432

datos=ts(datos,freq=12,start=c(1949,1))
plot(datos)

#############################################
#Modelos sobre log con validación cruzada
#############################################
n=length(datos)-12
t=1:n
yt=ts(datos[t],freq=12,start=c(1949,1)) #serie recortada en 12 observaciones
diflog1=diff(log(yt)) #primera diferencia regular de logYt
diflog12=diff(log(yt),12) #Primera diferencia estacional de logYt
diflog1.12=diff(diff(log(yt),12),1) #Diferencia estacional-regular de log

#Test HEGY de raíces unitarias 
HEGY.test(wts=log(yt),itsd=c(0,0,c(0)),selectlags=list(mode="aic", Pmax=12))$stats

#Análisis serie, diferencia regular, estacional y regular-estacional combinadas
#con los primeros n=132
win.graph(height=7,width=14)
layout(rbind(c(1,2,3,4),c(5,6,7,8)))
plot(log(yt))
plot(diflog1)
plot(diflog12)
plot(diflog1.12)
acf(as.numeric(log(yt)),ci.type="ma",lag.max=48)
acf(as.numeric(diflog1),ci.type="ma",lag.max=48)
acf(as.numeric(diflog12),ci.type="ma",lag.max=48,lwd=2)
acf(as.numeric(diflog1.12),ci.type="ma",lag.max=48,lwd=2)


#ACF-PACF de serie diferencia combinada regular y estacional sobre log de datos recortados
layout(rbind(c(1),c(2)))
acf(as.numeric(diflog1.12),ci.type="ma",lag.max=48,lwd=2)
abline(v=seq(12,48,by=12),col=2,lty=2)
pacf(as.numeric(diflog1.12),lag.max=48,lwd=2)
abline(v=seq(12,48,by=12),col=2,lty=2)

#Identificación auto.arima con criterios AIC y BIC usando test OCSB de raíces estacionales 
auto.arima(log(yt),ic="aic",seasonal.test="ocsb")
auto.arima(log(yt),ic="bic",seasonal.test="ocsb")

win.graph(width=8,height=5)
plot(armasubsets(diflog1.12,nar=12,nma=12))

win.graph(width=8,height=5)
plot(armasubsets(diflog1.12,nar=18,nma=18))

win.graph(width=8,height=5)
plot(armasubsets(diflog1.12,nar=24,nma=24))

modelo1=Arima(log(yt),order=c(0,1,3),seasonal=list(order=c(0,1,1)),method="ML")
coeftest(modelo1) #Tabla completa de parámetros estimados. Valores P bajo N(0,1)

modelo2=Arima(log(yt),order=c(0,1,1),seasona=list(order=c(0,1,1)),method="ML")
coeftest(modelo2) 

modelo3=Arima(log(yt),order=c(1,1,0),seasona=list(order=c(0,1,1)),method="ML")
coeftest(modelo3) 

modelo4=Arima(log(yt),order=c(11,1,1),seasonal=list(order=c(0,1,1)),fixed=c(rep(0,10),NA,NA,NA),method="ML")
coeftest(modelo4) 

modelo5=Arima(log(yt),order=c(11,1,11),seasonal=list(order=c(1,1,2)),fixed=c(rep(0,8),NA,0,NA,rep(0,5),NA,NA,rep(0,3),NA,NA,NA,NA),method="ML")
coeftest(modelo5)

#Gráficas de serie real y ajustadas
yhat1=exp(modelo1$fitted)*exp(modelo1$sigma2/2)
yhat2=exp(modelo2$fitted)*exp(modelo2$sigma2/2)
yhat3=exp(modelo3$fitted)*exp(modelo3$sigma2/2)
yhat4=exp(modelo4$fitted)*exp(modelo4$sigma2/2)
yhat5=exp(modelo5$fitted)*exp(modelo5$sigma2/2)

win.graph(width=18,height=13)
layout(rbind(c(1,2,3),c(4,5,6)))
plot(datos)
lines(yhat1,col=2)
legend("topleft",legend=c("Original","Ajuste modelo 1"),col=1:2,lty=1)
plot(datos)
lines(yhat2,col=2)
legend("topleft",legend=c("Original","Ajuste modelo 2"),col=1:2,lty=1)
plot(datos)
lines(yhat3,col=2)
legend("topleft",legend=c("Original","Ajuste modelo 3"),col=1:2,lty=1)
plot(datos)
lines(yhat4,col=2)
legend("topleft",legend=c("Original","Ajuste modelo 4"),col=1:2,lty=1)
plot(datos)
lines(yhat5,col=2)
legend("topleft",legend=c("Original","Ajuste modelo 5"),col=1:2,lty=1)

#Cálculo de AIC y BIC versión exp(Cn*(p))
#seudo residuos
resorig1=yt-yhat1
resorig2=yt-yhat2
resorig3=yt-yhat3
resorig4=yt-yhat4
resorig5=yt-yhat5

AIC1=exp(crit.inf.resid(resorig1,n.par=4));AIC1
AIC2=exp(crit.inf.resid(resorig2,n.par=2));AIC2
AIC3=exp(crit.inf.resid(resorig3,n.par=2));AIC3
AIC4=exp(crit.inf.resid(resorig4,n.par=3));AIC4
AIC5=exp(crit.inf.resid(resorig5,n.par=8));AIC5

BIC1=exp(crit.inf.resid(resorig1,n.par=4,AIC="FALSE"));BIC1
BIC2=exp(crit.inf.resid(resorig2,n.par=2,AIC="FALSE"));BIC2
BIC3=exp(crit.inf.resid(resorig3,n.par=2,AIC="FALSE"));BIC3
BIC4=exp(crit.inf.resid(resorig4,n.par=3,AIC="FALSE"));BIC4
BIC5=exp(crit.inf.resid(resorig5,n.par=8,AIC="FALSE"));BIC5

CI=data.frame(AIC=c(AIC1,AIC2,AIC3,AIC4,AIC5),BIC=c(BIC1,BIC2,BIC3,BIC4,BIC5),row.names=c("Modelo1","Modelo2","Modelo3","Modelo4","Modelo5"))
CI

#Residuales y sus ACF y PACF
layout(rbind(c(1,2),c(3,4)))
plot.ts(residuals(modelo1))
abline(h=c(-2*sqrt(modelo1$sigma2),0,2*sqrt(modelo1$sigma2)),col=2)
plot(as.numeric(modelo1$fitted),residuals(modelo1))
abline(h=c(-2*sqrt(modelo1$sigma2),0,2*sqrt(modelo1$sigma2)),col=2)
acf(as.numeric(residuals(modelo1)),ci.type="ma",lag.max=48)
pacf(as.numeric(residuals(modelo1)),lag.max=48)

layout(rbind(c(1,2),c(3,4)))
plot.ts(residuals(modelo2))
abline(h=c(-2*sqrt(modelo2$sigma2),0,2*sqrt(modelo2$sigma2)),col=2)
plot(as.numeric(modelo2$fitted),residuals(modelo2))
abline(h=c(-2*sqrt(modelo2$sigma2),0,2*sqrt(modelo2$sigma2)),col=2)
acf(as.numeric(residuals(modelo2)),ci.type="ma",lag.max=48)
pacf(as.numeric(residuals(modelo2)),lag.max=48)

layout(rbind(c(1,2),c(3,4)))
plot.ts(residuals(modelo3))
abline(h=c(-2*sqrt(modelo3$sigma2),0,2*sqrt(modelo3$sigma2)),col=2)
plot(as.numeric(modelo3$fitted),residuals(modelo3))
abline(h=c(-2*sqrt(modelo3$sigma2),0,2*sqrt(modelo3$sigma2)),col=2)
acf(as.numeric(residuals(modelo3)),ci.type="ma",lag.max=48)
pacf(as.numeric(residuals(modelo3)),lag.max=48)

layout(rbind(c(1,2),c(3,4)))
plot.ts(residuals(modelo4))
abline(h=c(-2*sqrt(modelo4$sigma2),0,2*sqrt(modelo4$sigma2)),col=2)
plot(as.numeric(modelo4$fitted),residuals(modelo4))
abline(h=c(-2*sqrt(modelo4$sigma2),0,2*sqrt(modelo4$sigma2)),col=2)
acf(as.numeric(residuals(modelo4)),ci.type="ma",lag.max=48)
pacf(as.numeric(residuals(modelo4)),lag.max=48)

layout(rbind(c(1,2),c(3,4)))
plot.ts(residuals(modelo5))
abline(h=c(-2*sqrt(modelo5$sigma2),0,2*sqrt(modelo5$sigma2)),col=2)
plot(as.numeric(modelo5$fitted),residuals(modelo5))
abline(h=c(-2*sqrt(modelo5$sigma2),0,2*sqrt(modelo5$sigma2)),col=2)
acf(as.numeric(residuals(modelo5)),ci.type="ma",lag.max=48)
pacf(as.numeric(residuals(modelo5)),lag.max=48)


#Test Ljung Box y Shapiro
BP.LB.test(residuals(modelo1),maxlag=48,type="Ljung")
shapiro.test(residuals(modelo1))

BP.LB.test(residuals(modelo2),maxlag=48,type="Ljung")
shapiro.test(residuals(modelo2))

BP.LB.test(residuals(modelo3),maxlag=48,type="Ljung")
shapiro.test(residuals(modelo3))

BP.LB.test(residuals(modelo4),maxlag=48,type="Ljung")
shapiro.test(residuals(modelo4))

BP.LB.test(residuals(modelo5),maxlag=48,type="Ljung")
shapiro.test(residuals(modelo5))

#Gráficos probabilidad normal sólo modelos 1 a 4 pues en 5 se rechaza RB
layout(rbind(c(1,1,2,2),c(3,3,4,4)))
qqnorm(residuals(modelo1),main="modelo1")
qqline(residuals(modelo1))
qqnorm(residuals(modelo2),main="modelo2")
qqline(residuals(modelo2))
qqnorm(residuals(modelo3),main="modelo3")
qqline(residuals(modelo3))
qqnorm(residuals(modelo4),main="modelo4")
qqline(residuals(modelo4))


#Pronósticos y su precisión
tnuevo=(n+1):length(datos) #valor índice de tiempo en los pronósticos
ynuevo=ts(datos[tnuevo],freq=12,start=c(1960,1)) #valor serie en las últimos 10 tiempo

pred1=exp(as.data.frame(forecast(modelo1,h=12,level=95)))*exp(modelo1$sigma2/2) 
pred1=ts(pred1,freq=12,start=c(1960,1))
pred1
pred2=exp(as.data.frame(forecast(modelo2,h=12,level=95)))*exp(modelo2$sigma2/2) 
pred2=ts(pred2,freq=12,start=c(1960,1))
pred2
pred3=exp(as.data.frame(forecast(modelo3,h=12,level=95)))*exp(modelo3$sigma2/2) 
pred3=ts(pred3,freq=12,start=c(1960,1))
pred3
pred4=exp(as.data.frame(forecast(modelo4,h=12,level=95)))*exp(modelo4$sigma2/2) 
pred4=ts(pred4,freq=12,start=c(1960,1))
pred4
pred5=exp(as.data.frame(forecast(modelo5,h=12,level=95)))*exp(modelo5$sigma2/2) 
pred5=ts(pred5,freq=12,start=c(1960,1))
pred5

plot(ynuevo,lwd=2,ylim=c(350,700))
lines(pred1[,1],col=2,lwd=2)
lines(pred2[,1],col=3,lwd=2)
lines(pred3[,1],col=4,lwd=2)
lines(pred4[,1],col=5,lwd=2)
lines(pred5[,1],col=6,lwd=2)
legend("topleft",legend=c("Original","pred1","Pred2","Pred3","Pred4","Pred5"),col=1:6,lty=1,lwd=2)

amp1=amplitud(LIP=pred1[,2],LSP=pred1[,3])
amp2=amplitud(LIP=pred2[,2],LSP=pred2[,3])
amp3=amplitud(LIP=pred3[,2],LSP=pred3[,3])
amp4=amplitud(LIP=pred4[,2],LSP=pred4[,3])
amp5=amplitud(LIP=pred5[,2],LSP=pred5[,3])

cob1=cobertura(real=ynuevo,LIP=pred1[,2],LSP=pred1[,3])
cob2=cobertura(real=ynuevo,LIP=pred2[,2],LSP=pred2[,3])
cob3=cobertura(real=ynuevo,LIP=pred3[,2],LSP=pred3[,3])
cob4=cobertura(real=ynuevo,LIP=pred4[,2],LSP=pred4[,3])
cob5=cobertura(real=ynuevo,LIP=pred5[,2],LSP=pred5[,3])

#Tabla con todas las medidas de precisión de pronósticos
tablaprec=data.frame(AmplitudI.P=c(amp1,amp2,amp3,amp4,amp5),Cobertura=c(cob1,cob2,cob3,cob4,cob5),
RMSE=c(accuracy(pred1[,1],ynuevo)[2],accuracy(pred2[,1],ynuevo)[2],accuracy(pred3[,1],ynuevo)[2],accuracy(pred4[,1],ynuevo)[2],accuracy(pred5[,1],ynuevo)[2]),
MAE=c(accuracy(pred1[,1],ynuevo)[3],accuracy(pred2[,1],ynuevo)[3],accuracy(pred3[,1],ynuevo)[3],accuracy(pred4[,1],ynuevo)[3],accuracy(pred5[,1],ynuevo)[3]),
MAPE=c(accuracy(pred1[,1],ynuevo)[5],accuracy(pred2[,1],ynuevo)[5],accuracy(pred3[,1],ynuevo)[5],accuracy(pred4[,1],ynuevo)[5],accuracy(pred5[,1],ynuevo)[5]),
row.names=c("modelo1","modelo2","modelo3","modelo4","modelo5"))
tablaprec
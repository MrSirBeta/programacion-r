library(forecast)
library(TSA)
library(timsac)
library(lmtest)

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

#Función usuario para obtener resultados Ljung-Box
#como se presentan en estas notas de clase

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

#Lectura de los datos
datos=read.table(file.choose(),header=F) #Leer EXCHYENDOLAR.txt
datos=ts(datos,freq=12,start=c(1973,1))

layout(rbind(c(1,2),c(3,4)))
#Gráficas de la serie, su diferencia y de log y su diferencia
plot(datos,ylab=expression(Y[t]))
plot(diff(datos),ylab=expression(paste(nabla,sep="",Y[t]))) 
abline(h=mean(diff(datos)))
plot(log(datos),ylab=expression(log(Y[t])))
plot(diff(log(datos)),ylab=expression(paste(nabla,sep="",log(Y[t]))))
abline(h=mean(diff(log(datos))))


#definición del tamaño de la muestra a usar para ajuste
#variable de tiempo en el ajuste y en pronóstico con modelos lineales
n=length(datos)-19
t=1:n
tnuevo=(n+1):length(datos)
pmax=floor(n^0.25)+1 #define número máximo de p en testes ADF

#Serie recortada, escala original
yt=ts(datos[t],freq=12,start=c(1973,1))

#log de la serie recortada a ajustar y su primera diferencia
lny=ts(log(datos[t]),freq=12,start=c(1973,1))
dif1lny=diff(lny)

ytf=ts(datos[tnuevo],freq=12,start=c(1995,1))
layout(rbind(c(1,2),c(3,4)))
#Gráficas de ACF's y PAC's del log y de su diferencia
acf(as.numeric(lny),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF",sep=" ","de",sep=" ",log(Y[t]))))
pacf(as.numeric(lny),lag.max=36,ci.col="red",main=expression(paste("PACF",sep=" ","de",sep=" ",log(Y[t]))))
acf(as.numeric(dif1lny),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF",sep=" ","de",sep=" ",nabla,sep="",log(Y[t]))))
pacf(as.numeric(dif1lny),lag.max=36,ci.col="red",main=expression(paste("PACF",sep=" ","de",sep=" ",nabla,sep="",log(Y[t]))))

#Identificación de modelos ARMA para la diferencia del log
eacf(dif1lny,ar.max=13,ma.max=13)
autoarmafit(dif1lny) #no corre en versión R 3.3.3

#Identificación modelo ARIMA para log usando BIC
auto.arima(lny,ic="bic")
auto.arima(diff(lny),ic="bic")

mean(dif1lny)

#ajustes modelos ARIMA identificados

#ARIMA(1,1,0)
modelo1=Arima(lny,order=c(1,1,0),method="ML")
k1=1
df1=n-k1
coeftest(modelo1,df=df1)
ythat1=exp(modelo1$fitted)*exp(modelo1$sigma2/2)
plot(datos);lines(ythat1,col=2)
legend("topright",legend=c("Real","Ajuste Modelo1"),col=1:2,lty=1,lwd=2)

seudores1=yt-ythat1
aic1=exp(crit.inf.resid(seudores1,n.par=k1))
aic1
bic1=exp(crit.inf.resid(seudores1,n.par=k1,AIC="FALSE"))
bic1

layout(rbind(c(1,2),c(3,4)))
plot(residuals(modelo1),main=expression(paste("Residuos ARIMA(1,1,0) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo1$sigma2),0,2*sqrt(modelo1$sigma2)),col=2)
plot(as.numeric(modelo1$fitted),residuals(modelo1),main=expression(paste("Residuos ARIMA(1,1,0) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo1$sigma2),0,2*sqrt(modelo1$sigma2)),col=2)
acf(as.numeric(residuals(modelo1)),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF residuos ARIMA(1,1,0) para",sep=" ",log(Y[t]))))
pacf(as.numeric(residuals(modelo1)),lag.max=36,ci.col="red",main=expression(paste("PACF residuos ARIMA(1,1,0) para",sep=" ",log(Y[t]))))

BP.LB.test(residuals(modelo1),maxlag=36,type="Ljung")
shapiro.test(residuals(modelo1))
qqnorm(residuals(modelo1));qqline(residuals(modelo1))
legend("topleft",legend=c("Modelo1","VP-Shapiro=0.001357"))
#predicciones 
predmodelo1=ts(exp(as.data.frame(forecast(modelo1,h=19,level=95)))*exp(modelo1$sigma2/2),freq=12,start=c(1995,1))
predmodelo1
accuracy(predmodelo1[,1],ytf)

Amplmodelo1=amplitud(LIP=predmodelo1[,2],LSP=predmodelo1[,3]);Amplmodelo1
Cobmodelo1=cobertura(real=ytf,LIP=predmodelo1[,2],LSP=predmodelo1[,3]); Cobmodelo1

#Modelo 2: ARIMA(0,1,1)
modelo2=Arima(lny,order=c(0,1,1),method="ML")
k2=1
df2=n-k2
coeftest(modelo2,df=df2)
ythat2=exp(modelo2$fitted)*exp(modelo2$sigma2/2)
plot(datos);lines(ythat2,col=2)
legend("topright",legend=c("Real","Ajuste modelo2"),col=1:2,lty=1,lwd=2)

seudores2=yt-ythat2
aic2=exp(crit.inf.resid(seudores2,n.par=k2))
aic2
bic2=exp(crit.inf.resid(seudores2,n.par=k2,AIC="FALSE"))
bic2

layout(rbind(c(1,2),c(3,4)))
plot(residuals(modelo2),main=expression(paste("Residuos ARIMA(0,1,1) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo2$sigma2),0,2*sqrt(modelo2$sigma2)),col=2)
plot(as.numeric(modelo2$fitted),residuals(modelo2),main=expression(paste("Residuos ARIMA(0,1,1) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo2$sigma2),0,2*sqrt(modelo2$sigma2)),col=2)
acf(as.numeric(residuals(modelo2)),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF residuos ARIMA(0,1,1) para",sep=" ",log(Y[t]))))
pacf(as.numeric(residuals(modelo2)),lag.max=36,ci.col="red",main=expression(paste("PACF residuos ARIMA(0,1,1) para",sep=" ",log(Y[t]))))

BP.LB.test(residuals(modelo2),maxlag=36,type="Ljung")
shapiro.test(residuals(modelo2))
qqnorm(residuals(modelo2));qqline(residuals(modelo2))
legend("topleft",legend=c("Modelo2","VP-Shapiro=0.0007589"))

#predicciones 
predmodelo2=ts(exp(as.data.frame(forecast(modelo2,h=19,level=95)))*exp(modelo2$sigma2/2),freq=12,start=c(1995,1))
predmodelo2
accuracy(predmodelo2[,1],ytf)

Amplmodelo2=amplitud(LIP=predmodelo2[,2],LSP=predmodelo2[,3]);Amplmodelo2
Cobmodelo2=cobertura(real=ytf,LIP=predmodelo2[,2],LSP=predmodelo2[,3]); Cobmodelo2

#ARIMA(2,1,3)
modelo3=Arima(lny,order=c(2,1,3),method="ML",optim.method="L-BFGS-B") #se cambio método de optimización para evitar NAs en errores estándar
k3=5
df3=n-k3
coeftest(modelo3,df=df3)
ythat3=exp(modelo3$fitted)*exp(modelo3$sigma2/2)
plot(datos);lines(ythat3,col=2)
legend("topright",legend=c("Real","Ajuste modelo3"),col=1:2,lty=1,lwd=2)

seudores3=yt-ythat3
aic3=exp(crit.inf.resid(seudores3,n.par=k3))
aic3
bic3=exp(crit.inf.resid(seudores3,n.par=k3,AIC="FALSE"))
bic3

layout(rbind(c(1,2),c(3,4)))
plot(residuals(modelo3),main=expression(paste("Residuos ARIMA(2,1,3) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo3$sigma2),0,2*sqrt(modelo3$sigma2)),col=2)
plot(as.numeric(modelo3$fitted),residuals(modelo3),main=expression(paste("Residuos ARIMA(2,1,3) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo3$sigma2),0,2*sqrt(modelo3$sigma2)),col=2)
acf(as.numeric(residuals(modelo3)),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF residuos ARIMA(2,1,3) para",sep=" ",log(Y[t]))))
pacf(as.numeric(residuals(modelo3)),lag.max=36,ci.col="red",main=expression(paste("PACF residuos ARIMA(2,1,3) para",sep=" ",log(Y[t]))))

BP.LB.test(residuals(modelo3),maxlag=36,type="Ljung")
shapiro.test(residuals(modelo3))
qqnorm(residuals(modelo3));qqline(residuals(modelo3))
legend("topleft",legend=c("Modelo3","VP-Shapiro=0.001308"))

#predicciones 
predmodelo3=ts(exp(as.data.frame(forecast(modelo3,h=19,level=95)))*exp(modelo3$sigma2/2),freq=12,start=c(1995,1))
predmodelo3
accuracy(predmodelo3[,1],ytf)

Amplmodelo3=amplitud(LIP=predmodelo3[,2],LSP=predmodelo3[,3]);Amplmodelo3
Cobmodelo3=cobertura(real=ytf,LIP=predmodelo3[,2],LSP=predmodelo3[,3]); Cobmodelo3

#ARIMA(3,1,2)
modelo4=Arima(lny,order=c(3,1,2),method="ML")
k4=5
df4=n-k4
coeftest(modelo4,df=df4)
ythat4=exp(modelo4$fitted)*exp(modelo4$sigma2/2)
plot(datos);lines(ythat4,col=2)
legend("topright",legend=c("Real","Ajuste modelo4"),col=1:2,lty=1,lwd=2)

seudores4=yt-ythat4
aic4=exp(crit.inf.resid(seudores4,n.par=k4))
aic4
bic4=exp(crit.inf.resid(seudores4,n.par=k4,AIC="FALSE"))
bic4

layout(rbind(c(1,2),c(3,4)))
plot(residuals(modelo4),main=expression(paste("Residuos ARIMA(3,1,2) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo4$sigma2),0,2*sqrt(modelo4$sigma2)),col=2)
plot(as.numeric(modelo4$fitted),residuals(modelo4),main=expression(paste("Residuos ARIMA(3,1,2) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo4$sigma2),0,2*sqrt(modelo4$sigma2)),col=2)
acf(as.numeric(residuals(modelo4)),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF residuos ARIMA(3,1,2) para",sep=" ",log(Y[t]))))
pacf(as.numeric(residuals(modelo4)),lag.max=36,ci.col="red",main=expression(paste("PACF residuos ARIMA(3,1,2) para",sep=" ",log(Y[t]))))

BP.LB.test(residuals(modelo4),maxlag=36,type="Ljung")
shapiro.test(residuals(modelo4))
qqnorm(residuals(modelo4));qqline(residuals(modelo4))
legend("topleft",legend=c("modelo4","VP-Shapiro=0.000936"))

#predicciones 
predmodelo4=ts(exp(as.data.frame(forecast(modelo4,h=19,level=95)))*exp(modelo4$sigma2/2),freq=12,start=c(1995,1))
predmodelo4
accuracy(predmodelo4[,1],ytf)
Amplmodelo4=amplitud(LIP=predmodelo4[,2],LSP=predmodelo4[,3]);Amplmodelo4
Cobmodelo4=cobertura(real=ytf,LIP=predmodelo4[,2],LSP=predmodelo4[,3]); Cobmodelo4

#ARIMA(1,1,1)
modelo5=Arima(lny,order=c(1,1,1),method="ML")
k5=2
df5=n-k5
coeftest(modelo5,df=df5)
ythat5=exp(modelo5$fitted)*exp(modelo5$sigma2/2)
plot(datos);lines(ythat5,col=2)
legend("topright",legend=c("Real","Ajuste modelo5"),col=1:2,lty=1,lwd=2)

seudores5=yt-ythat5
aic5=exp(crit.inf.resid(seudores5,n.par=k5))
aic5
bic5=exp(crit.inf.resid(seudores5,n.par=k5,AIC="FALSE"))
bic5

layout(rbind(c(1,2),c(3,4)))
plot(residuals(modelo5),main=expression(paste("Residuos ARIMA(1,1,1) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo5$sigma2),0,2*sqrt(modelo5$sigma2)),col=2)
plot(as.numeric(modelo5$fitted),residuals(modelo5),main=expression(paste("Residuos ARIMA(1,1,1) para ",sep=" ",log(Y[t]))))
abline(h=c(-2*sqrt(modelo5$sigma2),0,2*sqrt(modelo5$sigma2)),col=2)
acf(as.numeric(residuals(modelo5)),lag.max=36,ci.type="ma",ci.col="red",main=expression(paste("ACF residuos ARIMA(1,1,1) para",sep=" ",log(Y[t]))))
pacf(as.numeric(residuals(modelo5)),lag.max=36,ci.col="red",main=expression(paste("PACF residuos ARIMA(1,1,1) para",sep=" ",log(Y[t]))))
shapiro.test(residuals(modelo5))

BP.LB.test(residuals(modelo5),maxlag=36,type="Ljung")
qqnorm(residuals(modelo5));qqline(residuals(modelo5))
legend("topleft",legend=c("modelo5","VP-Shapiro=0.0007603"))
#predicciones 
predmodelo5=ts(exp(as.data.frame(forecast(modelo5,h=19,level=95)))*exp(modelo5$sigma2/2),freq=12,start=c(1995,1))
predmodelo5
accuracy(predmodelo5[,1],ytf)

Amplmodelo5=amplitud(LIP=predmodelo5[,2],LSP=predmodelo5[,3]);Amplmodelo5
Cobmodelo5=cobertura(real=ytf,LIP=predmodelo5[,2],LSP=predmodelo5[,3]); Cobmodelo5

#Comparaciones
plot(datos);lines(ythat1,col=2)
legend("topright",legend=c("Real","Ajuste modelo1"),col=1:2,lty=1,lwd=2)
plot(datos);lines(ythat2,col=2)
legend("topright",legend=c("Real","Ajuste modelo2"),col=1:2,lty=1,lwd=2)
plot(datos);lines(ythat3,col=2)
legend("topright",legend=c("Real","Ajuste modelo3"),col=1:2,lty=1,lwd=2)
plot(datos);lines(ythat4,col=2)
legend("topright",legend=c("Real","Ajuste modelo4"),col=1:2,lty=1,lwd=2)
plot(datos);lines(ythat5,col=2)
legend("topright",legend=c("Real","Ajuste modelo5"),col=1:2,lty=1,lwd=2)


Tablacriterios=data.frame(p=c(1,1,5,5,2),AIC=c(aic1,aic2,aic3,aic4,aic5),BIC=c(bic1,bic2,bic3,bic4,bic5),row.names=c("Modelo1","Modelo2","Modelo3","Modelo4","Modelo5"))
Tablacriterios

#Gráfico Normalidad sólo para modelos 2, 3, 4 Y 5
layout(rbind(c(1,2),c(3,4)))
qqnorm(residuals(modelo2));qqline(residuals(modelo2))
legend("topleft",legend=c("Modelo2","VP-Shapiro=0.0007589"))
qqnorm(residuals(modelo3));qqline(residuals(modelo3))
legend("topleft",legend=c("Modelo3","VP-Shapiro=0.001308"))
qqnorm(residuals(modelo4));qqline(residuals(modelo4))
legend("topleft",legend=c("modelo4","VP-Shapiro=0.000936"))
qqnorm(residuals(modelo5));qqline(residuals(modelo5))
legend("topleft",legend=c("modelo5","VP-Shapiro=0.0007603"))


Amplitudes=rbind(Amplmodelo1,Amplmodelo2,Amplmodelo3,Amplmodelo4,Amplmodelo5)
Coberturas=rbind(Cobmodelo1,Cobmodelo2,Cobmodelo3,Cobmodelo4,Cobmodelo5)*100

precispuntual=rbind(accuracy(predmodelo1[,1],ytf)[c(2,3,5)],accuracy(predmodelo2[,1],ytf)[c(2,3,5)],accuracy(predmodelo3[,1],ytf)[c(2,3,5)],accuracy(predmodelo4[,1],ytf)[c(2,3,5)],accuracy(predmodelo5[,1],ytf)[c(2,3,5)])
colnames(precispuntual)=c("RMSE","MAE","MAPE")
Tablamedidaspronost=data.frame(precispuntual,Amplitudes,Coberturas,row.names=c("modelo1","modelo2","modelo3","modelo4","modelo5"))
round(Tablamedidaspronost,digits=2)

plot(ytf,type="b",pch=19,col="brown",lwd=2)
lines(predmodelo1[,1],pch=1,type="b",col=1,lwd=2)
lines(predmodelo2[,1],pch=2,type="b",col=2,lwd=2)
lines(predmodelo3[,1],pch=3,type="b",col=3,lwd=2)
lines(predmodelo4[,1],pch=4,type="b",col=4,lwd=2)
lines(predmodelo5[,1],pch=5,type="b",col=5,lwd=2)

legend("topleft",legend=c("Real","Modelo1","Modelo2","Modelo3","Modelo4","Modelo5"),pch=c(19,1:5),col=c("brown",1:5),lwd=2)







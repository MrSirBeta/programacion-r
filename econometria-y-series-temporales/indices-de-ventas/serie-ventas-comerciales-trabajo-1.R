
#LEER DATOS
Datos22=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",9),"numeric",rep("NULL",2)))
Datos22=ts(Datos22,freq=12,start=c(2003,1))
class(Datos22)
plot(Datos22)

#Comparasión modelo con el modelo logn
win.graph()
layout(rbind(c(1,1,2,2)))
plot(Datos22,main="Datos22")
plot(log(Datos22),main="Logarito natural Datos22")


#Descompocisiones
win.graph()
plot(decompose(Datos22,type="multiplicative"))
plot(decompose(Datos22,type="additive"))

#comparacíon de Et
win.graph()
layout(rbind(c(1,1,2,2)))
plot(decompose(Datos22,type="additive")$random)
plot(decompose(Datos22,type="multiplicative")$random)

#Tendencia multiplicativa
win.graph()
Tt.log=decompose(log(Datos22))$trend
plot(Tt.log,ylim=c(min(log(Datos22)),max(log(Datos22))))

#boxplot
win.graph()
boxplot((log(Datos22))~cycle(log(Datos22)),names=month.abb)

#PERIODOGRAMA 
#eliminar tendencia aplicando al primera diferencia 
x=diff(log(Datos22))
win.graph(width=10,height=5)
layout(cbind(c(1,1),c(2,2)))
plot (log(Datos22))
plot (x)
#
library(TSA)
periodogram(x,lwd=3)
abline(h=0)
abline(v=c((1:6)/12),col=2,lty=2)

#cargandolas librerias y definiendo las funciones---------------------------------------------------------
library(forecast);library(TSA);library(fANCOVA) 
crit.inf.resid=function(residuales,n.par,AIC="TRUE"){ #función usuario crit.inf.resid() para calcular C*n(p)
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

#Creando función usuario factoresdeltai() para extraer correctamente los factores deltai estimados
factoresdeltai=function(descom,s,estacionini){
if(estacionini==1){
deltasi=descom$figure
}
if(estacionini!=1){
j=estacionini;deltasi=c(descom$figure[(s-j+2):s],descom$figure[1:(s-j+1)])
}
deltasi
} 



#Nombrar Parametros 
m=12 #Número de períodos a pronosticar dentro de la muestra
n=length(Datos22)-m #tamaño de la muestra para el ajuste
t=1:n #índice de tiempo en los períodos de ajuste

#SERIE Y SU LOGARITMO NATURAL DEFINIDOS PARA t=1 a n
yt2=ts(Datos22[t],frequency=12,start=c(2003,1)) #serie con las primeras n observaciones
lnyt2=log(yt2)

#definir variable categórica identificando los meses de enero a diciembre
library(TSA)
mes=relevel(season(yt2),ref="December") #crea directamente a las Iit
#---------
#DEFINIENDO VARIABLES PARA LOS PRONÓSTICOS POR REGRESIÓN Y VALORES DE LA SERIE EN LA VALIDACIÓN CRUZADA
tnuevo=c((n+1):(n+m))#definiendo valor de t para las m observaciones a pronosticar

mes.nuevo=relevel(season(Datos22),ref="December")[tnuevo]  #valores factor estacional en los pronósticos

#valores de las variables Iit en los pronósticos
#mesnuevo=seasonal(yt2,h=m)---  
ytf=ts(Datos22[tnuevo],frequency=12,start=c(2017,7))#Tomando de la serie los últimos m valores reales que son pronosticados 



#Modelo 1 logcubico estacional con variables indicadoras
modelo1=lm(lnyt2~t+I(t^2)+I(t^3)+mes)
summary(modelo1)
#Serie de tiempo de valores ajustados en escala original. Se usa factor de corrección lognormal.
ythat1=ts(exp(fitted(modelo1))*exp(summary(modelo1)$sigma^2/2),frequency=12,start=c(2003,1)) 

#Calculando AIC y BIC usando 
resmod1.orig=yt2-ythat1 #seudo-residuos en la escala original. Usados sólo para calcular AIC y BIC
aic1=exp(crit.inf.resid(resmod1.orig,n.par=7))
aic1
bic1=exp(crit.inf.resid(resmod1.orig,n.par=7,AIC="FALSE"))
bic1 

#GRÁFICOS DE RESIDUALES EN ESCALA DE AJUSTE (escala log)
win.graph()
plot.ts(residuals(modelo1),main="Residuos vs. t en escala Log\nModelo Log cúbico estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo1)$sigma,2*summary(modelo1)$sigma),col=2)
win.graph()
plot(fitted(modelo1),residuals(modelo1),main="Residuos vs. ajustados en escala Log\nModelo Log cúbico
estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo1)$sigma,2*summary(modelo1)$sigma),col=2)

#PRONOSTICANDO PERÍODOS t=175 a 186 EN ESCALA ORIGINAL
predicciones1=exp(predict(modelo1,data.frame(t=tnuevo,mes=mes.nuevo),interval="prediction"))*exp(summary(modelo1)$sigma^2/2)
predicciones1=ts(predicciones1,frequency=12,start=c(2017,7)) #Objeto con las series de los pronósticos y los I.P
predicciones1 

#serie de tiempo de los pronósticos puntuales
ytpron1=ts(predicciones1[,1],frequency=12,start=c(2017,7)) #los pronósticos comienzan desde 2017-july
accuracy(ytpron1,ytf) #Calculando exactitud de los pronósticos puntuales

#Evaluado precisión pronósticos por I.P
cobertura(real=ytf,LIP=predicciones1[,2],LSP=predicciones1[,3])
amplitud(LIP=predicciones1[,2],LSP=predicciones1[,3])

#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo Log cúbico estacional")
lines(ythat1,col=2)
lines(ytpron1,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1) 



#Modelo  log-polinomial de grado 4 estacional con variables indicadoras
modelo2=lm(lnyt2~t+I(t^2)+I(t^3)+I(t^4)+mes)
summary(modelo2)
#Serie de tiempo de valores ajustados en escala original. Se usa factor de corrección lognormal.
ythat2=ts(exp(fitted(modelo2))*exp(summary(modelo2)$sigma^2/2),frequency=12,start=c(2003,1)) 

#Calculando AIC y BIC usando 
resmod2.orig=yt2-ythat2 #seudo-residuos en la escala original. Usados sólo para calcular AIC y BIC
aic2=exp(crit.inf.resid(resmod2.orig,n.par=7))
aic2
bic2=exp(crit.inf.resid(resmod2.orig,n.par=7,AIC="FALSE"))
bic2 

#GRÁFICOS DE RESIDUALES EN ESCALA DE AJUSTE (escala log)
win.graph()
plot.ts(residuals(modelo2),main="Residuos vs. t en escala Log\nModelo Log-polinomial de grado 4 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo2)$sigma,2*summary(modelo2)$sigma),col=2)
win.graph()
plot(fitted(modelo2),residuals(modelo2),main="Residuos vs. ajustados en escala Log\nModelo Log-polinomial de grado 4
estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo2)$sigma,2*summary(modelo2)$sigma),col=2)

#PRONOSTICANDO PERÍODOS t=175 a 186 EN ESCALA ORIGINAL
predicciones2=exp(predict(modelo2,data.frame(t=tnuevo,mes=mes.nuevo),interval="prediction"))*exp(summary(modelo2)$sigma^2/2)
predicciones2=ts(predicciones2,frequency=12,start=c(2017,7)) #Objeto con las series de los pronósticos y los I.P
predicciones2 

#serie de tiempo de los pronósticos puntuales
ytpron2=ts(predicciones2[,1],frequency=12,start=c(2017,7)) #los pronósticos comienzan desde 2017-july
accuracy(ytpron2,ytf) #Calculando exactitud de los pronósticos puntuales

#Evaluado precisión pronósticos por I.P
cobertura(real=ytf,LIP=predicciones2[,2],LSP=predicciones2[,3])
amplitud(LIP=predicciones2[,2],LSP=predicciones2[,3])

#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo Log-polinomial de grado 4 estacional")
lines(ythat2,col=2)
lines(ytpron2,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1) 





#Modelo  Log-polinomial de grado 5 estacional con variables indicadoras
modelo3=lm(lnyt2~t+I(t^2)+I(t^3)+I(t^4)+I(t^5)+mes)
summary(modelo3)
#Serie de tiempo de valores ajustados en escala original. Se usa factor de corrección lognormal.
ythat3=ts(exp(fitted(modelo3))*exp(summary(modelo3)$sigma^2/2),frequency=12,start=c(2003,1)) 

#Calculando AIC y BIC usando 
resmod3.orig=yt2-ythat3 #seudo-residuos en la escala original. Usados sólo para calcular AIC y BIC
aic3=exp(crit.inf.resid(resmod3.orig,n.par=7))
aic3
bic3=exp(crit.inf.resid(resmod3.orig,n.par=7,AIC="FALSE"))
bic3 

#GRÁFICOS DE RESIDUALES EN ESCALA DE AJUSTE (escala log)
win.graph()
plot.ts(residuals(modelo3),main="Residuos vs. t en escala Log\nModelo Log-polinomial de grado 5 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo3)$sigma,2*summary(modelo3)$sigma),col=2)
win.graph()
plot(fitted(modelo3),residuals(modelo3),main="Residuos vs. ajustados en escala Log\nModelo Log-polinomial de grado 5
estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo3)$sigma,2*summary(modelo3)$sigma),col=2)

#PRONOSTICANDO PERÍODOS t=175 a 186 EN ESCALA ORIGINAL
predicciones3=exp(predict(modelo3,data.frame(t=tnuevo,mes=mes.nuevo),interval="prediction"))*exp(summary(modelo3)$sigma^2/2)
predicciones3=ts(predicciones3,frequency=12,start=c(2017,7)) #Objeto con las series de los pronósticos y los I.P
predicciones3 

#serie de tiempo de los pronósticos puntuales
ytpron3=ts(predicciones3[,1],frequency=12,start=c(2017,7)) #los pronósticos comienzan desde 2017-july
accuracy(ytpron3,ytf) #Calculando exactitud de los pronósticos puntuales

#Evaluado precisión pronósticos por I.P
cobertura(real=ytf,LIP=predicciones3[,2],LSP=predicciones3[,3])
amplitud(LIP=predicciones3[,2],LSP=predicciones3[,3])

#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo Log-polinomial de grado 5 estacional")
lines(ythat3,col=2)
lines(ytpron3,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1) 



#Modelo  Log-polinomial de grado 6 estacional con variables indicadoras
modelo4=lm(lnyt2~t+I(t^2)+I(t^3)+I(t^4)+I(t^5)+I(t^6)+mes)
summary(modelo4)
#Serie de tiempo de valores ajustados en escala original. Se usa factor de corrección lognormal.
ythat4=ts(exp(fitted(modelo4))*exp(summary(modelo4)$sigma^2/2),frequency=12,start=c(2003,1)) 

#Calculando AIC y BIC usando 
resmod4.orig=yt2-ythat4 #seudo-residuos en la escala original. Usados sólo para calcular AIC y BIC
aic4=exp(crit.inf.resid(resmod4.orig,n.par=7))
aic4
bic4=exp(crit.inf.resid(resmod4.orig,n.par=7,AIC="FALSE"))
bic4 

#GRÁFICOS DE RESIDUALES EN ESCALA DE AJUSTE (escala log)
win.graph()
plot.ts(residuals(modelo4),main="Residuos vs. t en escala Log\nModelo Log-polinomial de grado 6 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo4)$sigma,2*summary(modelo4)$sigma),col=2)
win.graph()
plot(fitted(modelo4),residuals(modelo4),main="Residuos vs. ajustados en escala Log\nModelo Log-polinomial de grado 6
estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(modelo4)$sigma,2*summary(modelo4)$sigma),col=2)

#PRONOSTICANDO PERÍODOS t=175 a 186 EN ESCALA ORIGINAL
predicciones4=exp(predict(modelo4,data.frame(t=tnuevo,mes=mes.nuevo),interval="prediction"))*exp(summary(modelo4)$sigma^2/2)
predicciones4=ts(predicciones4,frequency=12,start=c(2017,7)) #Objeto con las series de los pronósticos y los I.P
predicciones4 

#serie de tiempo de los pronósticos puntuales
ytpron4=ts(predicciones4[,1],frequency=12,start=c(2017,7)) #los pronósticos comienzan desde 2017-july
accuracy(ytpron4,ytf) #Calculando exactitud de los pronósticos puntuales

#Evaluado precisión pronósticos por I.P
cobertura(real=ytf,LIP=predicciones4[,2],LSP=predicciones4[,3])
amplitud(LIP=predicciones4[,2],LSP=predicciones4[,3])

#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo Log-polinomial de grado 6 estacional")
lines(ythat4,col=2)
lines(ytpron4,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1) 




#series exponenciales 
ms=seasonaldummy(yt2) #seasonaldummy()crea directamente a las Iit y se usan en el ajuste de modelos Exp 

I1=ms[,1]
I2=ms[,2]
I3=ms[,3]
I4=ms[,4]
I5=ms[,5]
I6=ms[,6]
I7=ms[,7]
I8=ms[,8]
I9=ms[,9]
I10=ms[,10]
I11=ms[,11]

msnuevo=seasonaldummy(yt2,h=m)#matriz con las 11 indicadoras para los tiempos de pronostico

I1n=msnuevo[,1]
I2n=msnuevo[,2]
I3n=msnuevo[,3]
I4n=msnuevo[,4]
I5n=msnuevo[,5]
I6n=msnuevo[,6]
I7n=msnuevo[,7]
I8n=msnuevo[,8]
I9n=msnuevo[,9]
I10n=msnuevo[,10]
I11n=msnuevo[,11]


#Modelo exponencial-cubico estacional con variables indicadoras

#ESTE MODELO USA COMO VALORES INICIALES EN LA FUNCIÓN nls() LOS PARÁMETROS ESTIMADOS DEL MODELO 1 log,
#SON SIETE EN TOTAL CON Beta 0
coef1=coef(modelo1) #extrae coeficientes estimados del modelo1
mod1=nls(yt2~exp(b0+b1*t+b2*I(t^2)+b3*I(t^3)+d1*I1+d2*I2+d3*I3+d4*I4+d5*I5+d6*I6+d7*I7+d8*I8+d9*I9+d10*I10+d11*I11),
start=list(b0=coef1[[1]],b1=coef1[[2]],b2=coef1[[3]],b3=coef1[[4]],d1=coef1[[5]],d2=coef1[[6]],d3=coef1[[7]],d4=coef1[[8]],d5=coef1[[9]],d6=coef1[[10]],d7=coef1[[11]],d8=coef1[[12]],d9=coef1[[13]],d10=coef1[[14]],d11=coef1[[15]]))
summary(mod1) 

#Serie de tiempo de valores ajustados
ythat.1=ts(fitted(mod1),frequency=12,start=c(2003,1))

#Calculando AIC y BIC 
aic.1=exp(crit.inf.resid(residuals(mod1),n.par=7))
aic.1
bic.1=exp(crit.inf.resid(residuals(mod1),n.par=7,AIC="FALSE"))
bic.1 

#GRÁFICOS DE RESIDUALES DE AJUSTE CON LÍMITES 2 sigma
win.graph()
plot.ts(residuals(mod1),main="Residuos vs. t\nModelo exponencial cúbico estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod1)$sigma,2*summary(mod1)$sigma),col=2)
win.graph()
plot(fitted(mod1),residuals(mod1),main="Residuos vs. ajustados\nModelo exponencial cúbico estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod1)$sigma,2*summary(mod1)$sigma),col=2) 

predicciones.1=predict(mod1,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,
I10=I10n,I11=I11n),interval="prediction")
predicciones.1 

#Convirtiendo en serie de tiempo las predicciones
ytpron.1=ts(predicciones.1,frequency=12,start=c(2017,7))
ytpron.1
accuracy(ytpron.1,ytf) #Calculando exactitud de los pronósticos puntuales
#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo exponencial cúbico estacional")
lines(ythat.1,col=2)
lines(ytpron.1,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)





#Modelo exponencial-polinomial de grado 4 estacional con variables indicadoras

#ESTE MODELO USA COMO VALORES INICIALES EN LA FUNCIÓN nls() LOS PARÁMETROS ESTIMADOS DEL MODELO 1 log,
#SON SIETE EN TOTAL CON Beta 0
coef2=coef(modelo2) #extrae coeficientes estimados del modelo2
mod2=nls(yt2~exp(bt0+bt1*t+bt2*I(t^2)+bt3*I(t^3)+bt4*I(t^4)+dt1*I1+dt2*I2+dt3*I3+dt4*I4+dt5*I5+dt6*I6+dt7*I7+dt8*I8+dt9*I9+dt10*I10+dt11*I11),
start=list(bt0=coef2[[1]],bt1=coef2[[2]],bt2=coef2[[3]],bt3=coef2[[4]],bt4=coef2[[5]],dt1=coef2[[6]],dt2=coef2[[7]],dt3=coef2[[8]],dt4=coef2[[9]],dt5=coef2[[10]],dt6=coef2[[11]],dt7=coef2[[12]],dt8=coef2[[13]],dt9=coef2[[14]],dt10=coef2[[15]],dt11=coef2[[16]]))
summary(mod2) 

#Serie de tiempo de valores ajustados
ythat.2=ts(fitted(mod2),frequency=12,start=c(2003,1))

#Calculando AIC y BIC 
aic.2=exp(crit.inf.resid(residuals(mod2),n.par=7))
aic.2
bic.2=exp(crit.inf.resid(residuals(mod2),n.par=7,AIC="FALSE"))
bic.2 

#GRÁFICOS DE RESIDUALES DE AJUSTE CON LÍMITES 2 sigma
win.graph()
plot.ts(residuals(mod2),main="Residuos vs. t\nModelo exponencial-polinomial de grado 4 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod2)$sigma,2*summary(mod2)$sigma),col=2)
win.graph()
plot(fitted(mod2),residuals(mod2),main="Residuos vs. ajustados\nModelo exponencial-polinomial de grado 4 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod2)$sigma,2*summary(mod2)$sigma),col=2) 

predicciones.2=predict(mod2,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,
I10=I10n,I11=I11n),interval="prediction")
predicciones.2 

#Convirtiendo en serie de tiempo las predicciones
ytpron.2=ts(predicciones.2,frequency=12,start=c(2017,7))
ytpron.2
accuracy(ytpron.2,ytf) #Calculando exactitud de los pronósticos puntuales
#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo exponencial-polinomial de grado 4 estacional")
lines(ythat.2,col=2)
lines(ytpron.2,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)







#Modelo exponencial-polinomial de grado 5 estacional con variables indicadoras

#ESTE MODELO USA COMO VALORES INICIALES EN LA FUNCIÓN nls() LOS PARÁMETROS ESTIMADOS DEL MODELO 1 log,
#SON SIETE EN TOTAL CON Beta 0
coef3=coef(modelo3) #extrae coeficientes estimados del modelo3
mod3=nls(yt2~exp(bta0+bta1*t+bta2*I(t^2)+bta3*I(t^3)+bta4*I(t^4)+bta5*I(t^5)+dta1*I1+dta2*I2+dta3*I3+dta4*I4+dta5*I5+dta6*I6+dta7*I7+dta8*I8+dta9*I9+dta10*I10+dta11*I11),
start=list(bta0=coef3[[1]],bta1=coef3[[2]],bta2=coef3[[3]],bta3=coef3[[4]],bta4=coef3[[5]],bta5=coef3[[6]],dta1=coef3[[7]],dta2=coef3[[8]],dta3=coef3[[9]],dta4=coef3[[10]],dta5=coef3[[11]],dta6=coef3[[12]],dta7=coef3[[13]],dta8=coef3[[14]],dta9=coef3[[15]],dta10=coef3[[16]],dta11=coef3[[17]]))
summary(mod3) 

#Serie de tiempo de valores ajustados
ythat.3=ts(fitted(mod3),frequency=12,start=c(2003,1))

#Calculando AIC y BIC 
aic.3=exp(crit.inf.resid(residuals(mod3),n.par=7))
aic.3
bic.3=exp(crit.inf.resid(residuals(mod3),n.par=7,AIC="FALSE"))
bic.3 

#GRÁFICOS DE RESIDUALES DE AJUSTE CON LÍMITES 2 sigma
win.graph()
plot.ts(residuals(mod3),main="Residuos vs. t\nModelo exponencial-polinomial de grado 5 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod3)$sigma,2*summary(mod3)$sigma),col=2)
win.graph()
plot(fitted(mod3),residuals(mod3),main="Residuos vs. ajustados\nModelo exponencial-polinomial de grado 5 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod3)$sigma,2*summary(mod3)$sigma),col=2) 

predicciones.3=predict(mod3,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,
I10=I10n,I11=I11n),interval="prediction")
predicciones.3 

#Convirtiendo en serie de tiempo las predicciones
ytpron.3=ts(predicciones.3,frequency=12,start=c(2017,7))
ytpron.3
accuracy(ytpron.3,ytf) #Calculando exactitud de los pronósticos puntuales
#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo exponencial-polinomial de grado 5 estacional")
lines(ythat.3,col=2)
lines(ytpron.3,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)





#Modelo exponencial-polinomial de grado 6 estacional con variables indicadoras

#ESTE MODELO USA COMO VALORES INICIALES EN LA FUNCIÓN nls() LOS PARÁMETROS ESTIMADOS DEL MODELO 1 log,
#SON SIETE EN TOTAL CON Beta 0
coef4=coef(modelo4) #extrae coeficientes estimados del modelo4
mod4=nls(yt2~exp(beta0+beta1*t+beta2*I(t^2)+beta3*I(t^3)+beta4*I(t^4)+beta5*I(t^5)+beta6*I(t^6)+delta1*I1+delta2*I2+delta3*I3+delta4*I4+delta5*I5+delta6*I6+delta7*I7+delta8*I8+delta9*I9+delta10*I10+delta11*I11),
start=list(beta0=coef4[[1]],beta1=coef4[[2]],beta2=coef4[[3]],beta3=coef4[[4]],beta4=coef4[[5]],beta5=coef4[[6]],beta6=coef4[[7]],delta1=coef4[[8]],delta2=coef4[[9]],delta3=coef4[[10]],delta4=coef4[[11]],delta5=coef4[[12]],delta6=coef4[[13]],delta7=coef4[[14]],delta8=coef4[[15]],delta9=coef4[[16]],delta10=coef4[[17]],delta11=coef4[[18]]))
summary(mod4) 

#Serie de tiempo de valores ajustados
ythat.4=ts(fitted(mod4),frequency=12,start=c(2003,1))

#Calculando AIC y BIC 
aic.4=exp(crit.inf.resid(residuals(mod4),n.par=7))
aic.4
bic.4=exp(crit.inf.resid(residuals(mod4),n.par=7,AIC="FALSE"))
bic.4 

#GRÁFICOS DE RESIDUALES DE AJUSTE CON LÍMITES 2 sigma
win.graph()
plot.ts(residuals(mod4),main="Residuos vs. t\nModelo exponencial-polinomial de grado 6 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod4)$sigma,2*summary(mod4)$sigma),col=2)
win.graph()
plot(fitted(mod4),residuals(mod4),main="Residuos vs. ajustados\nModelo exponencial-polinomial de grado 6 estacional")
abline(h=0,col=2)
abline(h=c(-2*summary(mod4)$sigma,2*summary(mod4)$sigma),col=2) 

predicciones.4=predict(mod4,newdata=data.frame(t=tnuevo,I1=I1n,I2=I2n,I3=I3n,I4=I4n,I5=I5n,I6=I6n,I7=I7n,I8=I8n,I9=I9n,
I10=I10n,I11=I11n),interval="prediction")
predicciones.4 

#Convirtiendo en serie de tiempo las predicciones
ytpron.4=ts(predicciones.4,frequency=12,start=c(2017,7))
ytpron.4
accuracy(ytpron.4,ytf) #Calculando exactitud de los pronósticos puntuales
#GRAFICANDO LA SERIE, SUS AJUSTES Y PRONÓSTICOS
win.graph()
plot(Datos22,main="Serie real, ajustes y pronósticos\nModelo exponencial-polinomial de grado 6 estacional")
lines(ythat.4,col=2)
lines(ytpron.4,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)





#Ajustes locales

#Loess usando criterio GCV
#Descomposición multiplicativa de los primeros n datos
descom=decompose(yt2,type="multiplicative")
St=descom$seasonal #Componente estacional estimada según el filtro
win.graph()
plot(St, main="Componente estacional estimada\ncon el filtro de descomposición multiplicativa")
#Extrayendo las estimaciones de los factores estacionales
#calculados con el filtro de la descomposición
deltas_i=factoresdeltai(descom=descom,s=12,estacionini=1) #valor estimado de los s=12 factores estacionales
data.frame(deltas_i)
#Cálculo de los pronósticos de la componente estacional
i=c(7,8,9,10,11,12,1,2,3,4,5,6) #identificando No. de la estación para los m=12 períodos de los pronósticos (jul-17 a jun-18)
Stnuevo=Stnuevo=deltas_i[i] #Pronóstico de St asignando los deltai a los períodos a pronosticar
Stnuevo=ts(Stnuevo,frequency=12,start=c(2017,7)) #convirtiendo en serie de tiempo al pronóstico de St 

yt2.adj=yt2/St # obtencióm de la serie ajustada estacionalmente Yt adj





#loess lineal óptimo usando criterio GCV  en la definición del parámetro de suavizamiento
ajusteLoess=loess.as(t,yt2.adj,degree=1,criterion="gcv",family="gaussian",plot=F)
summary(ajusteLoess)
Tt=ts(fitted(ajusteLoess),frequency=12,start=c(2003,1)) #Tendencia ajustada LOESS lineal GCV
alfa.optim=ajusteLoess$pars$span #guardando el valor óptimo del parámetro alfa con loess lineal GCV
alfa.optim
win.graph()
plot(yt2.adj,main="Serie desestacionalizada y su ajuste LOESS lineal óptimo\ncriterio GCV")
lines(Tt,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS lineal"),col=c(1,2),lty=1)

#Pronósticos de la tendencia por loess lineal óptimo GCV
Ttnuevo=predict(loess(yt2.adj~t,span=alfa.optim,degree=1,control=loess.control(surface="direct")),data.frame(t=tnuevo))
Ttnuevo=ts(Ttnuevo,freq=12,start=c(2017,7))#convirtiendo en serie de tiempo al pronóstico de Tt, loess lineal GCV
Ttnuevo 

# Creando ythat
#Ajuste final de la serie según modelo multiplicativo
ythat.5=Tt*St

#Pronóstico de la serie según modelo multiplicativo
#Combinación de la descomposición y loess lineal GCV
ytpron.5=Ttnuevo*Stnuevo
ytpron.5
tablapron=cbind(Pron_Tt=Ttnuevo,Pron_St=Stnuevo,Pron_serie=ytpron.5) #Tabla con los pronósticos por componente y de la serie GCV
tablapron
#Calculando medidas de precisión de pronósticos combinación descomposición & loess lineal GCV
accuracy(ytpron.5,ytf) 

#Graficando la serie, su ajuste y su pronostico
win.graph()
plot(Datos22,main="Serie real y su ajuste\npor descomposición & LOESS lineal GCV")
lines(ythat.5,col=2)
lines(ytpron.5,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)

#Residuales de ajuste (objeto et) y medidas de bondad de ajuste:

et=yt2-ythat.5 #residuales de ajuste del modelo LOESS Lineal GCV
df=n-(round(ajusteLoess$enp)+m-1) #Grados de libertad aproximados del ajuste total
MSE=sum(et^2)/df #MSE aproximado del ajuste total
MSE
#Gráficos de los residuales del modelo LOESS Lineal GCV 
win.graph()
plot(et,ylim=c(min(-2*sqrt(MSE),et),max(2*sqrt(MSE),et)),main="Residuos vs. t\nAjuste por descomposición & LOESS
lineal GCV")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE),2*sqrt(MSE)),col=2)
win.graph()
plot(as.numeric(ythat.5),et,ylim=c(min(-2*sqrt(MSE),et),max(2*sqrt(MSE),et)),main="Residuos vs. ajustados\nAjuste
por descomposición & LOESS lineal GCV")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE),2*sqrt(MSE)),col=2)
#Cálculo AIC y BIC aproximados 
p1=round(ajusteLoess$enp)+m-1 #número aproximado de parámetros en ajuste descompos. & loess lineal GCV
AIC1=exp(crit.inf.resid(residuales=et,n.par=p1));AIC1
BIC1=exp(crit.inf.resid(residuales=et,n.par=p1,AIC="FALSE")); BIC1



#loess cuadrático óptimo usando criterio GCV en la definición del parámetro de suavizamiento.
ajusteLoess2=loess.as(t,yt2.adj,degree=2,criterion="gcv",family="gaussian",plot=F)
summary(ajusteLoess2)
Tt2=ts(fitted(ajusteLoess2),frequency=12,start=c(2003,1)) #Tendencia ajustada LOESS cuadrático GCV
alfa.optim2=ajusteLoess2$pars$span #guardando el valor óptimo del parámetro alfa
alfa.optim2
win.graph()
plot(yt2.adj,main="Serie desestacionalizada y su ajuste LOESS cuadrático óptimo\ncriterio GCV")
lines(Tt2,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS cuadrático"),col=c(1,2),lty=1)

#Pronósticos de tendencia por loess cuadrático óptimo
Ttnuevo2=predict(loess(yt2.adj~t,span=alfa.optim2,degree=2,control=loess.control(surface="direct")),data.frame(t=tnuevo))
Ttnuevo2=ts(Ttnuevo2,freq=12,start=c(2017,7))#convirtiendo en serie de tiempo al pronóstico de Tt, loess cuadrático GCV
Ttnuevo2  

#Ajuste final de la serie según modelo multiplicativo
ythat.6=Tt2*St 

#Pronóstico de la serie según modelo multiplicativo
ytpron.6=Ttnuevo2*Stnuevo
ytpron.6
tablapron2=cbind(Pron_Tt=Ttnuevo2,Pron_St=Stnuevo,Pron_serie=ytpron.6) #Tabla con los pronósticos por componente y de la serie LOESS cuadrático GCV
tablapron2
#Calculando medidas de precisión de pronósticos combinación descomposición & LOESS cuadrático GCV
accuracy(ytpron.6,ytf) 

#Graficando la serie y sus ajustes
win.graph()
plot(Datos22,main="Serie real y su ajuste\npor descomposición & LOESS cuadrático GCV")
lines(ythat.6,col=2)
lines(ytpron.6,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)

et2=yt2-ythat.6 #residuales de ajuste del modelo LOESS Cuadratico con GCV
df2=n-(round(ajusteLoess2$enp)+m-1) #Grados de libertad aproximados del ajuste total
MSE2=sum(et2^2)/df2 #MSE aproximado del ajuste total; MSE2

#Gráficos de residuales del modelo  LOESS Cuadratico con GCV
win.graph()
plot(et2,ylim=c(min(-2*sqrt(MSE2),et2),max(2*sqrt(MSE2),et2)),main="Residuos vs. t\nAjuste por descomposición & LOESS cuadrático GCV")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE2),2*sqrt(MSE2)),col=2)
win.graph()
plot(as.numeric(ythat.6),et2,ylim=c(min(-2*sqrt(MSE2),et2),max(2*sqrt(MSE2),et2)),main="Residuos vs. ajustados\nAjuste por descomposición & LOESS cuadrático GCV")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE2),2*sqrt(MSE2)),col=2)

#Cálculo AIC y BIC aproximados
p2=round(ajusteLoess2$enp)+m-1 #número aproximado de parámetros en ajuste descompos. & loess cuadrático GCV
AIC2=exp(crit.inf.resid(residuales=et2,n.par=p2)); AIC2
BIC2=exp(crit.inf.resid(residuales=et2,n.par=p2,AIC="FALSE")); BIC2 








#MODELOS LOCALES AICc 
#loess lineal óptimo usando criterio aicc  en la definición del parámetro de suavizamiento
ajusteLoess3=loess.as(t,yt2.adj,degree=1,criterion="aicc",family="gaussian",plot=F)
summary(ajusteLoess3)
Tt3=ts(fitted(ajusteLoess3),frequency=12,start=c(2003,1)) #Tendencia ajustada LOESS lineal
alfa.optim3=ajusteLoess3$pars$span #guardando el valor óptimo del parámetro alfa con loess lineal
alfa.optim3
win.graph()
plot(yt2.adj,main="Serie desestacionalizada y su ajuste LOESS lineal óptimo\ncriterio AICc")
lines(Tt3,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS lineal"),col=c(1,2),lty=1)

#Pronósticos de la tendencia por loess lineal óptimo (AICc)
Ttnuevo3=predict(loess(yt2.adj~t,span=alfa.optim3,degree=1,control=loess.control(surface="direct")),data.frame(t=tnuevo))
Ttnuevo3=ts(Ttnuevo3,freq=12,start=c(2017,7))#convirtiendo en serie de tiempo al pronóstico de Tt, loess lineal
Ttnuevo3 

# Creando ythat
#Ajuste final de la serie según modelo multiplicativo
ythat.7=Tt3*St

#Pronóstico de la serie según modelo multiplicativo
#Combinación de la descomposición y loess lineal
ytpron.7=Ttnuevo3*Stnuevo
ytpron.7
tablapron3=cbind(Pron_Tt=Ttnuevo3,Pron_St=Stnuevo,Pron_serie=ytpron.7) #Tabla con los pronósticos por componente y de la serie
tablapron3

#Calculando medidas de precisión de pronósticos combinación descomposición & loess lineal (AICc)
accuracy(ytpron.7,ytf) 

#Graficando la serie, su ajuste y su pronostico
win.graph()
plot(Datos22,main="Serie real y su ajuste\npor descomposición & LOESS lineal AICc")
lines(ythat.7,col=2)
lines(ytpron.7,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)

#Residuales de ajuste (objeto et3) y medidas de bondad de ajuste:

et3=yt2-ythat.7 #residuales de ajuste del modelo
df3=n-(round(ajusteLoess3$enp)+m-1) #Grados de libertad aproximados del ajuste total
MSE3=sum(et3^2)/df3 #MSE aproximado del ajuste total ;MSE3
MSE3
#Gráficos de los residuales del modelo LOES Lineal AICc
win.graph()
plot(et3,ylim=c(min(-2*sqrt(MSE3),et3),max(2*sqrt(MSE3),et3)),main="Residuos vs. t\nAjuste por descomposición & LOESS
lineal AICc")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE3),2*sqrt(MSE3)),col=2)
win.graph()
plot(as.numeric(ythat.7),et3,ylim=c(min(-2*sqrt(MSE3),et3),max(2*sqrt(MSE3),et3)),main="Residuos vs. ajustados\nAjuste
por descomposición & LOESS lineal AICc")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE3),2*sqrt(MSE3)),col=2)
#Cálculo AIC y BIC aproximados 
p3=round(ajusteLoess3$enp)+m-1 #número aproximado de parámetros en ajuste descompos. & loess lineal
AIC3=exp(crit.inf.resid(residuales=et3,n.par=p3));AIC3
BIC3=exp(crit.inf.resid(residuales=et3,n.par=p3,AIC="FALSE")); BIC3



#loess cuadrático óptimo usando criterio AICc en la definición del parámetro de suavizamiento.
ajusteLoess4=loess.as(t,yt2.adj,degree=2,criterion="aicc",family="gaussian",plot=F)
summary(ajusteLoess4)
Tt4=ts(fitted(ajusteLoess4),frequency=12,start=c(2003,1)) #Tendencia ajustada LOESS cuadrático AICc
alfa.optim4=ajusteLoess4$pars$span #guardando el valor óptimo del parámetro alfa 4
alfa.optim4
win.graph()
plot(yt2.adj,main="Serie desestacionalizada y su ajuste LOESS cuadrático óptimo\ncriterio AICc")
lines(Tt4,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS cuadrático"),col=c(1,2),lty=1)

#Pronósticos de tendencia por loess cuadrático óptimo
Ttnuevo4=predict(loess(yt2.adj~t,span=alfa.optim4,degree=2,control=loess.control(surface="direct")),data.frame(t=tnuevo))
Ttnuevo4=ts(Ttnuevo4,freq=12,start=c(2017,7))#convirtiendo en serie de tiempo al pronóstico de Tt, loess cuadrático AICc
Ttnuevo4  

#Ajuste final de la serie según modelo multiplicativo
ythat.8=Tt4*St 

#Pronóstico de la serie según modelo multiplicativo
ytpron.8=Ttnuevo4*Stnuevo
ytpron.8
tablapron4=cbind(Pron_Tt=Ttnuevo4,Pron_St=Stnuevo,Pron_serie=ytpron.8) #Tabla con los pronósticos por componente y de la serie AICc
tablapron4
#Calculando medidas de precisión de pronósticos combinación descomposición & loess cuadrático AICc
accuracy(ytpron.8,ytf) 

#Graficando la serie y sus ajustes
win.graph()
plot(Datos22,main="Serie real y su ajuste\npor descomposición & LOESS cuadrático AICc")
lines(ythat.8,col=2)
lines(ytpron.8,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)

et4=yt2-ythat.8 #residuales de ajuste del modelo LOESS Cuadratico con AICc
df4=n-(round(ajusteLoess4$enp)+m-1) #Grados de libertad aproximados del ajuste total
MSE4=sum(et4^2)/df4 #MSE aproximado del ajuste total; MSE4

#Gráficos de residuales del modelo  LOESS Cuadratico con AICc
win.graph()
plot(et4,ylim=c(min(-2*sqrt(MSE4),et4),max(2*sqrt(MSE4),et4)),main="Residuos vs. t\nAjuste por descomposición & LOESS cuadrático AICc")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE4),2*sqrt(MSE4)),col=2)
win.graph()
plot(as.numeric(ythat.8),et4,ylim=c(min(-2*sqrt(MSE4),et4),max(2*sqrt(MSE4),et4)),main="Residuos vs. ajustados\nAjuste por descomposición & LOESS cuadrático AICc")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE4),2*sqrt(MSE4)),col=2)

#Cálculo AIC y BIC aproximados
p4=round(ajusteLoess4$enp)+m-1 #número aproximado de parámetros en ajuste descompos. & loess cuadrático AICc
AIC4=exp(crit.inf.resid(residuales=et4,n.par=p4)); AIC4
BIC4=exp(crit.inf.resid(residuales=et4,n.par=p4,AIC="FALSE")); BIC4 





#Suavizamiento Holt-Winters multiplicativo
suav=HoltWinters(yt2,seasonal="multiplicative") #Suavizamiento
suav
df5=n-2*m-((m-1)+2)
MSE5=suav$SSE/df5 #MSE aproximado del ajuste total del Suavizamiento
MSE5

#GRAFICOS DE RESIDUALES AJUSTE HOLT-WINTERS
win.graph()
plot(residuals(suav),ylim=c(min(-2*sqrt(MSE5),residuals(suav)),max(2*sqrt(MSE5),residuals(suav))),
main="Residuos vs. t\nAjuste por suavizamiento exponencial Holt-Winters")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE5),2*sqrt(MSE5)),col=2)
win.graph()
plot(as.numeric(fitted(suav)[,1]),residuals(suav),ylim=c(min(-2*sqrt(MSE5),residuals(suav)),max(2*sqrt(MSE5),residuals(suav))),
main="Residuos vs. ajustados\nAjuste por suavizamiento exponencial Holt-Winters")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE5),2*sqrt(MSE5)),col=2)

#Pronosticos e I.P del 95% del suavizamiento
pronos5=predict(suav, n.ahead=12,prediction=T,level=0.95)
pronos5

ytpron5=pronos5[,1] #solo los pron´osticos puntuales del suavizamiento
ytpron5
tablapron5=cbind(Pron_St=Stnuevo,Pron_serie=ytpron5) #Tabla con los pronósticos por componente y de la serie suavizamiento exponencial Holt-Winters
tablapron5

#Calculando medidas de precisión de pronósticos suavizamiento exponencial Holt-Winters
prec5=accuracy(ytpron5,ytf) #Holt-Winters 
prec5

#Grafico de la serie y su ajuste por suavizamiento  Holt-Winters
win.graph()
plot(Datos22,main="Serie real y ajustada\nAjuste por Suavizamiento Holt-Winters")
lines(fitted(suav)[,1],col=2)
lines(ytpron5,col=4)
legend("topleft",legend=c("Original","Ajustada","Pronósticos"),col=c(1,2,4),lty=1)

p5=(m-1)+2 #Aprox. del numero de parametros del suavizamiento HOLT-WINTERS
AIC5=exp(crit.inf.resid(residuales=residuals(suav),n.par=p5));AIC5
BIC5=exp(crit.inf.resid(residuales=residuals(suav),n.par=p5,AIC="FALSE"));BIC5

#Precision pronosticos por I.P en Holt- Winters
#el Lim. inferior de pron´ostico en el pronostico HoltWinters es la tercera columna de pronos5
#el Lim. superior de pron´ostico en el pronostico HoltWinters es la segunda columna de pronos5
amplitud(LIP=pronos5[,3],LSP=pronos5[,2])
cobertura(real=ytf,LIP=pronos5[,3],LSP=pronos5[,2])

win.graph()
plot(ytf,ylim=c(50,180),lty=1,col="black",type="b",pch=19,main="Valores reales y pronosticados\npara los últimos 12 datos de julio del 2017 a junio del 2018.",xaxt="n")
axis(1,at=time(ytf),labels=c("17-Jul","17-Ago","17-Sep","17-Oct","17-Nov","17-Dic","18-Ene","18-Feb","18-Mar","18-Abr","18-May","18-Jun")) #Reetiquetando valores en eje x con las
#fechas de los pronósticos
lines(ytpron1,lty=2,col="red",type="b",pch=2)
lines(ytpron.1,lty=3,col="blue",type="b",pch=4)
lines(ytpron.5,lty=4,col="green",type="b",pch=8)
lines(ytpron5,lty=5,col="purple",type="b",pch=13)

legend("topleft",legend=c("Real","Log-cúbico estacional","Exponencial cúbico estacional","Descomposición & Loess Lineal GCV","Holt-Winters"),lty=c(1:5),pch=c(19,2,4,8,13),col=c("black","red","blue","green","purple"))





#



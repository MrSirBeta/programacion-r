library(fANCOVA)
library(forecast)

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

#Creando función usuario crit.inf.resid() para calcular C_n^*(p)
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


#"EMCM Serie indices ventas reales total nacional segun grupo mercancias-jun2019.csv" columna 9: Productos farmacéuticos y medicinales
Datos21=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",8),"numeric",rep("NULL",10)))
Datos21=ts(Datos21,freq=12,start=c(2003,1))
plot(Datos21)
plot(log(Datos21),main="Log(Yt)")

s=12 #Longitud del periodo estacional

#Definiendo periodos para ajuste y pronóstico
m=12
n=length(Datos21)-m

#Valores del índice de tiempo y de la serie en los períodos de ajuste
t=1:n
yt=ts(Datos21[t],freq=12,start=c(2003,1))         #Serie para ajustes

#Valores del índice de tiempo y de la serie en los períodos de
#pronósticos ex-post
tnuevo=(n+1):length(Datos21)
ytnuevo=ts(Datos21[tnuevo],freq=12,start=c(2018,7))

#Descomposición multiplicativa 
descom=decompose(yt,type="additive")

#Componente estacional de la descomposición
St=descom$seasonal

plot(St,main="Estimación de la componente estacional\nFiltro de descomposición aditiva")

deltas_i=factoresdeltai(descom=descom,s=12,estacionini=1) #Obteniendo valor de los s factores estacionales estimados
                                                      #el período es s=12 y la serie arranca en estación 1
data.frame(deltas_i)

#Pronósticos para la componente estacional
i=c(7,8,9,10,11,12,1,2,3,4,5,6) #identificando la estación correspondiente a los m=12 períodos de pronóstico

Stnuevo=deltas_i[i] #Asignando el valor de St a los períodos a pronosticar
Stnuevo=ts(Stnuevo,frequency=12,start=c(2018,7)) #convirtiendo en serie de tiempo al pronóstico de St
Stnuevo

#Desestacionalizando o ajustando estacionalmente a la serie según descomposición aditiva
ytd=yt-St

#LOESS lineal óptimo sobre serie desestacionalizada, usando citerio aicc en escogencia del parámetro suavizamiento loess
ajusteLoess=loess.as(t,ytd,degree=1,criterion="gcv",family="gaussian",plot=F)
summary(ajusteLoess)
alfa.optim=ajusteLoess$pars$span #guardando el valor óptimo del parámetro alfa

Tt=ts(fitted(ajusteLoess),frequency=12,start=c(2003,1)) #Tendencia ajustada LOESS lineal

plot(ytd,main="Serie desestacionalizada y su ajuste DLL&GCV")
lines(Tt,col=2)
legend("topleft",legend=c("Serie ajustada estacionalmente","Tendencia LOESS lineal"),col=c(1,2),lty=1)

#AJUSTE DE LA SERIE MODELO MULTIPLICATIVO
ythat=Tt+St

#GRAFICANDO LA SERIE, SUS AJUSTES DESCOMPOSICIÓN & LOESS LINEAL
plot(Datos21,main="Serie real y ajustada\nAjuste por descomposición & LOESS lineal")
lines(ythat,col=2)
legend("topleft",legend=c("Original","Ajustada"),col=c(1,2),lty=1)

#RESIDUALES DE AJUSTE DESCOMPOSICIÓN & LOESS LINEAL
et=yt-ythat

df=n-(round(ajusteLoess$enp)+s-1) #Grados de libertad aproximados del ajuste total
MSE=sum(et^2)/df #MSE aproximado del ajuste total descompos. & loess lineal
MSE

#Cálculo AIC y BIC aproximados versión exp(C*n(p))
p1=round(ajusteLoess$enp)+s-1 #número aproximado de parámetros en ajuste descompos. & loess lineal
AIC1=exp(crit.inf.resid(residuales=et,n.par=p1))
BIC1=exp(crit.inf.resid(residuales=et,n.par=p1,AIC="FALSE"))

#GRÁFICOS DE RESIDUALES DESCOMPOSICIÓN & LOESS LINEAL
plot(et,ylim=c(min(-2*sqrt(MSE),et),max(2*sqrt(MSE),et)),main="Residuos vs. t\nAjuste por descomposición & LOESS lineal")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE),2*sqrt(MSE)),col=2)

plot(as.numeric(ythat),et,ylim=c(min(-2*sqrt(MSE),et),max(2*sqrt(MSE),et)),main="Residuos vs. ajustados\nAjuste por descomposición & LOESS lineal")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE),2*sqrt(MSE)),col=2)

#PRONÓSTICOS DESCOMPOSICIÓN & LOESS LINEAL
#Pronósticos de tendencia por loess lineal óptimo
Ttnuevo=predict(loess(ytd~t,span=alfa.optim,degree=1,control=loess.control(surface="direct")),data.frame(t=tnuevo),se=FALSE)
Ttnuevo=ts(Ttnuevo,freq=12,start=c(2018,7))#convirtiendo en serie de tiempo al pronóstico de Tt
Ttnuevo

#Pronóstico de la serie, descomp. & loess lineal
ytpron=Ttnuevo+Stnuevo
ytpron

tablapron=cbind(Pron_Tt=Ttnuevo,Pron_St=Stnuevo,Pron_serie=ytpron)
tablapron

#Calculando medidas de precisión de pronósticos del modelo 1
accuracy(ytpron1,ytf)

#________________________________________________________________________

#Suavizamiento Holt-Winters aditivo
#Finalmente, fijamos un beta pequeño en lugar de cero, para lograr suavizar la pendiente
suav=HoltWinters(yt,beta=0.00001,seasonal="additive")
suav

#Ajuste
plot(Datos21,main="Serie real y ajustada\nAjuste por Suavizamiento Holt-Winters")
lines(fitted(suav)[,1],col=2)
legend("topleft",legend=c("Original","Ajustada"),col=c(1,2),lty=1)

p3=(s-1)+2 #Aprox. del número de parámetros del suavizamiento
AIC3=exp(crit.inf.resid(residuales=residuals(suav),n.par=p3));AIC3
BIC3=exp(crit.inf.resid(residuales=residuals(suav),n.par=p3,AIC="FALSE"));BIC3

df3=n-2*s-((s-1)+2)
MSE3=suav$SSE/df3 #MSE aproximado del ajuste total del Suavizamiento
MSE3

#GRÁFICOS DE RESIDUALES AJUSTE HOLT-WINTERS
plot(residuals(suav),ylim=c(min(-2*sqrt(MSE3),residuals(suav)),max(2*sqrt(MSE3),residuals(suav))),main="Residuos vs. t\nAjuste por suavizamiento exponencial Holt-Winters")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE3),2*sqrt(MSE3)),col=2)

plot(as.numeric(fitted(suav)[,1]),residuals(suav),ylim=c(min(-2*sqrt(MSE3),residuals(suav)),max(2*sqrt(MSE3),residuals(suav))),main="Residuos vs. ajustados\nAjuste por suavizamiento exponencial Holt-Winters")
abline(h=0,col=2)
abline(h=c(-2*sqrt(MSE3),2*sqrt(MSE3)),col=2)

#Pronósticos e I.P del 95% del suavizamiento
pronos3=predict(suav, n.ahead=12,prediction=T,level=0.95)
pronos3

ytpron3=pronos3[,1] #sólo los pronósticos puntuales del suavizamiento
ytpron3

accuracy(ytpron3,ytf) #Precisión pronósticos puntuales

amplitud(LIP=pronos3[,3],LSP=pronos3[,2])
cobertura(real=ytf,LIP=pronos3[,3],LSP=pronos3[,2]) 

#Tabla comparativa de criterios de información
criterios=cbind(DLL=c(AIC1,BIC1),HWM=c(AIC3,BIC3))
rownames(criterios)=c("AIC","BIC")
criterios



#COMPARACIÓN DE EFECTOS ESTACIONALES ESTIMADOS
#extracci´on estimaciones en t=186 de efectos estacionales seg´un Holt-Winters.
deltasiHW=ts(suav$coef[c(9:14,3:8)],freq=1,start=1)

#Estimaciones de los efectos estacionales seg´un filtro de descomposici´on
deltasDescomp=ts(deltas_i,freq=1,start=1)
deltasilocales=data.frame(rbind(deltasiHW,deltasDescomp),
row.names=c("HW","Descomp&loess"))
names(deltasilocales)=c(1:12)

#Gr´afico de los efectos estacionales estimados
plot(deltasiHW,lwd=4,ylim=c(min(deltasiHW,deltasDescomp),
max(deltasiHW,deltasDescomp)+0.05),ylab="",xlab="Mes del a˜no")
lines(deltasDescomp,lty=2,lwd=4,col=2)
legend("topleft",legend=c("Efectos estacionales H-W en t=186",
"Efectos estacionales Filtro de descomposici´on"),col=1:2,lty=1:2,lwd=3)


#Calculando medidas de precisión de pronósticos puntuales
prec1=accuracy(ytpron,ytnuevo)#Combinación de la descomposición y loess lineal
prec3=accuracy(ytpron3,ytnuevo) #Holt-Winters aditivo

#Tabla comparativa de medidas de precisión de los pronósticos puntuales
precision=rbind(prec1,prec3)
rownames(precision)=c("DLL","HWM")
precision[,c(2,3,5)]

#Precisión pronósticos por I.P en Holt- Winters 
amplitud(LIP=pronos3[,3],LSP=pronos3[,2])
cobertura(real=ytnuevo,LIP=pronos3[,3],LSP=pronos3[,2])

#Comparando los pronósticos de los cuatro ajustes locales por Descomposición & Loess y Holt-Winters aditivo
plot(ytf,type="b",pch=19,lty=1,col=1,lwd=2,ylab="Salario real 2011-junio a 2012-junio",
ylim=c(min(ytf,ytpron1,ytpron3),max(ytf,ytpron1,ytpron3)),xaxt="n")
lines(ytpron1,col=2,pch=2,lty=2,type="b",lwd=2)
lines(ytpron3,col=6,pch=6,lty=6,type="b",lwd=2) 

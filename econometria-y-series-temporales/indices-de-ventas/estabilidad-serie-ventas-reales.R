#"EMCM Serie indices ventas reales total nacional segun grupo mercancias-jun2019.csv" columna 9: Productos farmacéuticos y medicinales
Datos21=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",8),"numeric",rep("NULL",10)))
Datos21=ts(Datos21,freq=12,start=c(2003,1))

#Librerias
library(fANCOVA)
library(forecast)
library(TSA)
library(strucchange)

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

library(strucchange)
estim=function(n){
modelo=lm(yt[1:n]~t[1:n])
resul=cbind(coef(modelo),confint(modelo))
resul
} 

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

#Ajuste de los modelos
#Modelo potencia6 estacional
mod5=lm((yt)~t+I(t^2)+I(t^3)+I(t^4)+I(t^5)+I(t^6)+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5)
summary(mod5)

#Residuos recursivos, Gr´aficos CUSUM_t y test CUSUM_t mod5
rr1=recresid(mod5)
plot.ts(rr1,lwd=2)
abline(h=0,col=2,lwd=2)

plot(efp(yt~t+I(t^2)+I(t^3)+I(t^4)+I(t^5)+I(t^6)+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5, type = "Rec-CUSUM"),lwd=2)

#Test CUSUM recursivo para cambio estructural
sctest(yt~t+I(t^2)+I(t^3)+I(t^4)+I(t^5)+I(t^6)+sen2+cos2+sen3+cos3+sen4+cos4+sen5+cos5,type="Rec-CUSUM")

#funci´on para estimar recursivamente modelo 1
estim1=function(n){
modelo=lm(yt[1:n]~t[1:n]+I(t[1:n]^2)+I(t[1:n]^3)+I(t[1:n]^4)+I(t[1:n]^5)+I(t[1:n]^6)+sen2[1:n]+cos2[1:n]+sen3[1:n]+cos3[1:n]+sen4[1:n]+cos4[1:n]+sen5[1:n]+cos5[1:n])
resul=cbind(coef(modelo),confint(modelo))
resul
}


#tama˜nos de muestra a probar en estimaci´on recursiva, desde max(2*s,No. par´ametros+1) hasta N
ns=matrix(seq(24,length(yt)),ncol=1) #matriz columna con tama˜nos de muestra

b1=array(apply(ns,1,estim1),dim=c(15,3,nrow(ns)))
#informaci´on de los interceptos: fila1: estimaci´on, fila2:LI, fila3:LS
#informaci´on de los interceptos: fila1: estimaci´on, fila2:LI, fila3:LS
betas0a=b1[1,,]
#informaci´on de los betas1: fila1: estimaci´on, fila2:LI, fila3:LS
betas1a=b1[2,,]
#informaci´on de los betas2: fila1: estimaci´on, fila2:LI, fila3:LS
betas2a=b1[3,,]
betas3a=b1[4,,]
betas4a=b1[5,,]
betas5a=b1[6,,]
betas6a=b1[7,,]
sen2a=b1[8,,]
cos2a=b1[9,,]
sen3a=b1[10,,]
cos3a=b1[11,,]
sen4a=b1[12,,]
cos4a=b1[13,,]
sen5a=b1[14,,]
cos5a=b1[15,,]

win.graph()
matplot(ns,t(betas0a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(mod5)[1],col=2)

win.graph()
matplot(ns,t(betas1a),type='1',lty=c(1,2,2),col=1)
abline(h=coef(mod5)[2],col=2)

win.graph()
matplot(ns,t(betas2a),type='1',lty=c(1,2,2),col=1,ylim=c(-0.0005,0.016)) #Rango eje Y se defini´o en la escala
#de la estimaci´on global
abline(h=coef(mod5)[3],col=2)

win.graph()
matplot(ns,t(betas3a),type='1',lty=c(1,2,2),col=1)
abline(h=coef(mod5)[4],col=2)

win.graph()
matplot(ns,t(betas4a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[5],col=2)

win.graph()
matplot(ns,t(betas5a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[6],col=2)

win.graph()
matplot(ns,t(betas6a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[7],col=2)

win.graph()
matplot(ns,t(sen2a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[8],col=2)

win.graph()
matplot(ns,t(cos2a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[9],col=2)

win.graph()
matplot(ns,t(sen3a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[10],col=2)

win.graph()
matplot(ns,t(cos3a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[11],col=2)

win.graph()
matplot(ns,t(sen4a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[12],col=2)

win.graph()
matplot(ns,t(cos4a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[13],col=2)

win.graph()
matplot(ns,t(sen5a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[14],col=2)

win.graph()
matplot(ns,t(cos5a),type="1",lty=c(1,2,2),col=1)
abline(h=coef(mod5)[15],col=2)



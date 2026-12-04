library(strucchange)
library(TSA)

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

#para leer desde DATOSSALARIOREALENER1990-JUNIO2012.txt
salario=read.table(file.choose(),header=T)
salario=ts(salario,freq=12,start=c(1990,1))
plot(salario,ylab="Salario real 1990-enero a 2012-junio")
plot(decompose(salario,type="additive"))

N=length(salario)
t=1:N
mes=relevel(season(salario),ref="December")
#tamaños de muestra a probar desde max(2*s,No. parámetros+1) hasta N=length(salario)
ns=matrix(seq(24,length(salario)),ncol=1)

#ajuste global con todos los datos
modelo1=lm(salario~t+I(t^2)+mes)
summary(modelo1)
ythat1=ts(fitted(modelo1),freq=12,start=c(1990,1))
modelo2=lm(salario~t+I(t^2)+I(t^3)+mes)
summary(modelo2)
ythat2=ts(fitted(modelo2),freq=12,start=c(1990,1))

plot(salario,lwd=2)
lines(ythat1,col=2,lwd=2)
legend("topleft",legend=c("Serie","Ajuste modelo 1"),co=1:2,lwd=2)

plot(salario,lwd=2)
lines(ythat2,col=2,lwd=2)
legend("topleft",legend=c("Serie","Ajuste modelo 2"),co=1:2,lwd=2)

#AIC y BIC

AIC1=exp(crit.inf.resid(residuales=residuals(modelo1),n.par=14))
AIC2=exp(crit.inf.resid(residuales=residuals(modelo2),n.par=15))
BIC1=exp(crit.inf.resid(residuales=residuals(modelo1),n.par=14,AIC="FALSE"))
BIC2=exp(crit.inf.resid(residuales=residuals(modelo2),n.par=15,AIC="FALSE"))

medidasajuste=data.frame(AIC=c(AIC1,AIC2),BIC=c(BIC1,BIC2),row.names=c("Modelo 1","Modelo2"))
medidasajuste

#Residuos de ajustes globales
plot.ts(residuals(modelo1),lwd=2)
abline(h=c(-2*summary(modelo1)$sigma,0,2*summary(modelo1)$sigma),col=2,lwd=2)

plot.ts(residuals(modelo2),lwd=2)
abline(h=c(-2*summary(modelo2)$sigma,0,2*summary(modelo2)$sigma),col=2,lwd=2)

plot(fitted(modelo1),residuals(modelo1))
abline(h=c(-2*summary(modelo1)$sigma,0,2*summary(modelo1)$sigma),col=2,lwd=2)

plot(fitted(modelo2),residuals(modelo2))
abline(h=c(-2*summary(modelo2)$sigma,0,2*summary(modelo2)$sigma),col=2,lwd=2)

#Residuos recursivos, Gráficos CUSUM_t y test CUSUM_t modelo1
rr1=recresid(modelo1)

plot.ts(rr1,lwd=2)
abline(h=0,col=2,lwd=2)

plot(efp(salario~t+I(t^2)+mes, type = "Rec-CUSUM"),lwd=2)

#Test CUSUM recursivo para cambio estructural
sctest(salario~t+I(t^2)+mes,type="Rec-CUSUM")


#Residuos recursivos, Gráficos CUSUM_t y test CUSUM_t modelo2
rr2=recresid(modelo2)

plot.ts(rr2,lwd=2)
abline(h=0,col=2,lwd=2)


plot(efp(salario~t+I(t^2)+I(t^3)+mes, type = "Rec-CUSUM"),lwd=2)

#Test CUSUM recursivo para cambio estructural
sctest(salario~t+I(t^2)+I(t^3)+mes,type="Rec-CUSUM")

#ESTIMACIÓN RECURSIVA MODELO 1
#función para estimar recursivamente modelo 1
estim1=function(n){
modelo=lm(salario[1:n]~t[1:n]+I(t[1:n]^2)+mes[1:n])
resul=cbind(coef(modelo),confint(modelo))
resul
}


b1=array(apply(ns,1,estim1),dim=c(14,3,nrow(ns)))
#información de los interceptos: fila1: estimación, fila2:LI, fila3:LS
betas0a=b1[1,,]

#información de los betas1: fila1: estimación, fila2:LI, fila3:LS
betas1a=b1[2,,]

#información de los betas2: fila1: estimación, fila2:LI, fila3:LS
betas2a=b1[3,,]

#Información de los delta_i: fila1: estimación, fila2:LI, fila3:LS
deltas1a=b1[4,,]
deltas2a=b1[5,,]
deltas3a=b1[6,,]
deltas4a=b1[7,,]
deltas5a=b1[8,,]
deltas6a=b1[9,,]
deltas7a=b1[10,,]
deltas8a=b1[11,,]
deltas9a=b1[12,,]
deltas10a=b1[13,,]
deltas11a=b1[14,,]

win.graph()
matplot(ns,t(betas0a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[1],col=2)
win.graph()
matplot(ns,t(betas1a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[2],col=2)
win.graph()
matplot(ns,t(betas2a),type='l',lty=c(1,2,2),col=1,ylim=c(-0.0005,0.016))
abline(h=coef(modelo1)[3],col=2)
win.graph()
matplot(ns,t(deltas1a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[4],col=2)
win.graph()
matplot(ns,t(deltas2a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[5],col=2)
win.graph()
matplot(ns,t(deltas3a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[6],col=2)
win.graph()
matplot(ns,t(deltas4a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[7],col=2)
win.graph()
matplot(ns,t(deltas5a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[8],col=2)
win.graph()
matplot(ns,t(deltas6a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[9],col=2)
win.graph()
matplot(ns,t(deltas7a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[10],col=2)
win.graph()
matplot(ns,t(deltas8a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[11],col=2)
win.graph()
matplot(ns,t(deltas9a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[12],col=2)
win.graph()
matplot(ns,t(deltas10a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[13],col=2)
win.graph()
matplot(ns,t(deltas11a),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo1)[14],col=2)


#ESTIMACIONES RECURSIVAS EN  MODELO 2
estim2=function(n){
modelo=lm(salario[1:n]~t[1:n]+I(t[1:n]^2)+I(t[1:n]^3)+mes[1:n])
resul=cbind(coef(modelo),confint(modelo))
resul
}


b2=array(apply(ns,1,estim2),dim=c(15,3,nrow(ns)))
#información de los interceptos: fila1: estimación, fila2:LI, fila3:LS
betas0b=b2[1,,]

#información de los beta1: fila1: estimación, fila2:LI, fila3:LS
betas1b=b2[2,,]

#información de los beta2: fila1: estimación, fila2:LI, fila3:LS
betas2b=b2[3,,]

#información de los beta3: fila1: estimación, fila2:LI, fila3:LS
betas3b=b2[4,,]

#Información de los delta_i: fila1: estimación, fila2:LI, fila3:LS
deltas1b=b2[5,,]
deltas2b=b2[6,,]
deltas3b=b2[7,,]
deltas4b=b2[8,,]
deltas5b=b2[9,,]
deltas6b=b2[10,,]
deltas7b=b2[11,,]
deltas8b=b2[12,,]
deltas9b=b2[13,,]
deltas10b=b2[14,,]
deltas11b=b2[15,,]

win.graph()
matplot(ns,t(betas0b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[1],col=2)
win.graph()
matplot(ns,t(betas1b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[2],col=2)
win.graph()
matplot(ns,t(betas2b),type='l',lty=c(1,2,2),col=1,ylim=c(-0.01,0.035))
abline(h=coef(modelo2)[3],col=2)
win.graph()
matplot(ns,t(betas3b),type='l',lty=c(1,2,2),col=1,ylim=c(-0.0003,0.0001))
abline(h=coef(modelo2)[4],col=2)
win.graph()
matplot(ns,t(deltas1b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[5],col=2)
win.graph()
matplot(ns,t(deltas2b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[6],col=2)
win.graph()
matplot(ns,t(deltas3b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[7],col=2)
win.graph()
matplot(ns,t(deltas4b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[8],col=2)
win.graph()
matplot(ns,t(deltas5b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[9],col=2)
win.graph()
matplot(ns,t(deltas6b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[10],col=2)
win.graph()
matplot(ns,t(deltas7b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[11],col=2)
win.graph()
matplot(ns,t(deltas8b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[12],col=2)
win.graph()
matplot(ns,t(deltas9b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[13],col=2)
win.graph()
matplot(ns,t(deltas10b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[14],col=2)
win.graph()
matplot(ns,t(deltas11b),type='l',lty=c(1,2,2),col=1)
abline(h=coef(modelo2)[15],col=2)

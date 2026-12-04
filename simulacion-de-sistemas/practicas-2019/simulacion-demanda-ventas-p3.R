# Práctica académica: simulación de demanda y ventas

FUD<-function(x)
{
  r<-runif(1,min=0, max=1)
  if (r<0.12) {
    d = 25 }
  if (r>=0.12 || r<0.2) {
    d = 30 }
  if (r>=0.2 || r<0.5) {
    d = 35 }
  if (r>=0.5 || r<0.75) {
    d = 40 }
  if (r>=0.75 || r<0.85){
    d = 45 }
  if (r>=0.85 || r<0.95){
    d = 50 }
  if (r>=0.95 || r<1){
    d = 55 }
  #Los que no se venden, rondan entre los 0% y los 15%
  # V son los vendidos y NV los no vendidos
  f<-runif(1,min=0, max=0.15)
  NV = f*d
  V = d-NV
  UD=V*1600-d*1300+NV*750
  return (UD)
}

#Experimento de simulación
#para k ejecuciones, calcular la utilidad esperada diaria
#y el promedio sobre los k días simulados
#x es un número arbitrario que no se tiene en cuenta en ninguna función, solo
#sirve para invocar FUD(x)

experimento<-function(x,k)
{
  #inicializar utilidad acumulada
  ua=0
  #iniciar ciclo de k repeticiones
  for (i in 1:k)
  {
    ua=ua+FUD(x);
  }
  up=ua/k;
  return (up);
}


#Experimento 2 de simulación
#para k ejecuciones, calcular la utilidad esperada diaria
#y el promedio sobre los k días simulados
#x es un número arbitrario que no se tiene en cuenta en ninguna función, solo
#sirve para invocar FUD(x)
#ns es el número de simulaciones para calcular el promedio diario
experimento2<-function(x,n,ns)
{
  # rep crea vector e de n entradas y lo llena de ceros
  e<-rep(0,n);
  for (i in 1:n)
  {
    e[i]=experimento(x,ns);
  }
  return (e);
}

#1000 días simulados
res<-experimento2(100,10,1000)
plot(res)

#Mínimo
min(res)
#Máximo
max(res)
#Media aritmética
mean(res)
#Media geométrica
geometric<-function(x) exp(sum(log(x))/length(x))
geometric(res)
#Media armónica
armonic<-1/mean(1/res)
armonic
#Mediana
median(res)
#Desviación estándar
sd(res)
#Varianza
var(res)

#Varianza desconocida
t.test(res,conf.level= 0.95)


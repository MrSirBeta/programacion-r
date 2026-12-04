# Práctica académica: simulación de capacidad y utilidad

FUD<-function(x)
{
#x es el número de reservas aceptadas
  #inicializar total clientes que llegan
  NCH=0
  # generar un número aleatorio r
  # si r<=0.05, el cliente no llega
  for (i in 1:x)
  {
    r<-runif(1,min=0, max=1)
  # 
  if (r>0.05) {
    NCH<-NCH+1
  }
  }
  
    # si NCH >100 la reserva no se puede atender
  # luego, el total de habitaciones ocupadas es
  NHO=min(NCH,100)
  # y el total de reservas no atendidas es
  RNA=NCH-NHO
  UD=NHO*125000-NHO*30000-RNA*200000
  return (UD)
}


#Experimento de simulación
#para k ejecuciones, calcular la utilidad esperada diaria
#y el promedio sobre los k días simulados
#dado que se aceptaron x reservas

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
#x son las reservas iniciales aceptadas (100)
#se aumentan las reservas aceptadas de a una reserva, hasta x+n
#ns es el número de simulaciones para calcular el promedio diario (500)
experimento2<-function(x,n,ns)
{
  # rep crea vector e de n entradas y lo llena de ceros
  e<-rep(0,n);
  for (i in 1:n)
  {
    ra=x+i*1;
    e[i]=experimento(ra,ns);
  }
  return (e);
}

#1000 simulaciones
res<-experimento2(100,11,1000)
plot(res)

hist(res, main="Histograma")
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


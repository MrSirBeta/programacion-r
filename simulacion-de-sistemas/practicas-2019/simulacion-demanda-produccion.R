#x es el numero de tortas producidas
FD<-function(x)
{
  #Funcion para determinar la demanda
  r<-runif(1,min=0, max=1)
  if (r<=0.1) {
    d = 10 }
  else if (r<=0.3 && r>0.1) {
    d = 20 }
  else if (r<=0.6 && r>0.3) {
    d = 25 }
  else if (r<=0.8 && r>0.6) {
    d = 30 }
  else if (r<=0.9 && r>0.8){
    d = 50 }
  else if (r<=0.96 && r>0.9){
    d = 70 }
  else {
    d = 100 }
  return (d)
}

#x es el numero de tortas producidas
FM<-function(x)
{
  #funcion para determinar si hay multa
  dif = x-FD(x)
  #si hay diferencia, entonces hay que botar
  multa=0
  if (dif>0) {
    #Probabilidad de ser descubierto = 25%
    f<-runif(1,min=0, max=1)
    if (f<=0.25) {
      multa = 30000
    }
  }
  else {
    multa = 0
  }
  return(multa)
}

#x es No de tortas
#funcion para utilidad diaria
FUD<- function(x) {
  UD =  FD(x)*3000 - x*1000 - FM(x)
  return(UD)
}

#funcion para determinar si hay que botar
#x No. de tortas
TB<-function(x)
{
  dif = x-FD(x)
  #si hay diferencia, entonces hay que botar
  if (dif>0) {
    tb = dif
  }
  else {
    tb = 0
  }
  return(tb)
}

#para k ejecuciones, calcular la tortas no vendidas promedio
#y el promedio sobre los k días simulados
PTNB<-function(x,k) {
  #iniciar acumulado
  tnb=0
  #iniciar ciclo de k repeticiones
  for (i in 1:k)
  {
    tnb=tnb+TB(x);
  }
  tnbp=tnb/k;
  return (tnbp);  
}

#para k ejecuciones, calcular la utilidad esperada diaria
#y el promedio sobre los k días simulados
#x no. de tortas
UPD<-function(x,k)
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

#x es No de tortas
#funcion para utilidad diaria con permiso
FUDP<- function(x) {
  per = 3000
  UD =  FD(x)*3000 - x*1000 - 3000
  return(UD)
}

#para k ejecuciones, calcular la utilidad esperada diaria con permiso
#y el promedio sobre los k días simulados
#x no. de tortas
UPDP<-function(x,k)
{
  #inicializar utilidad acumulada
  uap=0
  #iniciar ciclo de k repeticiones
  for (i in 1:k)
  {
    uap=uap+FUDP(x);
  }
  upp=uap/k;
  return (upp);
}

#Punto 1     #1000 DÍAS
NMTNV = PTNB(50,1000) 
NMTNV

#Punto 2     #1000 DÍAS
UMD = UPD(50,1000) 
UMD

#Punto 3     #1000 DÍAS
UPCP = UPDP(50,1000) 
UPCP



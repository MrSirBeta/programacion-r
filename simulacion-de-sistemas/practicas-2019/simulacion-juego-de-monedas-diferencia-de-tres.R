coin<-function(n)
{
# generar n números aleatorios y guardarlos en vector x
x<-runif(n,min=0, max=1)
# contar cuántos x son caras (<=0.5) y sellos
c<-sum(x<=0.5);
s<-sum(x>0.5);
dif=abs(c-s);
if (dif==3) {resu<-1} else {resu<- 0};
return(resu);
}

treslanzamientos<-coin(3);

experimento<-function(k,n)
{
# rep crea vector e de k entradas y lo llena de ceros
e<-rep(0,k);
for (i in 1:k)
{
e[i]=coin(n);
}
return (sum(e)/k);
}

experiment<-function(k,n)
# sapply aplica la función coin a la secuencia 1:k
# el resultado de la función es la fracción de veces
# que se gana en k juegos de n lanzamientos
{
resp<-sapply(1:k, function(x) coin(n));
#return(sum(resp)/k);
return (resp);
}

  index<-seq(3, 13, by=2);
  res<-lapply(index, function(i) print(sum(replicate(1000,coin(i)))/1000, i = index));

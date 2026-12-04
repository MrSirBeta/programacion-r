preparardesayuno <- function(cantidad = 400){
hacerhuevos<-function(){
cascarhuevos = 2 + (4-2) * runif(1);
batirhuevos = 2 + (4-2) * runif(1);
coserhuevos = 2 + (4-2) * runif(1);
return(cascarhuevos + batirhuevos + coserhuevos)
}
hacerpan<-function(){
tostarpan = 3 + (6-3) * runif(1);
untarmantequilla = 3 + (6-3) * runif(1);
return(tostarpan + untarmantequilla)
}
hacertocineta<-function(){
freirtocineta = 6 + (12-6) * runif(1);
return(freirtocineta)
}
cuentaocurrencias = 0;
for (i in 1:cantidad) {
huevos[i] = hacerhuevos();
pan[i] = hacerpan();
tocineta[i] = hacertocineta();
if(huevos[i]<tocineta[i] && pan[i]<tocineta[i]){cuentaocurrencias= cuentaocurrencias + 1;}
}
probabilidad = cuentaocurrencias/cantidad;
resultado = paste('la probabilidad de que la tocineta sea la ruta critica es de:' ,
probabilidad);
print(resultado);
desayuno = data.frame(cbind(huevos,pan,tocineta,huevos+pan+tocineta));
names(desayuno) <- c("huevos","pan",'tocineta','duracion total');
hist(huevos+pan+tocineta);
return(desayuno)
}

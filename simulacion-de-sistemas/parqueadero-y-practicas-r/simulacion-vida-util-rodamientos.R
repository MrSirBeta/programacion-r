rodamientos <- function(horasrodamiento = 10000){
generarretraso <- function(){
r=runif(1);
if(r<0.6)
{retraso=5;}
else if (r<=0.9 && r>0.6)
{retraso=10;}
else if (r<=1 && r>0.9)
{retraso=15;}
return(retraso)
}

generarvidautilrodamiento <- function(){
r=runif(1);
if(r<0.1)
{vidautil=1000;}
else if (r<=0.23 && r>0.1)
{vidautil=1100;}
else if (r<=0.48 && r>0.23)
{vidautil=1200;}
else if (r<=0.61 && r>0.48)
{vidautil=1300;}
else if (r<=0.7 && r>0.61)
{vidautil=1400;}
else if (r<=0.82 && r>0.7)
{vidautil=1500;}
else if (r<=0.84 && r>0.82)
{vidautil=1600;}
else if (r<=0.9 && r>0.84)
{vidautil=1700;}
else if (r<=0.95 && r>0.9)
{vidautil=1800;}
else if (r<=1 && r>0.95)
{vidautil=1900;}
return(vidautil)
}

rodamientos[1] = generarvidautilrodamiento();
rodamientos[2] = generarvidautilrodamiento();
rodamientos[3] = generarvidautilrodamiento();
rodadototal = 0
costomecanico = 0;
costopausa = 0;
while(rodadototal != horasrodamiento ){
rodadototal = rodadototal + 100;
rodamientos = rodamientos - 100;
if(min(rodamientos) <= 0){
cantidaddanado = length(which(a == min(a)));
tiempoviajemecanico = generarretraso();
if(cantidaddanado == 1){tiempomecanico = 20;}
if(cantidaddanado == 2){tiempomecanico = 30;}
if(cantidaddanado == 3){tiempomecanico = 40;}
costomecanico = costomecanico + (tiempomecanico*(30/60))
costopausa = costopausa + ((tiempoviajemecanico + tiempomecanico) * 10)
rodamientos[which(a == min(a))] = generarvidautilrodamiento();
}
}
costototala = costomecanico + costopausa;

rodamientos[1] = generarvidautilrodamiento();
rodamientos[2] = generarvidautilrodamiento();
rodamientos[3] = generarvidautilrodamiento();
rodadototal = 0
costomecanico = 0;
costopausa = 0;
while(rodadototal != horasrodamiento ){
rodadototal = rodadototal + 100;
rodamientos = rodamientos - 100;
if(min(rodamientos) <= 0){
cantidaddanado = length(which(a == min(a)));
tiempoviajemecanico = generarretraso();
tiempomecanico = 40;
costomecanico = costomecanico + (tiempomecanico*(30/60))
costopausa = costopausa + ((tiempoviajemecanico + tiempomecanico) * 10)
rodamientos[1] = generarvidautilrodamiento();
rodamientos[2] = generarvidautilrodamiento();
rodamientos[3] = generarvidautilrodamiento();
}
}

costototalb = costomecanico + costopausa;
return(costototala - costototalb)
}

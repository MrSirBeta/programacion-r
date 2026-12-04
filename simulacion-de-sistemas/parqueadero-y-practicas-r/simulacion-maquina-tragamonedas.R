tragamonedas <- function(cantidad = 1000){
rueda1<- function(){
r=runif(1);
if(r<(2/22))
{figura='Cerezas';}
else if (r<=(4/22) && r>(2/22))
{figura='Naranjas';}
else if (r<=(9/22) && r>(4/22))
{figura='Ciruelas';}
else if (r<=(19/22) && r>(9/22))
{figura='Campanas';}
else if (r<=(21/22) && r>(19/22))
{figura='Barras';}
else if (r<=(22/22) && r>(21/22))
{figura='7s';}
return(figura)
}
rueda2<- function(){
r=runif(1);
if(r<(5/22))
{figura='Cerezas';}
else if (r<=(8/22) && r>(5/22))
{figura='Naranjas';}
else if (r<=(9/22) && r>(8/22))
{figura='Ciruelas';}
else if (r<=(11/22) && r>(9/22))
{figura='Campanas';}
else if (r<=(21/22) && r>(11/22))
{figura='Barras';}
else if (r<=(22/22) && r>(21/22))
{figura='7s';}
return(figura)
}
rueda3<- function(){
r=runif(1);
if(r<(2/22))
{figura='Cerezas';}
else if (r<=(9/22) && r>(2/22))
{figura='Naranjas';}
else if (r<=(19/22) && r>(9/22))
{figura='Ciruelas';}
else if (r<=(20/22) && r>(19/22))
{figura='Campanas';}
else if (r<=(21/22) && r>(20/22))
{figura='Barras';}
else if (r<=(22/22) && r>(21/22))
{figura='7s';}
return(figura)
}
total = 0
for (i in 1:cantidad) {
total = total - 1;
ruedas[1] = rueda1();
ruedas[2] = rueda2();
ruedas[3] = rueda3();
if(length(ruedas[ruedas == 'Cerezas']) == 1 && ruedas[1] == 'Cerezas'){total = total + 2;}
else if(length(ruedas[ruedas == 'Cerezas']) == 1 && ruedas[3] == 'Cerezas'){total = total + 2;}
else if(length(ruedas[ruedas == 'Cerezas']) == 2 ){total = total + 5;}
else if(length(ruedas[ruedas == 'Cerezas']) == 3 ){total = total + 20;}
else if(length(ruedas[ruedas == 'Naranjas']) == 3){total = total + 20;}
else if(ruedas[1] == 'Naranjas' && ruedas[2] == 'Naranjas' && ruedas[3] == 'Barras'){total = total
+ 10;}
else if(ruedas[1] == 'Barras' && ruedas[2] == 'Naranjas' && ruedas[3] == 'Naranjas'){total = total
+ 10;}
else if(length(ruedas[ruedas == 'Ciruelas']) == 3){total = total + 20;}
else if(ruedas[1] == 'Ciruelas' && ruedas[2] == 'Ciruelas' && ruedas[3] == 'Barras'){total = total +
14;}
else if(ruedas[1] == 'Barras' && ruedas[2] == 'Ciruelas' && ruedas[3] == 'Ciruelas'){total = total +
14;}
else if(length(ruedas[ruedas == 'Campanas']) == 3){total = total + 20;}
else if(ruedas[1] == 'Campanas' && ruedas[2] == 'Campanas' && ruedas[3] == 'Barras'){total =
total + 18;}
else if(ruedas[1] == 'Barras' && ruedas[2] == 'Campanas' && ruedas[3] == 'Campanas'){total =
total + 18;}
else if(length(ruedas[ruedas == 'Barras']) == 3 ){total = total + 50;}
else if(length(ruedas[ruedas == '7s']) == 3 ){total = total + 100;}
}
return(total)
}

function(corridas)
{
SemanasCurso<-function(p)
{
#a es el nivel en el que se encuentra actualmente la persona
a=1;
semanas=0;
while(a<=length(p))
{
r=runif(1);
semanas=semanas+1;
if(r<=p[a])
{
a=a+1;
}
}
return(semanas);
}
#p son las probablidades de cada curso en orden
p=c(0.4,0.5,0.2);
#x seria el promedio de semanas que demora terminar el curso
data=0;
for(i in 1:corridas){
S=SemanasCurso(p);
data[i]=S;
}
hist(data);
return(data)
}

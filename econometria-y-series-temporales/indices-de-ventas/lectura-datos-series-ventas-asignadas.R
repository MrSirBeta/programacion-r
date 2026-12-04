#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 3: Total Comercio Minorista sin Combustibles
Datos1=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",2),"numeric",rep("NULL",16)))
Datos1=ts(Datos1,freq=12,start=c(2003,1))
plot(Datos1)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 4: Total Comercio Minorista sin Combustibles ni Vehículos
Datos2=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",3),"numeric",rep("NULL",15)))
Datos2=ts(Datos2,freq=12,start=c(2003,1))
plot(Datos2)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 5: Alimentos (víveres en general) y bebidas no alcohólicas
Datos3=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",4),"numeric",rep("NULL",14)))
Datos3=ts(Datos3,freq=12,start=c(2003,1))
plot(Datos3)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 6: Bebidas alcohólicas, cigarros, cigarrillos y productos del tabaco
Datos4=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",5),"numeric",rep("NULL",13)))
Datos4=ts(Datos4,freq=12,start=c(2003,1))
plot(Datos4)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 7: Prendas de vestir y textiles 
Datos5=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",6),"numeric",rep("NULL",12)))
Datos5=ts(Datos5,freq=12,start=c(2003,1))
plot(Datos5)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 8: Calzado, artículos de cuero y sucedáneos del cuero
Datos6=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",7),"numeric",rep("NULL",11)))
Datos6=ts(Datos6,freq=12,start=c(2003,1))
plot(Datos6)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 9: Productos farmacéuticos y medicinales
Datos7=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",8),"numeric",rep("NULL",10)))
Datos7=ts(Datos7,freq=12,start=c(2003,1))
plot(Datos7)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 10: Productos de aseo personal, cosméticos y perfumería
Datos8=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",9),"numeric",rep("NULL",9)))
Datos8=ts(Datos8,freq=12,start=c(2003,1))
plot(Datos8)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 11: Electrodomésticos, muebles para el hogar
Datos9=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",10),"numeric",rep("NULL",8)))
Datos9=ts(Datos9,freq=12,start=c(2003,1))
plot(Datos9)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 12: Artículos y utensilios de uso doméstico
Datos10=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",11),"numeric",rep("NULL",7)))
Datos10=ts(Datos10,freq=12,start=c(2003,1))
plot(Datos10)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 13: Productos para el aseo del hogar
Datos11=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",12),"numeric",rep("NULL",6)))
Datos11=ts(Datos11,freq=12,start=c(2003,1))
plot(Datos11)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 15: Libros, papelería, periódicos, revistas y útiles escolares
Datos12=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",14),"numeric",rep("NULL",4)))
Datos12=ts(Datos12,freq=12,start=c(2003,1))
plot(Datos12)

#"EMCM Serie indices ventas nominales total nacional segun grupo mercancias-jun2019.csv" columna 16: Artículos de ferretería y pinturas
Datos13=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",15),"numeric",rep("NULL",3)))
Datos13=ts(Datos13,freq=12,start=c(2003,1))
plot(Datos13)

#"EMCM Serie indices ventas reales total nacional segun grupo mercancias-jun2019.csv" columna 5: Alimentos (víveres en general) y bebidas no alcohólicas
Datos17=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",4),"numeric",rep("NULL",14)))
Datos17=ts(Datos17,freq=12,start=c(2003,1))
plot(Datos17)

#"EMCM Serie indices ventas reales total nacional segun grupo mercancias-jun2019.csv" columna 9: Productos farmacéuticos y medicinales
Datos21=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",8),"numeric",rep("NULL",10)))
Datos21=ts(Datos21,freq=12,start=c(2003,1))
plot(Datos21)

#"EMCM Serie indices ventas reales total nacional segun grupo mercancias-jun2019.csv" columna 12: Artículos y utensilios de uso doméstico
Datos24=read.table(file.choose(),header=T,sep=";",skip=9,dec=",",colClasses=c(rep("NULL",11),"numeric",rep("NULL",7)))
Datos24=ts(Datos24,freq=12,start=c(2003,1))
plot(Datos24)

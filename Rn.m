function Rn=Rn(Tmax,Tmin,RH,Rs,DOY,LAT,DEM);
%MJ m-2 day-1

alb=0.23;
LAT=LAT*pi/180;

e_s = (e_s(Tmax) + e_s(Tmin))/2;         %actual vapour pressure [kPa]
e_a = e_s*RH/100.;

dec = 23.45*(pi/180)*sin(2.*pi*DOY/365 - 1.39);% (23.45 * Sin((2. * pi / DOYtot) * (DOY + 284.))) * (!pi / 180.)
E0 = 1. + 0.0334 * cos((2*pi*(DOY))/365);
ws = acos(-tan(LAT) * tan(dec)); %  ;;; arccos(x)*12./pi -->Duracion Dia
Ra = (24.*60./pi) *0.082*E0* (ws*(sin(dec)*sin(LAT)) + (cos(LAT)*cos(dec)*sin(ws)));
Rso = (0.75 + 2e-5*DEM)*Ra;
%Rs=Rso;
Rs=Rs*0.0864;%[MJ.m-2.d-1]
Rns = (1-alb)*Rs;

Rnl = 4.903e-9 * ( ((Tmax + 273.15)^4 + (Tmin + 273.15)^4)/2 * (0.34-0.14*sqrt(e_a)) * (1.35*Rs/Rso-0.35));

Rn = (Rns - Rnl);


function e_s=e_s(t);
e_s = 0.6108*exp(17.27*(t)/(t+237.3))    ;%saturation vapour pressure [kPa] t:[°C]

    
    
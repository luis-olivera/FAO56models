%FAO-56 ....Referenced to Allen (2000) - Parameters for Wheat Whinter 
%NDVI-based
%Leer datos meteo e in-situ
% FAO56=FAO56(jour,Rs,Ta,Tmin,Tmax,RHmin,RHmax,uz,6,h,P,NDVI,Fc,ETrmes,0.37,0.17,0.27,0.1);
function FAO56=FAO56(jour,Rs,Ta,Tmin,Tmax,RHmin,RHmax,uz,P,I,h,NDVI,Fc,ETrmes,z,SWC_FC,SWC_WP,De_0,Zr_0,Zr_max,MET,Ks_tir);
  RH=(RHmin+RHmax)/2;
  nj=length(jour);

LAT=31.40;
u2 = uz*(4.87/(log(67.8*z-5.42))); %uz:6m
G = 0;
%infitration [mm] - irrigation depth on day i that infiltrates the soil
% h_P = 9;    %Hra del evento Pp
% h_I = 9;    %Hra del evento I

%%%Parameters
Alt = 550;      %Altitud
Ze = Zr_0;%0.10;      %depth of the surface soil layer that is subject to drying by way of evaporation [0.10–0.15 m]
%Zr_max = 0.52;  %1.5;       %effective rooting depth [m] (Zr = [Ze-Zr])
fw = 1; %inicio0.35;      %0.3-0.4:trickle | average fraction of soil surface wetted by irrigation or precipitation [0.01–1] TABLE 20
p_tab = 0.55;   %fraction of TAW that a crop can extract from the RZ without suffering water stress
Kcb_ini_tab = 0.15;  %[0.15-0.5] for less than 10% ground cover and for  during the dormant, winter period, if the vegetation fully covers the ground, but conditions are nonfrozen.
Kcb_mid_tab = 1.1;  
Kcb_end_tab = 0.23;  %[0.15-0.3] The higher value is for hand-harvested crops.
Kc_min = Kcb_ini_tab;
Kc_max = max(1.2 , Kcb_mid_tab+0.05);

if strcmp(MET,'Local');Kcb_mid_tab = 0.9;end;

%%calibrer
REW = 9;       %[8-9]Readily Evaporable Water [mm] -->a calibrer

%Transpiration from the exposed and wetted fraction of the soil surface layer on day i [mm]
Tew = 0;
%Runoff was computed using the USDA curve number procedure
RO = 0;
%Capillary rise if Water table > Zr+1
CR = 0;

%%
%Initializer
%TEW (total evaporable water) Eq(7)
TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze;
De_end = 1000.*(SWC_FC - 0.5*De_0)*Zr_0;%TEW;  %following >Pp or I [0,TEW] 0<Dr<TEW --> Dr=0 at FC   | Dr=TEW No water
Dr_end = 1000.*(SWC_FC - De_0)*Zr_0;  %following >Pp or I [0,TAW] 0<Dr<TAW --> Dr=0 at FC   | Dr=TAW at WP
ETr = 0;
T = 0;
G = 0;

h_max = max(h); %1;  %Eq 4 Kcb_mid :mean plant height during the midseason period [m]

NDVImax=max(max(NDVI),0.93);%0.93;%Er-Raki 2007 (segun datos 0.71)
NDVImin=min(NDVI);%0.14;%Er-Raki 2007
%fc is the average fraction of soil surface covered by vegetation 
%fc = (NDVI - NDVImin)/(NDVImax - NDVImin);              %Gutman and Ignatov (1998)
% fc = 1.18*(NDVI - NDVImin); %Er-Raki 2007 NDVI-calibration

fcmax = ((Kcb_mid_tab - Kc_min)/(Kc_max - Kc_min))^(1+0.5*h_max);
%Lengths of crop development stages and climate Region [Days]
%%Wheat winter (mediterranean) -> obtain appropriate local information!!!
% L_ini = 30;
% L_dev = 140;
% L_mid = 40;
% L_end = 30;
%CALIBRER SELON FC
L_ini = jour(find(h>=0.1*h_max,1)) - jour(1);%NDVI>=0.3
L_dev = jour(find(h>0.9*h_max,1)) - (jour(1) + L_ini);%NDVI=0.3
L_mid = 36;         %************************************************************???????????????????
L_end = 24;         %************************************************************???????????????????
% L_mid = jour(max(find(h>=(0.9*h_max)))) - jour(find(fc>=(0.9*fcmax),1)) + 1;%( jour(1) + L_ini + L_dev);
% L_end = max(jour) - ( jour(1) + L_ini + L_dev + L_mid) + 1;
L_fin = [L_ini , L_ini+L_dev , L_ini+L_dev+L_mid , L_ini+L_dev+L_mid+L_end];

Kcb_mid = Kcb_fix(Kcb_mid_tab,u2,RHmin,L_fin(2),L_fin(3),h_max);
Kcb_end = Kcb_fix(Kcb_end_tab,u2,RHmin,L_fin(3),L_fin(4),h_max);

ww=zeros(nj,18);
EF_1=zeros(nj,1);
dT_1=EF_1;
for i=1:nj;
    Rn_FAO=Rn(Tmax(i),Tmin(i),RH(i),Rs(i),jour(i),LAT,Alt);
    ET0 = ETO(Ta(i),Tmax(i),Tmin(i),RH(i),u2(i),Rn_FAO,G,Alt);
    
    if i<L_fin(1);
        Kcb = Kcb_ini_tab;
        Zr = Ze;
        h_max = max(h(i:L_fin(1)));
%         TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze*sqrt(ET0/5);
      elseif i>L_fin(1) & i<=L_fin(2);
         Kcb = Kcb_ini_tab + ((i - L_fin(1))/L_dev)*(Kcb_mid - Kcb_ini_tab);
         Zr = Ze + ((i - L_fin(1))/L_dev)*(Zr_max-Ze);
         h_max = max(h(L_fin(1):L_fin(2)));    
      elseif i>L_fin(2) & i<=L_fin(3);
         Kcb = Kcb_fix(Kcb_mid_tab,u2,RHmin,i,i,h(i));%Kcb_mid;
         Zr = Zr_max;
         h_max = max(h(L_fin(2):L_fin(3)));
      elseif i>L_fin(3); 
         Kcb = Kcb_mid + ((i - L_fin(3))/L_end)*(Kcb_end - Kcb_mid);
         Zr = Zr_max;
         h_max = max(h(L_fin(3):L_fin(4)));
    end
    
    if strcmp(MET,'NDVI');
        Kcb = 1.07*(1 - ((NDVImax - NDVI(i))/(NDVImax - NDVImin))^(0.84/0.54) );
    end
    
    if strcmp(MET,'NoCal');
        fc = ((Kcb - Kc_min)/(Kc_max - Kc_min))^(1+0.5*h(i));    %Eq(10)
        if i >= L_fin(2);
           fc = fcmax;
        end;
    else;
        fc=Fc(i);
    end;

    %% Evaporation from soil
    %Kc_max: Eq(6) daily, followin P/I or season ?????**************************???
    %h mean maximum plant height during the period of calculation (ini, dev, mid or late-season) [m]
    aux = (0.04*(u2(i) - 2) - 0.004*(RHmin(i) - 45))*(h_max/3)^0.3;%
    Kc_max = max((1.2+aux) , (Kcb+0.05));                   %Kcb + K
    
    %dimensionless evaporation reduction coeff [0–1] Eq(8) 
    Kr = min((TEW - De_end) / (TEW - REW) , 1);
    if Kr<0;Kr=0;end;

    %fraction of the soil surface wetted by irrigation Eq(9)
    %few = min(1-fc , fw);
    %Drip irrigation
    if P(i)>=3;
        fw=1;
    elseif I(i)>0;
        fw=1;
    end
    few = min(1-fc , (1-fc)*fw);%few = min(1-fc , (1-2/3*fc)*fw);
    
    %soil evaporation coefficien Eq(5)
    Ke = min(Kr*(Kc_max - Kcb) , few*Kc_max);
    %Evaporation on day i [mm]
    E = Ke*ET0;
    %Downward drainage (percolation) Eq(12)
    DPe = max( (P(i) - RO + I(i)/fw - De_end) , 0);
    %cumulative depletion depth at the ends of days i_0 and i_1 [mm] Eq(11)
    if i<L_fin(1);
        Tew=T;
    else;
        Tew=0;
    end;
    De = max(De_end - (P(i) - RO) - I(i)/fw + E/few + Tew + DPe , 0);%max(De_end - (P(i) - RO) - I(i) + E + Tew + DPe , 0);%
%     if i<L_fin(1);
%         De = max(De-E/few+ETc , 0);ya no pq T esta incluida en Tew
%         DPe = max(DPe-ETc , 0);
%     end;
    if De>TEW; 
        De=TEW;
    end
    %De_i start (depletion at start of day) if P_i or I-i temprano en el day
    %if h_P<9 | h_I<9;           %leer hra de P & I
    %    De_i = max(De_end - (P_i - RO_i) - I_i/fw , 0);
    %end
    
    %% Water stress
    ETc = ET0*(Kcb + Ke);
    Tc = ET0*(Kcb);
    TAW = 1000.*(SWC_FC - SWC_WP)*(Zr);%TAW total available water in the root zone Eq(14)
    %Dr is root zone depletion [mm], At FC -> Dr=0 Relative        
    p = p_tab + 0.04*(5 - ETc);%ETc
     p = p_tab;
    RAW = p*TAW;
    
    %if P(i)<0.2;P(i)=0;end;
    DP = max( (P(i) - RO + I(i) - ETr - Dr_end) , 0);%ETrmes(i)
    Dr = max(Dr_end - (P(i) - RO) - I(i) - CR + ETr + DP , 0);%ETrmes(i)
%      if i<L_fin(1);
%          DP = DPe;%max(DP + I(i)/fw - I(i),0) ;
%          Dr = De;%max(Dr_end - (P(i) - RO) - I(i)/fw + E/few + Tew + DPe , 0);
%      end;
    if Dr>TAW; 
        Dr=TAW;
    end 
    %transpiration reduction factor (dependent on available soil water [0–1]) Eq(13)
    Ks = min( (TAW - Dr) / (TAW - RAW) , 1); 
    
    %Transpiration on day i [mm]
    T = Ks*Kcb*ET0;

    %Eq(3)
    Kc_act = Ks*Kcb + Ke;
    ETr = ET0*Kc_act;
    
    De_end = De;
    Dr_end = Dr;
%     if i<L_fin(1);
%         Dr_end = Dr_end+De;
%         De_end = De_end+Dr
%     end;
    ww(i,:) = [i,Kc_act,Kcb,Ks,Ke,Kr,ET0,ETr,E,T,De,DPe,TEW,REW,Dr,DP,TAW,RAW];
    %ww(i,:)=w;
%    fprintf(fileID,fmt2,w);
end
ETrmes(find(ETrmes==0)) = NaN;
das=ww(:,1); Kc=ww(:,2);Kcb=ww(:,3); Ks=ww(:,4); Ke=ww(:,5); Kr=ww(:,6);ET0=ww(:,7);ETr=ww(:,8);E=ww(:,9);T=ww(:,10);
De=ww(:,10);Dr=ww(:,15);DP=ww(:,16);TAW=ww(:,17);RAW=ww(:,18);
FAO56=ww;
%% crear un archivo .csv 
%     Table =table(das,Kc,Kcb,Ks,Ke,Kr,ET0,ETr,E,T,De,Dr,DP,TAW,RAW);
%     Table.Properties.VariableNames = {'DAS','Kc','Kcb','Ks','Ke','Kr','ET0','ETr','E','T','De','Dr','DP','TAW','RAW'};
%     writetable(Table,[path 'Results_FAO-' MET '-' nom '.csv']);
    
%% Errores ETr
error=errorET(ETrmes,ETr);

%% PLOTs
figure(3);
% plot(das,Dr,das,Ks,das,RAW,'-.',das,I,'-');%das,Kcb,'--',
% legend('Dr','Ks','RAW','Irrig')
[ax,p1,p2] = plotyy(das,Ks,das,Dr);
ylim([0 1.2]);
p1.LineWidth = 1;
%p2.LineStyle='--'
hold('on')
plot(ax(1),das,Ks_tir,'k-','LineWidth',1);
hold(ax(2));
plot(ax(2),das,RAW,'r--');
plot(ax(2),das,TAW,'r:');
bar(ax(2),das,P,'g');
bar(ax(2),das,I,'b');

legend('Ks_{FAO56}','Ks_{TIR}','Dr','RAW','TAW','P','I','Location','northoutside','Orientation','horizontal');
xlabel('DAS (Day after sowing)');
ylabel(ax(1),'Stress coefficient Ks [-]');
ylabel(ax(2),'Precipitation - Irrigation - Dr - RAW [mm]');

% 
% figure(5);
% plot(das,Ks,das,Ke,das,Kr,'-.',das,Kcb,'-');%das,Kcb,'--',
% ylim([0 1.2]);
% legend('Ks','Ke','Kr','Kcb','Location','north','Orientation','horizontal');
% xlabel('DAS (Day after sowing)');
% ylabel('Coefficient');

figure(4);
plot(das,ETr,das,T,'g-',das,E,'-',das,ETrmes,'k-^',das,ET0,'k:','LineWidth',1);
legend('ET_{FAO+LST}','T_{FAO+LST}','E_{FAO+LST}','ET_{obs}','ET_{0}','Location','north','Orientation','horizontal');
xlabel('DAS (Day after sowing)');
ylabel('ET / T / E [mm d^{-1}]');
str = sprintf('%s %.2f %s\n %s %.2f %s\n %s %.2f\n %s %.2f ','Bias =',error(1),'mm d^{-1}',...
    'RMSE =',error(3),'mm d^{-1}','R2 =',error(5),'Slope =',error(6));
ann=annotation('textbox', [0.15,0.70,0.1,0.1],'String', str, 'VerticalAlignment','middle','FontSize',12);
set(gca,'fontsize',12,'FontWeight','bold');

% figure;
% plot(das,Kcb,das,Kc);%das,Kcb,'--',
% ylim([0 1.3]);
% legend('Kcb','Kc','Location','north','Orientation','horizontal');
% xlabel('DAS (Day after sowing)');
% ylabel('Coefficient');

% saveas(figure(1), [path 'Ks-Dr-RAW_',MET,'.jpg'], 'jpg');
% saveas(figure(2), [path 'Ks-Ke-Kr_',MET,'.jpg'], 'jpg');
% saveas(figure(3), [path 'ET-T-E_',MET,'.jpg'], 'jpg');
% saveas(figure(4), [path 'Kcb-Kc_',MET,'.jpg'], 'jpg');
% fclose('all');
'listo'
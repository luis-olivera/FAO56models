%FAO-56 ....Referenced to Allen (2000) - Parameters for Wheat Whinter 
%NDVI-based
%Leer datos meteo e in-situ
clear all;
 clc;
  close all;
  
  manip='R3_Gravitaire_2015-2016';
  root='D:\CESBIO\Region\Maroc\Area\R3\Insitu\';
  path=[root 'Results' manip '\'];
  MET={'Local' 'NoCal' 'NDVI'}; mm=3;
  p_met={'p_cte' 'p_ETc' 'p_ETr'}; pp=1;
  EB='EBsolveg\TvminTa\'%'EBsolveg\'%''%
  
alpha=[0.070,0.100,0.124];
z0m=[0.0005,0.001];
rss={'_rss' ''};
Tdat={'' 'LSTcor_'};
partition='TVDI_fc'%'2_Zones'%'TVDIz1z3_v2'%'TVDIz1z3'%
Fveget='fc'%'fvg'%
alb_veg='_albvg0.20';%''

for tt=2:numel(Tdat);
for rr=2:numel(rss);
    for aa=2:numel(alpha);
    for zz=2:numel(z0m);
        in=['TvTs_' Fveget char(rss(rr)) '\' partition '\' char(Tdat(tt)) 'alb' ...
            num2str(alpha(aa),'%.3f') '_emis0.957_z0m' num2str(z0m(zz),'%.4f') alb_veg '\'];%'Ks-Ke_TvTs_fc_005\';
        out=['SWC_FC\' char(EB) 'Ks-Kr_' in];%
        [status,msg]=mkdir([path out]);
        
          load meteobloc123.txt % Datos FIELD 2 Er-Raki 2007
            M=meteobloc123;
          nj=length(M(:,2));
          jour=M(:,2);  Rs=M(:,3);  Tmin=M(:,4); Tmax=M(:,5);  RHmin=M(:,7);   RHmax=M(:,8); uz=M(:,9);
          h=M(:,10);Pp=M(:,11); irrig=M(:,12);NDVI=M(:,13);Rnmes=M(:,16);Tsmes=M(:,17);Fc=M(:,18);
           ETrmes=M(:,15);RH=(RHmin+RHmax)/2;Tsmes=M(:,19);Ta=M(:,20);

        Hra_obj = {'1000','1030','1100','1130','1200','1230','1300','1330','1400', 'mean'};
        for hr=1:numel(Hra_obj);
        % 
        %     MM=load([path 'meteobloc123_' char(Hra_obj(h)) '.txt'])
        %     %doy[i], rg[i], ta[i], ua[i], rha[i],LST[i]
        %     jj=MM(:1); Rs30=MM(:,2); ta30=MM(:,3); ua30=MM(:,4); rha30=MM(:,5); LST=MM(:,6);
        if hr<numel(Hra_obj);
            Tend=load([path char(EB) in 'TsTv_Tends_EB_mo_' num2str(cell2mat(Hra_obj(hr))) '.txt']);
            %doy, Tsmin_eb, Tsmax_eb, Tvmin_eb, Tvmax_eb, Ts, Tv
            Ts_min=Tend(:,2);
            Ts_max=Tend(:,3);
            Tv_min=Tend(:,4);
            Tv_max=Tend(:,5);
            Ts=Tend(:,6);
            Tv=Tend(:,7);
            Z=Tend(:,8);

            N=load([root 'Meteo_2003_ble\meteobloc123_' num2str(cell2mat(Hra_obj(hr))) '.txt']);
            %doy[i], rg[i], ta[i], ua[i], rha[i],LST[i]
            Ta_ins=N(:,3)-273.16;
            Ts_ins=N(:,6)-273.16;
            rha=N(:,5);
            e_s = 0.6108*exp(17.27*Ta_ins./(Ta_ins+237.3));
            VDP = e_s.*(1 - rha/100);%(e_s-e_a);%e_a = e_s*rha/100.;

            z=6;    %Altura de medicion
            LAT=31.40;
            u2 = uz*(4.87/(log(67.8*z-5.42))); %uz:6m
            G = 0;
            %infitration [mm] - irrigation depth on day i that infiltrates the soil
            I = irrig;    % 0;
            P = Pp;       %0;
            % h_P = 9;    %Hra del evento Pp
            % h_I = 9;    %Hra del evento I

            %%%Parameters
            Alt = 550;      %Altitud
            Ze = 0.10;      %depth of the surface soil layer that is subject to drying by way of evaporation [0.10–0.15 m]
            Zr_max = 0.52;  %0.5-0.6%1.5;       %effective rooting depth [m] (Zr = [Ze-Zr])
            fw = 1; %inicio0.35;  %0.3-0.4:trickle | average fraction of soil surface wetted by Irrig or Pp [0.01–1] TABLE 20
            p_tab = 0.55;   %fraction of TAW that a crop can extract from the RZ without suffering water stress
            Kcb_ini_tab = 0.15;  %[0.15-0.5] for less than 10% ground cover and for  during the dormant, winter period,..
                                   %if the vegetation fully covers the ground, but conditions are nonfrozen.
            Kcb_mid_tab = 1.1;  
            Kcb_end_tab = 0.23;  %[0.15-0.3] The higher value is for hand-harvested crops.
            Kc_min = Kcb_ini_tab;
            Kc_max = max(1.2 , Kcb_mid_tab+0.05);

            if char(MET(mm))=='Local'; Kcb_mid_tab = 0.9;end

            %% calibrer
            %Table 19. Typical soil water characteristics for different soil types 
            %(Ej:LOAM) -> Valeur moyen
            SWC_0=0.27
            SWC_FC =0.37;  %[0.3-0.37]-->site soil texture(Allen) [0.2-0.3]Soil Water Content at Field capacity [m3 m-3]
            SWC_WP =0.17;  %[0.17-0.24]-->site soil texture(Allen) [0.07-0.17]Soil Water Content at wilting point [m3 m-3]
            REW = 9;       %[8-9]Readily Evaporable Water [mm] -->a calibrer

            %Transpiration from the exposed and wetted fraction of the soil surface layer on day i [mm]
            Tew = 0;
            %Runoff was computed using the USDA curve number procedure
            RO = 0;
            %Capillary rise if Water table > Zr+1
            CR = 0;

            %% Initializer
            %TEW (total evaporable water) Eq(7)
            TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze;
            De_end = 1000.*(SWC_FC - 0.5*SWC_0)*Ze;%TEW;  %following >Pp or I [0,TEW] 0<Dr<TEW --> Dr=0 at FC ...
                                                    %| Dr=TEW No water
            % De_end = TEW;
            %medir SWC a condicion inicial
            %TAW total available water in the root zone Eq(14)
            % TAW = 1000.*(SWC_FC - SWC_WP)*Zr;
            Dr_end = 1000.*(SWC_FC - SWC_0)*Ze;  %following >Pp or I [0,TAW] 0<Dr<TAW --> Dr=0 at FC   | Dr=TAW at WP
            % Dr_end = TAW;
            %Dr_end = 1000*(SWC_FC - SWC)*Ze; %Ze=Zr; %Midiendo SWC=0.27?
            ETr = 0;
            T = 0;
            G = 0;

            h_max = max(h); %1;  %Eq 4 Kcb_mid :mean plant height during the midseason period [m]

            NDVImax=0.93;%max(NDVI);%0.93;%Er-Raki 2007 (segun datos 0.71)
            NDVImin=min(NDVI);%0.14;%Er-Raki 2007
            %fc is the average fraction of soil surface covered by vegetation 
            fv = (NDVI - NDVImin)/(NDVImax - NDVImin);              %Gutman and Ignatov (1998)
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

            ww=zeros(nj,20);
            for i=1:nj;

                Rn_FAO=Rn(Tmax(i),Tmin(i),RH(i),Rs(i),jour(i),LAT,Alt);
                ET0 = ETO(Ta(i),Tmax(i),Tmin(i),RH(i),u2(i),Rn_FAO,G,Alt);

                if i<L_fin(1);
                    %h=0;
                    Kcb = Kcb_ini_tab;%Kcb_ini;
                    Zr = Ze;
                    h_max = max(h(i:L_fin(1)));
            %         TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze*sqrt(ET0/5);
            %         TAW = TEW;%TAW total available water in the root zone Eq(14)
                  elseif i>L_fin(1) & i<=L_fin(2);
                     %h = ((d - L_fin(1))/L_dev)*h_max;
                     Kcb = Kcb_ini_tab + ((i - L_fin(1))/L_dev)*(Kcb_mid - Kcb_ini_tab);
                     Zr = Ze + ((i - L_fin(1))/L_dev)*(Zr_max-Ze);
                     h_max = max(h(L_fin(1):L_fin(2)));    
            %          TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze;
            %         TAW = 1000.*(SWC_FC - SWC_WP)*(Zr);%TAW total available water in the root zone Eq(14)
                  elseif i>L_fin(2) & i<=L_fin(3);
                     %h=h_max
                     Kcb = Kcb_fix(Kcb_mid_tab,u2,RHmin,i,i,h(i));%Kcb_mid;
                     Zr = Zr_max;
                     h_max = max(h(L_fin(2):L_fin(3)));
            %          TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze;
            %         TAW = 1000.*(SWC_FC - SWC_WP)*(Zr);%TAW total available water in the root zone Eq(14)
                  elseif i>L_fin(3);
                     %h=h_max;          
                     Kcb = Kcb_mid + ((i - L_fin(3))/L_end)*(Kcb_end - Kcb_mid);
                     Zr = Zr_max;
                     h_max = max(h(L_fin(3):L_fin(4)));
            %          TEW = 1000.*(SWC_FC - 0.5*SWC_WP)*Ze;
            %         TAW = 1000.*(SWC_FC - SWC_WP)*(Zr);%TAW total available water in the root zone Eq(14)
                end

            %     Kcb = 1.07*(1 - ((NDVImax - NDVI(i))/(NDVImax - NDVImin))^(0.84/0.54) );

                if char(MET(mm))=='NoCal';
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
                %Kc_max = max(Kcb_mid(1.2,u2,RHmin,d,d,h) , (Kcb+0.05) );

                %dimensionless evaporation reduction coeff [0–1] Eq(8) 
                Kr = min((TEW - De_end) / (TEW - REW) , 1);

                SEE = min((Ts_max(i) - Ts(i))/(Ts_max(i) - Ts_min(i)), 1, 'includenan');
                SEE = max(SEE, 0, 'includenan');
                Kr = SEE;
                if Kr<0;Kr=0;end;

                %fraction of the soil surface wetted by irrigation Eq(9)
                %few = min(1-fc , fw);
                %Drip irrigation
                if Pp(i)>=3;
                    fw=1;
                elseif I(i)>0;
                    fw=1;
                end
                few = min(1-fc , (1-fc)*fw);%few = min(1-fc , (1-2/3*fc)*fw);????

                %soil evaporation coefficien Eq(5)
                Ke = min(Kr*(Kc_max - Kcb) , few*Kc_max,'includenan');

                %Evaporation on day i [mm]
                E = Ke*ET0;

                %Downward drainage (percolation) Eq(12)
                DPe = max( (P(i) - RO + I(i)/fw - De_end) , 0);
                %cumulative depletion depth at the ends of days i_0 and i_1 [mm] Eq(11)
                % -->Function
                if i<L_fin(1);
                    Tew=T;
                else;
                    Tew=0;
                end;
                De = max(De_end - (P(i) - RO) - I(i)/fw + E/few + Tew + DPe , 0);
                %max(De_end - (P(i) - RO) - I(i) + E + Tew + DPe , 0);%
            %     if i<L_fin(1);
            %         De = max(De-E/few+ETr , 0);
            %         DPe = max(DPe-ETr , 0);
            %     end;
                % -> determinar De_end a partir de Kr
                if Kr<1;
                    De = TEW*(1 - Kr) + Kr*REW;
                end
        %% Water stress
                ETc = ET0*(Kcb + Ke);
                TAW = 1000.*(SWC_FC - SWC_WP)*(Zr);%TAW total available water in the root zone Eq(14)        
                if char(p_met(pp))=='p_cte';
                    p = p_tab;
                elseif char(p_met(pp))=='p_ETc';
                    p = p_tab + 0.04*(5 - ETc);
                elseif char(p_met(pp))=='p_ETr';
                    p = p_tab + 0.04*(5 - ETr);
                end
                RAW = p*TAW;

                if P(i)<0.2;
                    P(i)=0;
                end;

                DP = max( (P(i) - RO + I(i) - ETr - Dr_end) , 0);%ETrmes(i)
                Dr = max(Dr_end - (P(i) - RO) - I(i) - CR + ETr + DP , 0);%ETc(i) o ETr(i-1)??
            %      if i<L_fin(1);
            %          DP = max(DP + I(i)/fw - I(i),0) ;
            %          Dr = max(Dr_end - (P(i) - RO) - I(i)/fw + E/few + Tew + DPe , 0);
            %      end;
                if Dr>TAW; 
                    Dr=TAW;
                end 
                %transpiration reduction factor (dependent on available soil water [0–1]) Eq(13)
                Ks = min( (TAW - Dr) / (TAW - RAW) , 1); 

                Ks = min((Tv_max(i) - Tv(i))/(Tv_max(i) - Tv_min(i)), 1, 'includenan');
                Ks = max(Ks, 0, 'includenan');
                %if fc<0.05;Ks=0;end;
                if Ks<1;
                    Dr = TAW*(1 - Ks) + Ks*RAW;
                end
                if Ks==1;
                    Dr = min(RAW,Dr);
                end
                %Transpiration on day i [mm]
                T = Ks*Kcb*ET0;

                %Eq(3)
                Kc = Ks*Kcb + Ke;
                ETr = ET0*Kc;

                De_end = De;
                Dr_end = Dr;
            %     if i<L_fin(1);
            %         Dr_end = Dr_end+De;
            %         De_end = De_end+Dr
            %     end;
                w = [i,Kc,Kcb,Ks,Ke,Kr,ET0,ETr,E,T,De,DPe,TEW,REW,Dr,DP,TAW,RAW];
                ww(i,:)=[w,fc,p];
        %         fprintf(fileID,fmt2,w);

            end
            ETrmes=M(:,15);
            ETrmes(find(ETrmes==0)) = NaN;
            das=ww(:,1); Kc=ww(:,2); Kcb=ww(:,3); Ks=ww(:,4); Ke=ww(:,5); Kr=ww(:,6);ET0=ww(:,7);ETr=ww(:,8);E=ww(:,9);
            T=ww(:,10);De=ww(:,11);I=M(:,12);Dr=ww(:,15);TAW=ww(:,17);RAW=ww(:,18);fc=ww(:,19);p=ww(:,20);
            Tsmes=M(:,19);Ta=M(:,20);Tmin=M(:,4); Tmax=M(:,5);Rnmes=M(:,16);Rs=M(:,3);
            Tsmes(Tsmes==0)=NaN;
            Ks_mean(:,hr)=Ks;
            Ke_mean(:,hr)=Ke;
            Kr_mean(:,hr)=Kr;
            Kc_mean(:,hr)=Kc;
            Z_all(:,hr)=Z;

            Ta_ins_all(:,hr)=Ta_ins;    
            Ts_ins_all(:,hr)=Ts_ins;
            VDP_all(:,hr)=VDP;
        else;
        %%Valores medios 11-14
            Ks=mean(Ks_mean,2,'omitnan');
            Ke=mean(Ke_mean,2,'omitnan');
            Kr=mean(Kr_mean,2,'omitnan');
            Kc=mean(Kc_mean,2,'omitnan');

            Ks_std=std(Ks_mean,0,2,'omitnan');
            Ke_std=std(Ke_mean,0,2,'omitnan');
            Kr_std=std(Kr_mean,0,2,'omitnan');
            Kc_std=std(Kc_mean,0,2,'omitnan');

            Z = mode(Z_all,2);
            E = Ke.*ET0;
            T = Ks.*Kcb.*ET0;
            Kc = Ks.*Kcb + Ke;
            ETr = ET0.*(Ks.*Kcb + Ke);

            De = TEW*(1 - Kr) + Kr*REW;

            ETc = ET0.*(Kcb + Ke);
            p = p_tab + 0.04*(5 - ETc);
            %p = p_tab;
            RAW = p.*TAW;
            Dr = TAW.*(1 - Ks) + Ks.*RAW;

            Ta_ins = mean(Ta_ins_all,2,'omitnan');    
            Ts_ins = mean(Ts_ins_all,2,'omitnan'); 
            VDP = mean(VDP_all,2,'omitnan');
        end
            %% crear un archivo .csv 
            Table =table(das,Kc,Kcb,Ks,Ke,Kr,ET0,ETr,E,T,De,Dr,TAW,RAW);
            Table.Properties.VariableNames = {'DAS','Kc','Kcb','Ks','Ke','Kr','ET0','ETr','E','T','De','Dr','TAW','RAW'};
            writetable(Table,[path out 'Results_FAO-' char(MET(mm)) '-Tend_' num2str(cell2mat(Hra_obj(hr))) '.csv']);
            %% errores y Graficar
            error=errorET(ETrmes,ETr);%[bias sigma RMSE Ef]
            error_all(:,hr)=error

            figure(1);
            % plot(das,Dr,das,Ks,das,RAW,'-.',das,I,'-');%das,Kcb,'--',
            % legend('Dr','Ks','RAW','Irrig')
            [ax,p1,p2] = plotyy(das,Ks,das,Dr);
            ylim([0 1.2]);
            hold(ax(2));
            plot(ax(2),das,RAW,'k--');
            plot(ax(2),das,TAW,'k:');
            bar(ax(2),das,P,'g');
            bar(ax(2),das,I,'b');

            ylim(ax(2),[0 100]);%[0 round(12*(max(Dr))/100)*10]
            ylabel(ax(1),'Stress coefficient Ks [-]');
            ylabel(ax(2),'Precipitation + Irrigation (mm)');
            xlabel(ax(2),'Das') ;
            %p1.LineWidth = 2;
            legend('Ks','Dr','RAW','TAW','P','I','Location','north','Orientation','horizontal');
            hold('off');

            figure(2);
            plot(das,ETr,das,T,'g-',das,E,'-',das,ETrmes,'k-^',das,ET0,'k:','LineWidth',1);
            legend('ET_{LST}','T_{LST}','E_{LST}','ET_{obs}','ET_{0}','Location','north','Orientation','horizontal');
            xlabel('DAS (Day after sowing)');
            ylabel('ET / T / E [mm d^{-1}]');
            str = sprintf('%s %.2f %s\n %s %.2f %s\n %s %.2f\n %s %.2f ','Bias =',error(1),'mm d^{-1}',...
                'RMSE =',error(3),'mm d^{-1}','R^2 =',error(5),'Slope =',error(6));
            ann=annotation('textbox', [0.15,0.70,0.1,0.1],'String', str, 'VerticalAlignment','middle','FontSize',12);
            set(gca,'fontsize',12,'FontWeight','bold');
            hold('off');
            
            figure(3);
            plot(das,Kcb,das,Kc,'LineWidth', 1);%das,Kcb,'--',
            ylim([0 1.3]);
            legend('Kcb','Kc','Location','north','Orientation','horizontal');
            xlabel('DAS (Day after sowing)');
            ylabel('Coefficient');

            figure(4);
            [ax,p1,p2] = plotyy(das,Ke,das,De);
            ylim([0 1.2]);
            hold(ax(1));
            plot(ax(1),das,Kr,'b-.');
            p1.LineWidth = 1;
            hold(ax(2));
            plot(ax(2),[das(1),das(numel(das))],[REW,REW],'k--');
            plot(ax(2),[das(1),das(numel(das))],[TEW,TEW],'k:');
            bar(ax(2),das,P,'g');
            bar(ax(2),das,I,'b');
            p2.LineWidth = 1;
            ylim(ax(2),[0 40]);%[0 round(12*(max(Dr))/100)*10]
            ylabel(ax(1),'Evaporation coefficient Ke - Kr [-]');
            ylabel(ax(2),'Precipitation + Irrigation (mm)');
            xlabel(ax(2),'Das') ;
            legend('Ke','Kr','De','REW','TEW','P','I','Location','north','Orientation','horizontal');
            hold('off');

            figure(5);
            [ax,p1,p2] = plotyy(das,Kr,das,Ts);
            ylim([0 1.2]);
            p2.LineWidth = 1.5;
        %     hold(ax(1));
        %     plot(ax(1),das,Kr,'b-.');
            hold(ax(2));
            plot(ax(2),das,Ts_max,'r-');
            plot(ax(2),das,Ts_min,'g-');
            p2.LineWidth = 1;
            ylim(ax(2),[280 340]);%[0 round(12*(max(Dr))/100)*10]
            ylabel(ax(1),'Evaporation coefficient Ke - Kr (-)');
            ylabel(ax(2),'Soil Temperature (K)');
            xlabel(ax(2),'Das') ;
            legend('Kr','Ts','Ts_{max}','Ts_{min}','Location','north','Orientation','horizontal');
            hold('off');

            figure(6);
            [ax,p1,p2] = plotyy(das,Ks,das,Tv);
            ylim([0 1.2]);
            p2.LineWidth = 1.5;
            hold(ax(2));
            plot(ax(2),das,Tv_max,'r-');
            plot(ax(2),das,Tv_min,'g-');

            ylim(ax(2),[280 340]);%[0 round(12*(max(Dr))/100)*10]
            ylabel(ax(1),'Stress coefficient Ks (-)');
            ylabel(ax(2),'Vegetation Temperature (K)');
            xlabel(ax(2),'Das') ;
            legend('Ks','Tv','Tv_{max}','Tv_{min}','Location','north','Orientation','horizontal');
            hold('off');

            figure(7);
            [ax,p1,p2] = plotyy(das,Z,das,P,'plot','bar');
            ylim([0 5]);
            hold(ax(2));
            bar(ax(2),das,P,'g');
            bar(ax(2),das,I,'b');

            ylabel(ax(1),'Zone in the LST - fc polygon');
            ylabel(ax(2),'Precipitation + Irrigation (mm)');
            xlabel(ax(2),'Das') ;
            %p1.LineWidth = 2;
            legend('Z1: E-control, Z2: Mix unstressed, Z3: T-control, Z4: Mix stressed','P','I',...
                'Location','north','Orientation','horizontal');
            hold('off');

        %     figure(8);
        %     [ax,p1,p2] = plotyy(das,Ks,das,Ta_ins);
        %     ylim([0 1.2]);
        %     hold(ax(2));
        %     plot(ax(2),das,(Ts_ins - Ta_ins),'r--');
        %     bar(ax(2),das,P,'g');
        %     bar(ax(2),das,I,'b');
        % 
        %     ylim(ax(2),[0 40]);%[0 round(12*(max(Dr))/100)*10]
        %     ylabel(ax(1),'Stress coefficient Ks [-]');
        %     ylabel(ax(2),'Pp + I (mm) / Temperature (°C)');
        %     xlabel(ax(2),'Das') ;
        %     %p1.LineWidth = 2;
        %     legend('Ks','Ta','Ts - Ta','P','I','Location','north','Orientation','horizontal');
        %     hold('off');
        %     
        %     figure(9);
        %     [ax,p1,p2] = plotyy(das,Ks,das,VDP);
        %     ylim([0 1.2]);
        %     ylim(ax(2),[0 6]);%[0 round(12*(max(Dr))/100)*10]
        %     ylabel(ax(1),'Stress coefficient Ks [-]');
        %     ylabel(ax(2),'VDP [kPa]');
        %     xlabel(ax(2),'Das') ;
        %     legend('Ks','VDP','Location','north','Orientation','horizontal');
        %     hold('off');
        % % 
        % %     figure(8);
        % %     plot((Ts_ins - Ta_ins),Ks,'ro');
        % %     ylabel('Stress coefficient Ks [-]');
        % %     xlabel('T_{surf} - T_a');
        % %     
        % %     figure(9);
        % %     plot(VDP,Ks,'ro');
        % %     ylabel('Stress coefficient Ks [-]');
        % %     xlabel('VDP') ;
        % %     
        % %     Tx=ET0.*Kcb;
        % %     figure(10);
        % %     plot(Tx(fc>0.1),Ks(fc>0.1),'ro','MarkerFace','r');
        % %     hold('on');
        % %     plot(Tx(fc<=0.1),Ks(fc<=0.1),'bo');
        % %     plot(ET0,Ks,'ko');
        % %     hold('off');
        % %     ylabel('Stress coefficient Ks [-]');
        % %     xlabel('ET0 - ET0.Kcb [mm]') ;
        % %     legend('ET0.Kcb','ET0.Kcb_{fc<0.1}','ET0', 'Location','southeast','Orientation','horizontal');
        % %     
        % %     figure(11)
        % %     plot(p,Ks,'ro');
        % %     ylabel('Stress coefficient Ks [-]');
        % %     xlabel('Fraction p') ;

        saveas(figure(1), [path out 'Ks-Dr-RAW_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
        saveas(figure(2), [path out 'ET-T-E_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
        saveas(figure(3), [path out 'Kcb-Kc_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
        saveas(figure(4), [path out 'Ke-De-REW_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
        saveas(figure(5), [path out 'Ke-Ts_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
        saveas(figure(6), [path out 'Ks-Tv_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
        saveas(figure(7), [path out 'Zone_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
%     saveas(figure(8), [path 'Ks_Ts-Ta_disp_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
%     saveas(figure(9), [path 'Ks_VDP_disp_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
%     saveas(figure(10), [path 'Ks_ET0.kcb_disp_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg')
%     saveas(figure(11), [path 'Ks_p_disp_',char(MET(mm)),'-Tend_vegt_' num2str(cell2mat(Hra_obj(hr))) '.jpg'], 'jpg');
           delete(ann)
             fclose('all');
        end
        error_met(:,:,tt,rr,aa)=error_all(:,:)
        
    end
    end
end
end
error_met=round(error_met,3);
[status,msg]=mkdir([path 'SWC_FC\Errores' partition '\']);
error={'Bias','Sigma','RMSE','Effic','R2','Slope'};
for i=1:6;
    Table =array2table([error_met(i,:,1,1,1)',error_met(i,:,1,1,2)',...
        error_met(i,:,1,2,1)',error_met(i,:,1,2,2)',error_met(i,:,2,1,1)',error_met(i,:,2,1,2)',...
        error_met(i,:,2,2,1)',error_met(i,:,2,2,2)']);
    Table.Properties.VariableNames = {'Tb_rss_alb070','Tb_rss_alb124','Tb_s92_alb070','Tb_s92_alb124'...
        'LST_rss_alb070','LST_rss_alb124','LST_s92_alb070','LST_s92_alb124'};
    Table.Properties.RowNames=Hra_obj;
    writetable(Table,[path 'SWC_FC\Errores' partition '\Errores_ETr_' char(error(i)) '_TVDIz1z3_z0m' ...
        num2str(z0m(zz)) '_' Fveget '.csv'],... %'_fvg.csv'],...
        'WriteRowNames',1);
    close('all')
end
    
'listo'
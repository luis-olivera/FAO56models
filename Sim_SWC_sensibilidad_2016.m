%% Simula RZSM/SSM con FAO-2Kc con Irrigation a partir de Ks/Kr termico
% Sensbilidad segun frecuencia temporal de input (LST/NDVI)
% Irrigation a partir de Water Balance: RZSM y ET termicos (1st guess) y Pp
% Simulacion para diferentes parametros en Tend (alpha,rss,z0mLST/Tb)
% Version un poco mejorada a partir de Sim_SWC_ksTIRyFAO.m (en fechas de apports d'eau)
clear all;
clc;
close all;

manip='R3_Gravitaire_2015-2016';
root='D:\CESBIO\Region\Maroc\Area\R3\Insitu\';
path=[root 'Results' manip '\'];
EB='EBsolveg\TvminTa\';%'EBsolveg\'%;'';%

dia_irrig = {'Date_ini' 'Date_fin' 'Date_mean'};
alpha=[0.070,0.100,0.124];
z0m=[0.0005,0.001];
rss={'_rss' ''};
Tdat={'' 'LSTcor_'};
partition='TVDI_fc';%'2_Zones';%'TVDIz1z3_v2'%'TVDIz1z3'%
Fveget='fc';%'fvg'%
alb_veg='_albvg0.20';%''

MET='NDVI';%'NoCal';%'Local';%
Ks_seuil=0.95;              %Ks sobre el cul es considerado sin estress (donde corregir SWC)
Delta_swc_seuil = 0.02;     %Delta de SWC sobre el cual existe un aporte de agua significativo
Fc_seuil_Kr = 0.1;          %Seuil bajo el cual considerar Kr en vez de Ks

Zr_delta=0;
Zr_0=0.1;
Zr_max=0.52;
SWC_FC =0.37;
SWC_WP =0.17;
SWC_0=0.315;%0.27;

M_=load([root 'Meteo_2003_ble\meteobloc123.txt']);
nj=length(M_(:,2));
jour=M_(:,2);  Rs=M_(:,3);  Tmin=M_(:,4); Tmax=M_(:,5);  RHmin=M_(:,7);   RHmax=M_(:,8); uz=M_(:,9);
h=M_(:,10);P=M_(:,11); I=M_(:,12);NDVI=M_(:,13);Rnmes=M_(:,16);Tsmes=M_(:,17);Fc=M_(:,18);
ETrmes=M_(:,15);RH=(RHmin+RHmax)/2;Ts=M_(:,19);Ta=M_(:,20);
ETrmes(ETrmes==0) = nan;
j_obs=jour(isfinite(ETrmes))-jour(1)+1;
Itot=69.8;%Irrig real - DP de FAO_NoCal

SWCobs=readtable([root 'R3_Gravitaire_2002-2003\humidité_sol_B123.csv']);
SWCr=SWCobs.teta_r_;
SWCs=mean([SWCobs.teta_5cm_,SWCobs.teta_10cm_],2,'includenan');

for ii=2:numel(dia_irrig)-1;
[status,msg]=mkdir([path 'SWC_FC\Sensibilidad' partition '\' char(EB) char(dia_irrig(ii))]); 

for zz=2:numel(z0m);%
for tt=2:numel(Tdat);%
for rr=2:numel(rss);
for aa=2:numel(alpha);
    in_T=['TvTs_' Fveget char(rss(rr)) '\' partition '\' char(Tdat(tt)) 'alb' num2str(alpha(aa),'%.3f')...
               '_emis0.957_z0m' num2str(z0m(zz),'%.4f') alb_veg '\'];%'Ks-Ke_TvTs_fc_005\';
    in=['SWC_FC\' char(EB) 'Ks-Kr_' in_T];

    M=readtable([path in 'Results_FAO-NoCal-Tend_mean.csv']);
    N=readtable([path in 'Lissage\Ks_ETr_cor_deltaT_1.csv']);
    das=M.DAS;
    Zr=M.TAW/(1000*(SWC_FC-SWC_WP));
    p=0.55;
    
    %% Usar Kr para la simulacion cuando Fc<Fc_seuil
    M.Ks(Fc<Fc_seuil_Kr) = M.Kr(Fc<Fc_seuil_Kr);
    
    pix=(find(isfinite(M.Ks) ==0));
    if isnan(M.Ks(end));pix(end)=[];end
    M.Ks(pix)=(M.Ks(pix-1) + M.Ks(pix+1))/2;
    M.ETr(pix)=(M.Ks(pix-1) + M.ETr(pix+1))/2;
    
    
for dd=1:16;
  for di=1:dd;%para cambiar el dia de inicio
    frec=di:dd:numel(M.DAS);%+21;    elim=numel(pix(pix>das(end)));
    das=M.DAS(frec);
    Ks=M.Ks(frec);
    ETr=M.ETr(frec);
    % si frec de 1 dia usar Lissage
    if dd<=1; 
        Ks=N.Ks(frec);
        ETr=N.ETr(frec);
        Kr=N.Kr(frec);
        Ks(Fc<Fc_seuil_Kr) = Kr(Fc<Fc_seuil_Kr);
    end;
    Zr_f=Zr(frec);
    Pp=zeros(numel(das),1);
    for i=1:numel(das)-1;
        Pp(i,1)=sum(P(das(i):das(i+1)-1));
    end
    Pp(numel(das),1)=sum(P(das(end):M.DAS(end)));
    pix_obs=frec(isfinite(ETrmes(frec))==1);
    SWC = SWC_WP + Ks.*(1 - p).*(SWC_FC - SWC_WP);
    SWC_nor = SWC;
    
    %% corregir la SWC (Ks,p) para periodos con Ks=1 a partir de ETr acumulado
    SWC = Corriger_SWC_Ks1(SWC, Ks, ETr, Pp, Zr_f, SWC_FC, Ks_seuil,dd);
    
    %% FECHAS de aportes de agua significante con DELTA SWC>=0.02 --> I
    [ date_PI_i, date_PI_f, jPI ] = Dates_apport_eau( SWC, Delta_swc_seuil);
    
    %% SWCmax, SWCmin y Pp acumulada en eventos de aportes de agua P+I
    [ SWCmax, SWCmin, Ppacc ] = SWCmaxmin_event_Pacc( SWC, Pp, date_PI_i, date_PI_f );
    
    %% aportes de agua para cada evento de P+I a partir de diferencia SWC(max-min)
    [ Isim_f, I_add, mm_add ] = Apport_eau( SWCmin, SWCmax, ETr, Ppacc, Zr_f, date_PI_i, date_PI_f, dd );
    Apport=[sum(M_(:,11));sum(I);sum(Isim_f)];
    Pp=M_(:,11);
    Isim=((1:numel(Pp))*0)';
    if strcmp(char(dia_irrig(ii)) , 'Date_ini');
        Isim(das(date_PI_i))=Isim_f;                            %DIA INICIAL
    elseif strcmp(char(dia_irrig(ii)) , 'Date_fin');
        Isim(das(date_PI_f))=Isim_f;                            %DIA FINAL
    else
        Isim(round(mean(das([date_PI_f; date_PI_i]))))=Isim_f;  %DIA PROMEDIO
    end
    %% Simular FAO56 con I simulada
    ww=FAO56(jour,Rs,Ta,Tmin,Tmax,RHmin,RHmax,uz,Pp,Isim,h,NDVI,Fc,ETrmes,6,SWC_FC,SWC_WP,SWC_0,Zr_0,Zr_max,MET,M.Ks);

    %% Corregir aportes de agua con Drenaje de los dias de Isim (si hay drenaje supone que Isim fue SOBREestimado)
    DP=ww(:,16);
    if sum(DP(Isim>0 & DP>0))>0;
        close all
        Isim(Isim>0 & DP>0)=Isim(Isim>0 & DP>0) - DP(Isim>0 & DP>0);
        ww=FAO56(jour,Rs,Ta,Tmin,Tmax,RHmin,RHmax,uz,Pp,Isim,h,NDVI,Fc,ETrmes,6,SWC_FC,SWC_WP,SWC_0,Zr_0,Zr_max,MET,M.Ks);
        Apport=[sum(M_(:,11));sum(I);sum(Isim)];
    end
    
%     saveas(figure(3), [path 'Sensibilidad\Ks-Dr-RAW_' char(rss(rr)) '_' char(Tdat(tt)) 'alb' num2str(alpha(aa)) ...
%         '_z0m' num2str(z0m(zz)) '.jpg'], 'jpg');
    saveas(figure(4), [path 'SWC_FC\Sensibilidad' partition '\' char(EB) char(dia_irrig(ii)) '\ET_' char(rss(rr))...
        '_' char(Tdat(tt)) 'alb' num2str(alpha(aa)) '_z0m' num2str(z0m(zz)) '_' num2str(dd) ... 
        'days_' num2str(di) '.jpg'], 'jpg');

    %% RZSM
    Dr_fao=ww(:,15);
    TAW_fao=ww(:,17);
    SWC_fao = SWC_WP + (1 - Dr_fao./TAW_fao)*(SWC_FC - SWC_WP);
    %% SSM
    De_fao=ww(:,11);
    TEW_fao=ww(:,13);
    SSM_fao = SWC_WP + (1 - De_fao./TEW_fao)*(SWC_FC - SWC_WP);
    SSM_fao(1:40)=SWC_fao(1:40);
    SSM_fao_ = 0.5*SWC_WP + (1 - De_fao./TEW_fao)*(SWC_FC - 0.5*SWC_WP);
    
    %% PLOT SWCs, Pp, I
    [ax,p1,p2] = Plot_SWCs_I_P( das, M.DAS, SWC_nor, SWC, SWC_fao, SWCr , I, Isim, P, jPI, Apport);     
    saveas(figure(1), [path 'SWC_FC\Sensibilidad' partition '\' char(EB) char(dia_irrig(ii)) '\SWCs_' char(rss(rr)) ...
        '_' char(Tdat(tt)) 'alb' num2str(alpha(aa)) '_z0m' num2str(z0m(zz)) '_' num2str(dd) ...
        'days_' num2str(di) '.jpg'], 'jpg');

    %% errrores por frecuencia de dias
    
    ET_fao=ww(:,8);
    error_ET_tir(:,dd,di)=errorET(ETrmes(frec),M.ETr(frec));
    error_ET_fao(:,dd,di)=errorET(ETrmes,ET_fao);
    error_SWC_fao(:,dd,di)=errorET(SWCr,SWC_fao);
    error_SWC_tir(:,dd,di)=errorET(SWCr(frec),SWC);
    error_SSM_fao(:,dd,di)=errorET(SWCs,SSM_fao);
    error_irrig(:,dd,di)=[sum(Isim),sum(Isim)-Itot,abs(sum(Isim)-Itot),numel(find(Isim>0))]-1;
    %[Total, Dif Total, absDif, Nro eventos]
    
    %% Scatter SWCobs - SWC_(fao,tir)
    [ plot ] = Scatter_fao_tir( SWCr, SWC, SWC_fao, frec, error_SWC_tir, error_SWC_fao, dd, di );
    saveas(figure(2), [path 'SWC_FC\Sensibilidad' partition '\' char(EB) char(dia_irrig(ii)) '\SWC_tir_fao_'...
        char(rss(rr)) '_' char(Tdat(tt)) 'alb' num2str(alpha(aa)) '_z0m' num2str(z0m(zz)) ...
        '_' num2str(dd) 'days_' num2str(di) '.jpg'], 'jpg');
    
    %% Close
    close all
    clear ('Pp', 'date_PI_f','date_PI_i','Ppacc','SWCmax','SWCmin','Isim_f');
    
    %% crear un archivo .csv 
%     Table =array2table([ww,Isim]);%[i,Kc_act,Kcb,Ks,Ke,Kr,ET0,ETr,E,T,De,DPe,TEW,REW,Dr,DP,TAW,RAW];
%     Table.Properties.VariableNames = {'DAS','Kc','Kcb','Ks','Ke','Kr','ET0','ETr','E','T','De','DPe','TEW','REW',...
%         'Dr','DP','TAW','RAW','Isim'};
%     writetable(Table,[path 'Sensibilidad\Results_FAO-' MET '_' char(rss(rr)) '_' char(Tdat(tt)) 'alb' ...
%          num2str(alpha(aa)) '_z0m' num2str(z0m(zz)) '_' num2str(dd) 'days_' num2str(di) '.csv']);
  end
end
error_ET_tir(error_ET_tir==0)=nan;
error_ET_fao(error_ET_fao==0)=nan;
error_SWC_tir(error_SWC_tir==0)=nan;
error_SWC_fao(error_SWC_fao==0)=nan;
error_SSM_fao(error_SSM_fao==0)=nan;
error_irrig(error_irrig==0)=nan;
error_irrig=error_irrig+1;
error_met(:,:,1)=mean(error_ET_tir,3,'omitnan');
error_met(:,:,2)=mean(error_ET_fao,3,'omitnan');
error_met(:,:,3)=mean(error_SWC_tir,3,'omitnan');
error_met(:,:,4)=mean(error_SWC_fao,3,'omitnan');
error_met(:,:,5)=mean(error_SSM_fao,3,'omitnan');
std_met(:,:,1)=std(error_ET_tir,0,3,'omitnan');
std_met(:,:,2)=std(error_ET_fao,0,3,'omitnan');
std_met(:,:,3)=std(error_SWC_tir,0,3,'omitnan');
std_met(:,:,4)=std(error_SWC_fao,0,3,'omitnan');
std_met(:,:,5)=std(error_SSM_fao,0,3,'omitnan');
mean_irrig=mean(error_irrig,3,'omitnan');
std_irrig=std(error_irrig,0,3,'omitnan');

var={'ETr_tir','ETr_fao','SWC_tir','SWC_fao','SSM_fao'};
error={'Bias','Sigma','RMSE','Effic','R2','Slope',};
%% errrores por frecuencia de dias y combinacion parametros en EB para Tendmembers
Table =array2table([mean_irrig; std_irrig]);
Table.Properties.RowNames={'Total','Bias','MAE','Events','Total_std','Bias_std','MAE_std','Events_std'};
writetable(Table,[path 'SWC_FC\Sensibilidad' partition '\' char(EB) char(dia_irrig(ii)) '\Errores_Irrig_' MET '_' ...
    char(rss(rr)) '_' char(Tdat(tt)) 'alb' num2str(alpha(aa))...
    '_z0m' num2str(z0m(zz)) '_mean_std.csv'],'WriteRowNames',1);%

for j=1:5;
    Table =array2table([error_met(:,:,j); std_met(:,:,j)]);
    Table.Properties.RowNames=[error, strcat(error,'_std')];
    writetable(Table,[path 'SWC_FC\Sensibilidad' partition '\' char(EB) char(dia_irrig(ii)) '\Errores_' char(var(j)) ...
        '_' MET '_' char(rss(rr)) '_' char(Tdat(tt)) 'alb' num2str(alpha(aa)) '_z0m' num2str(z0m(zz))...
        '_mean_std.csv'],'WriteRowNames',1);%
    
    close('all')
end
end
end
end
end

end
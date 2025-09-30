function errorET=errorET(ETrmes,ETr);

    Eobs=mean(ETrmes,'omitnan');
    Emod=mean(ETr,'omitnan');
    bias=mean(ETr-ETrmes,'omitnan');%bias=mean(ETr(1:110)-ETrmes(1:110),'omitnan');%
    sigma=std(ETr-ETrmes,'omitnan');%sigma=std(ETr(1:110)-ETrmes(1:110),'omitnan');%
    RMSE=sqrt(bias^2 + sigma^2);
    Ef = 1-sum((ETr-ETrmes).^2,'omitnan') / sum((ETrmes-Eobs).^2,'omitnan');
    r2=fitlm(ETrmes,ETr);
    r2=r2.Rsquared.Ordinary;
    x=ETrmes(isfinite(ETrmes) & isfinite(ETr));
    y=ETr(isfinite(ETrmes) & isfinite(ETr));
    coef=polyfit(x,y,1);
    slope=coef(1);
    errorET=[bias sigma RMSE Ef r2 slope];
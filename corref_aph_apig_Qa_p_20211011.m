
clc;clear;close all

% 计算相关性分布

load alldata1.mat
load Qa1.mat
load apig.mat
Qa=real(Qa);


c_mean=nanmean(c_all(:,:,:),3);
a_mean=nanmean(aph443_all(:,:,:),3);
Q_mean=real(nanmean(Qa(:,:,:),3));
as_mean=nanmean(apig(:,:,:),3);


for      i=1       :  size(apig,1)
    for      j=1      :  size(apig,2)

%         rij = corrcoef( aph443_all(i,j,:),apig(i,j,:)  );
        [rij,tij] = corrcoef(   aph443_all(i,j,:),apig(i,j,:)  );
        r(i,j) = rij(1,2);  %相关系数
        t(i,j) = tij(1,2);  %检验
        
        [rij2,tij2] = corrcoef(   aph443_all(i,j,:),Qa(i,j,:)  );
        r2(i,j) = rij2(1,2);  %相关系数
        t2(i,j) = tij2(1,2);  %检验

        [rij3,tij3] = corrcoef(   aph443_all(i,j,:),c_all(i,j,:)  );
        r3(i,j) = rij3(1,2);  %相关系数
        t3(i,j) = tij3(1,2);  %检验
        
    end
    i
end

t(t>0.05)=nan;
t2(t2>0.05)=nan;
t3(t3>0.05)=nan;

t(t<=0.05)=1;
t2(t2<=0.05)=1;
t3(t3<=0.05)=1;

r=r.*t;
r2=r2.*t2;
r3=r3.*t3;

save('corref20211011.mat','r','r2','r3','t','t2','t3');

load lonlat.mat
lon1=lon(1:10:8640);
lat1=lat(1:10:end);
[Lat,Lon]=meshgrid(lat1,lon1);

close all
figure
subplot(3,1,1)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,   r  );    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
caxis([0 1]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型
title('B: Correlation of aph443 and apig','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','(mg m^-^3)','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:60:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');

hold on
subplot(3,1,2)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,   r2  );    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型
title('B: Correlation of aph443 and Qa','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','(mg m^-^3)','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:60:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');

hold on
subplot(3,1,3)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,   r3  );    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
caxis([0 1]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型
title('B: Correlation of aph443 and c_all','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','(mg m^-^3)','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:60:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');




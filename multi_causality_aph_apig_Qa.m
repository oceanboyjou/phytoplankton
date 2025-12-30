clc;  
%清屏 
% 对每个波段单独读取吧，变量不好改 
%这里设置的直接读取488,555nm的文件，其他的文件没有读取
clear all; %清空 
close all
load alldata1.mat
load Qa1.mat

Qa=real(Qa);
% as=aph443_all./Qa./c_all;
as=aph443_all./Qa;

%%%%altantic 色素打包效应出图
for      s=1   :    215
    for i=1:864
        for j=1:432
            C_a=c_all(i,j,s);
            if    C_a>3              %CI(i,j)>-0.0005
                apig(i,j,s)=as(i,j,s)-real(1970-1970*cos(0.00226*C_a)+18.84*sin(0.00226*C_a));
            elseif      C_a<=3      %CI(i,j)<=-0.0005
                apig(i,j,s)=as(i,j,s)-real(0.06737*C_a^0.9147);
            else
                apig(i,j,s)=nan;
            end
        end
        
    end
    s
end
%  
    % multi-xinxiliou 
      XX1=[];  XX2=[];  XX3=[];  XX4=[];
for j=1:size(Qa,1)  
  for z=1:size(Qa,2)
      a=[];
          y1=reshape(Qa(j,z,:),[],1);
      
      [a,~]=find(isnan(y1));
      if size(a,1)<215*0.10
         Qa_med=zscore(smooth(reshape(Qa(j,z,:),[],1)));
        a_med =zscore(smooth(reshape(aph443_all(j,z,:),[],1)));
        as_med=zscore(smooth(reshape(apig(j,z,:),[],1)));
        XX1(:,1)=a_med;
        XX1(:,2)=Qa_med;
        XX1(:,3)=as_med;

        XX2(:,1)=a_med;
        XX2(:,2)=as_med;
        XX2(:,3)=Qa_med;

[T21,  err90_21, err95_21] = multi_causality_est(XX1,  1);            info_Qa_a(j,z)=T21;    pqaa95(j,z)=err95_21;    pqaa90(j,z)=err90_21;
[T12,  err90_12, err95_12] =  multi_causality_est( XX2,  1);                   info_as_a(j,z)=T12;     paq95(j,z)=err95_12;  paq90(j,z)=err90_21;
T21=[]; T12=[];
        XX3(:,1)=Qa_med;
        XX3(:,2)=a_med;
        XX3(:,3)=as_med;

        XX4(:,1)=as_med;
        XX4(:,2)=a_med;
        XX4(:,3)=Qa_med;

[T21,  err90_21, err95_21] = multi_causality_est(XX3,  1);            info_a_Qa(j,z)=T21;    pa_Qa95(j,z)=err95_21;    pa_Qa90(j,z)=err90_21;
[T12,  err90_12, err95_12] =  multi_causality_est( XX4,  1);                   info_a_as(j,z)=T12;     pa_as95(j,z)=err95_12;  pa_as90(j,z)=err90_21;
T21=[]; T12=[];



      else
        info_as_a(j,z)=nan;   info_Qa_a(j,z)=nan;    pqaa95(j,z)=nan;  paq95(j,z)=nan;    pqaa90(j,z)=nan;  paq90(j,z)=nan;
                 info_a_Qa(j,z)=nan;    pa_Qa95(j,z)=nan;    pa_Qa90(j,z)=nan;      info_a_as(j,z)=nan;     pa_as95(j,z)=nan;  pa_as90(j,z)=nan;

        nn(j,z)=215-size(a,1);
      end
  end
  
j
end
pqaa90=real(pqaa90);
paq90=real(paq90);
pa_Qa90=real(pa_Qa90);
pa_as90=real(pa_as90);

t1=pqaa90;
t2=paq90;
t3=pa_Qa90;
t4=pa_as90;

 t1(t1>0.1)=nan;  t1(t1<=0.1)=1;  % Qa——aph
 t2(t2>0.1)=nan;  t2(t2<=0.1)=1;  % as——aph
 t3(t3>0.1)=nan;  t3(t3<=0.1)=1;  % Qa——aph 
 t4(t4>0.1)=nan;  t4(t4<=0.1)=1;  % as——aph

Tqaa=info_Qa_a.*t1;
Tasa=info_as_a.*t2;
Taqa= info_a_Qa.*t3;
Taas=info_a_as.*t4;
save('qas-IF.mat','Tqaa','Tasa','Taqa','Taas')



% save('normalized_Qa_si_c_dh_star_noise.mat',  'DH1_qc_star','DH1_cq_star','DH1_qc_noise','DH1_cq_noise',    'DH1_qs_star', 'DH1_sq_star', 'DH1_qs_noise', 'DH1_sq_noise'    ); 
% save('normalized_Qa_si_c_infor.mat','Tqc','Tqsi','Tcq','Tsiq');
%%
load mycolor.mat
load('d:\hy\paper8\data\lonlat.mat')
lon1=lon(1:10:8640);
lat1=lat(1:10:end);
[Lat,Lon]=meshgrid(lat1,lon1);

close all

load qas-IF.mat


figure
set(gcf,'unit','centimeters','position',[1,2,38,18])%%出图位置
subplot(2,2,1)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Tqaa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-0.1 0.1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
title('A:  {\itT}_{\itQ_a^*}_{ \rightarrow }_{{\ita}_p_h} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,2)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Tasa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
title('B:  {\itT}_{{\ita}_{pig}}_{ \rightarrow }_{{\ita}_p_h} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,3)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Taqa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-0.1 0.1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
title('C:  {\itT}_{{\ita}_p_h}_{ \rightarrow }_{\itQ_a^*} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,4)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Taas);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
title('D:  {\itT}_{{\ita}_p_h}_{ \rightarrow }_{{\ita}_{pig}} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');


%%
  %超前因果1步——multi-xinxiliou    1步最好  Qa apig 滞后aph 1个月
  XX1=[];  XX2=[];  XX3=[];  XX4=[];

for j=1:size(Qa,1)
  for z=1:size(Qa,2)
      a=[];
          y1=reshape(Qa(j,z,:),[],1);
      
      [a,~]=find(isnan(y1));
      if size(a,1)<215*0.10
         Qa_med=zscore(smooth(reshape(Qa(j,z,:),[],1)));
        a_med =zscore(smooth(reshape(aph443_all(j,z,:),[],1)));
        as_med=zscore(smooth(reshape(apig(j,z,:),[],1)));
        XX1(:,1)=a_med(1:214);
        XX1(:,2)=Qa_med(2:215);
        XX1(:,3)=as_med(2:215);

        XX2(:,1)=a_med(1:214);
        XX2(:,2)=as_med(2:215);
        XX2(:,3)=Qa_med(2:215);

[T21,  err90_21, err95_21] = multi_causality_est(XX1,  1);            info_Qa_a(j,z)=T21;    pqaa95(j,z)=err95_21;    pqaa90(j,z)=err90_21;
[T12,  err90_12, err95_12] =  multi_causality_est( XX2,  1);                   info_as_a(j,z)=T12;     paq95(j,z)=err95_12;  paq90(j,z)=err90_21;
T21=[]; T12=[];

        XX3(:,1)=Qa_med(2:215);
        XX3(:,2)=a_med(1:214);
        XX3(:,3)=as_med(2:215);

        XX4(:,1)=as_med(2:215);
        XX4(:,2)=a_med(1:214);
        XX4(:,3)=Qa_med(2:215);

[T21,  err90_21, err95_21] = multi_causality_est(XX3,  1);            info_a_Qa(j,z)=T21;    pa_Qa95(j,z)=err95_21;    pa_Qa90(j,z)=err90_21;
[T12,  err90_12, err95_12] =  multi_causality_est( XX4,  1);                   info_a_as(j,z)=T12;     pa_as95(j,z)=err95_12;  pa_as90(j,z)=err90_21;
T21=[]; T12=[];



      else
        info_as_a(j,z)=nan;   info_Qa_a(j,z)=nan;    pqaa95(j,z)=nan;  paq95(j,z)=nan;    pqaa90(j,z)=nan;  paq90(j,z)=nan;
         info_a_Qa(j,z)=nan;    pa_Qa95(j,z)=nan;    pa_Qa90(j,z)=nan;      info_a_as(j,z)=nan;     pa_as95(j,z)=nan;  pa_as90(j,z)=nan;
        nn(j,z)=215-size(a,1);
      end
  end
  
j
end
pqaa90=real(pqaa90);
paq90=real(paq90);
pa_Qa90=real(pa_Qa90);
pa_as90=real(pa_as90);

t1=pqaa90;
t2=paq90;
t3=pa_Qa90;
t4=pa_as90;

 t1(t1>0.1)=nan;  t1(t1<=0.1)=1;  % Qa——aph
 t2(t2>0.1)=nan;  t2(t2<=0.1)=1;  % as——aph
 t3(t3>0.1)=nan;  t3(t3<=0.1)=1;  % Qa——aph
 t4(t4>0.1)=nan;  t4(t4<=0.1)=1;  % as——aph

Tqaa=info_Qa_a.*t1;
Tasa=info_as_a.*t2;
Taqa= info_a_Qa.*t3;
Taas=info_a_as.*t4;
save('qas-zhihou-a-1.mat','Tqaa','Tasa','Taqa','Taas')

% save('normalized_Qa_si_c_dh_star_noise.mat',  'DH1_qc_star','DH1_cq_star','DH1_qc_noise','DH1_cq_noise',    'DH1_qs_star', 'DH1_sq_star', 'DH1_qs_noise', 'DH1_sq_noise'    ); 
% save('normalized_Qa_si_c_infor.mat','Tqc','Tqsi','Tcq','Tsiq');
load qas-zhihou-a-1.mat

figure
set(gcf,'unit','centimeters','position',[1,2,38,18])%%出图位置
subplot(2,2,1)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Tqaa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-0.5 0.5]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
title('A:  {\itT}_{\itQ_a^*}_{ \rightarrow }_{{\ita}_p_h} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,2)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Tasa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
title('B:  {\itT}_{{\ita}_{pig}}_{ \rightarrow }_{{\ita}_p_h} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,3)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Taqa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-0.5 0.5]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
title('C:  {\itT}_{{\ita}_p_h}_{ \rightarrow }_{\itQ_a^*} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,4)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Taas);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
title('D:  {\itT}_{{\ita}_p_h}_{ \rightarrow }_{{\ita}_{pig}} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');


  %滞后因果1步——multi-xinxiliou   aph 滞后  Qa apig 1个月
  XX1=[];  XX2=[];  XX3=[];  XX4=[];
for j=1:size(Qa,1)  
  for z=1:size(Qa,2)
      a=[];
          y1=reshape(Qa(j,z,:),[],1);
      
      [a,~]=find(isnan(y1));
      if size(a,1)<215*0.10
         Qa_med=zscore(smooth(reshape(Qa(j,z,:),[],1)));
        a_med =zscore(smooth(reshape(aph443_all(j,z,:),[],1)));
        as_med=zscore(smooth(reshape(apig(j,z,:),[],1)));
        XX1(:,1)=a_med(2:215);
        XX1(:,2)=Qa_med(1:214);
        XX1(:,3)=as_med(1:214);

        XX2(:,1)=a_med(2:215);
        XX2(:,2)=as_med(1:214);
        XX2(:,3)=Qa_med(1:214);

[T21,  err90_21, err95_21] = multi_causality_est(XX1,  1);            info_Qa_a(j,z)=T21;    pqaa95(j,z)=err95_21;    pqaa90(j,z)=err90_21;
[T12,  err90_12, err95_12] =  multi_causality_est( XX2,  1);                   info_as_a(j,z)=T12;     paq95(j,z)=err95_12;  paq90(j,z)=err90_21;
T21=[]; T12=[];

        XX3(:,1)=Qa_med(1:214);
        XX3(:,2)=a_med(2:215);
        XX3(:,3)=as_med(1:214);

        XX4(:,1)=as_med(1:214);
        XX4(:,2)=a_med(2:215);
        XX4(:,3)=Qa_med(1:214);

[T21,  err90_21, err95_21] = multi_causality_est(XX3,  1);            info_a_Qa(j,z)=T21;    pa_Qa95(j,z)=err95_21;    pa_Qa90(j,z)=err90_21;
[T12,  err90_12, err95_12] =  multi_causality_est( XX4,  1);                   info_a_as(j,z)=T12;     pa_as95(j,z)=err95_12;  pa_as90(j,z)=err90_21;
T21=[]; T12=[];



      else
        info_as_a(j,z)=nan;   info_Qa_a(j,z)=nan;    pqaa95(j,z)=nan;  paq95(j,z)=nan;    pqaa90(j,z)=nan;  paq90(j,z)=nan;
         info_a_Qa(j,z)=nan;    pa_Qa95(j,z)=nan;    pa_Qa90(j,z)=nan;      info_a_as(j,z)=nan;     pa_as95(j,z)=nan;  pa_as90(j,z)=nan;
        nn(j,z)=215-size(a,1);
      end
  end
  
j
end

pqaa90=real(pqaa90);
paq90=real(paq90);
pa_Qa90=real(pa_Qa90);
pa_as90=real(pa_as90);

t1=pqaa90;
t2=paq90;
t3=pa_Qa90;
t4=pa_as90;

 t1(t1>0.1)=nan;  t1(t1<=0.1)=1;  % Qa——aph
 t2(t2>0.1)=nan;  t2(t2<=0.1)=1;  % as——aph
 t3(t3>0.1)=nan;  t3(t3<=0.1)=1;  % Qa——aph
 t4(t4>0.1)=nan;  t4(t4<=0.1)=1;  % as——aph

Tqaa=info_Qa_a.*t1;
Tasa=info_as_a.*t2;
Taqa= info_a_Qa.*t1;
Taas=info_a_as.*t2;

save('a-zhihou-qas-1.mat','Tqaa','Tasa','Taqa','Taas')
% save('normalized_Qa_si_c_dh_star_noise.mat',  'DH1_qc_star','DH1_cq_star','DH1_qc_noise','DH1_cq_noise',    'DH1_qs_star', 'DH1_sq_star', 'DH1_qs_noise', 'DH1_sq_noise'    ); 
% save('normalized_Qa_si_c_infor.mat','Tqc','Tqsi','Tcq','Tsiq');
load a-zhihou-qas-1.mat
figure
set(gcf,'unit','centimeters','position',[1,2,38,18])%%出图位置
title('aph 滞后  Qa apig 1个月')
subplot(2,2,1)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Tqaa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-0.5 0.5]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
title('A:  {\itT}_{\itQ_a^*}_{ \rightarrow }_{{\ita}_p_h} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,2)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Tasa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
title('B:  {\itT}_{{\ita}_{pig}}_{ \rightarrow }_{{\ita}_p_h} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,3)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Taqa);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-0.5 0.5]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
title('C:  {\itT}_{{\ita}_p_h}_{ \rightarrow }_{\itQ_a^*} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');

subplot(2,2,4)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 70]);
hold on
m_pcolor(Lon,Lat,Taas);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([-1 1]) %   限制colorbar显示的最大值和最小值
colormap(mycolor);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string',' ','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',14); %,'ytick',-1.0:0.2:1.0
title('D:  {\itT}_{{\ita}_p_h}_{ \rightarrow }_{{\ita}_{pig}} (p<0.1)','FontWeight','bold','Fontsize',16,'fontname','Times New Roman')
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',18,'xtick',[-120:60:120],'fontname','Times New Roman','linestyle','none');







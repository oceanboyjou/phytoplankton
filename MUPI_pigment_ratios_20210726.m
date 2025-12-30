clc;  
clear all; %清空 

datadir3='D:\hy\paper8\data\chla\1\'; %指所在的文件夹
filelist3=dir([datadir3,'*.mat']); %指定批量数据的类型
k3=length(filelist3); 

datadir1='D:\hy\paper8\mupi\1\'; %指所在的文件夹
filelist1=dir([datadir1,'*.mat']); %指定批量数据的类型
k1=length(filelist1); 
 

for i=1:k1
    
  filename1=[datadir1,filelist1(i).name];  
  filename3=[datadir3,filelist3(i).name];  

  load(filename1);
  load(filename3);
  
  C=chlocx;
  aa_675= 10.^(  (log10(C)-1.804   )./0.975  );
  agu4=(aa_675./0.86).^(1/1.11);
  
  aa_406=1.13*agu4.^1.01;
  aa_434=agu4;
  aa_453=0.6*agu4.^0.95;
  aa_470=0.51*agu4.^0.97;
  aa_492=result1;
  aa_523=0.87*result1.^1.17;
  aa_550=0.79*result1.^1.27;
  aa_584=0.4*result1.^1.17;
  aa_617=0.34*agu4.^1.14;
  aa_638=0.47*result1.^1.19;
  aa_660=0.3*result1.^1.11;
  aa_675=0.86*agu4.^1.11;
  
  agauss=[aa_406,aa_434,aa_453,aa_470,aa_492,aa_523,aa_550,aa_584,aa_617,aa_638,aa_660,aa_675];
  % chla2=[675 ];
  a1=[1.804 0.975];
  % chlb=[ 434 453 470];
  a2=[-0.066 2.47 -3.073 1.379];
  % chlc= [470,492,523,675];
  a3=[1.334 2.022 -3.125 0.745 1.119];
  % ppc= [453,470];
  a4=[0.734 1.311 -0.416 ];
  % psc= [470,492,523];
  a5=[1.67 3.034 -2.670 0.725];
  
  %  peak = [406,434,453,470,492,523,550,584,617,638,660,675];
  % C_a=10.^(        a1(1)+a1(2).*log10(aa_675)       );
  % a
  Ca(:,:,i)=10.^(       a1(1)+a1(2).*log10(aa_675)          );
  % b
  Cb(:,:,i)=10.^(       a2(1)+a2(2).*log10(aa_434)+a2(3).*log10(aa_453)+a2(4).*log10(aa_470)           );
  % c
  Cc(:,:,i)=10.^(       a3(1)+a3(2).*log10(aa_470)+a3(3).*log10(aa_492)+a3(4).*log10(aa_523) + a3(5).*log10(aa_675)           );
  % ppc
  Cppc(:,:,i)=10.^(       a4(1)+a4(2).*log10(aa_453)+a4(3).*log10(aa_470)           );
  % psc
  Cpsc(:,:,i)=10.^(       a5(1)+a5(2).*log10(aa_470)+a5(3).*log10(aa_492)+a5(4).*log10(aa_523)              );
  
   i 
end
%%
  r2=nanmean(Cb(:,:,:),3)./nanmean(Ca(:,:,:),3);
  r3=nanmean(Cc(:,:,:),3)./nanmean(Ca(:,:,:),3);
  r4=nanmean(Cppc(:,:,:),3)./nanmean(Ca(:,:,:),3);
  r5=nanmean(Cpsc(:,:,:),3)./nanmean(Ca(:,:,:),3);
  Cb(:,:,1);
sum(Cb(:,:,1:12),3);
  nanmean(Cb(:,:,1:12),3);
% % % % % % % %figure % % % % % % % % % 
load('D:\hy\paper8\mupi\lonlat.mat')
lon1=lon(1:10:8640);
lat1=lat(1:10:end);
[Lat,Lon]=meshgrid(lat1,lon1);
% % % % % % % %figure % % % % % % % % % 
close all
figure
set(gcf,'unit','centimeters','position',[1,2,35,20])%%出图位置
subplot(2,2,1)
m_proj('Mercator','lon',[ -180 180],'lat',[-70, 70]);
hold on
m_pcolor(Lon,Lat,r2);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([0 0.5]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
title('A:  Chlb : Chla','FontWeight','bold','Fontsize',12,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','r','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',10,'ytick',0:0.1:0.5); %,
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:90:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');

hold on
subplot(2,2,2)
m_proj('Mercator','lon',[ -180 180],'lat',[-70, 70]);
hold on
m_pcolor(Lon,Lat,r3);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([0 0.5]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
title('B:  Chlc : Chla','FontWeight','bold','Fontsize',12,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','r','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:90:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');
hold on

subplot(2,2,3)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 60]);
hold on
m_pcolor(Lon,Lat,r3);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([0 0.5]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
title('C:  PPC : Chla','FontWeight','bold','Fontsize',12,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','r','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:90:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');
hold on

subplot(2,2,4)
m_proj('Mercator','lon',[ -180 180],'lat',[-60, 60]);
hold on
m_pcolor(Lon,Lat,r4);    %series(:,:,2)
shading flat;hold on
% m_plot(lon,lat,'k.');hold on  %%站点标记类型，黑色点
 caxis([0 0.5]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
title('D:  PSC : Chla','FontWeight','bold','Fontsize',12,'fontname','Times New Roman')
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','r','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); %,'ytick',-1.0:0.2:1.0
m_coast('patch',[.7 .7 .7]);
hold on;
m_grid('box','fancy','tickdir','in','fontsize',16,'xtick',[-180:90:180],'XTickLabel',{},'fontname','Times New Roman','linestyle','none');



%%
% datadir2='D:\hy\paper8\data\QA\'; %指所在的文件夹  
% filelist2=dir([datadir2,'*.mat']); %指定批量数据的类型
% k2=length(filelist2);   %216个文件，最后一个是经纬度信息lonlat；
datadir3='D:\hy\paper8\data\chla\1\'; %指所在的文件夹
filelist3=dir([datadir3,'*.mat']); %指定批量数据的类型
k3=length(filelist3); 

% datadir3='D:\hy\paper8\data\SICHLA\'; %指所在的文件夹
% filelist3=dir([datadir3,'*.mat']); %指定批量数据的类型
% k3=length(filelist3); 

datadir4='D:\hy\paper8\data\pig\'; %指所在的文件夹
filelist4=dir([datadir4,'*.mat']); %指定批量数据的类型
k4=length(filelist4); 

% OutputPath='D:\hy\paper8\data\pig\'; %输出目录

as443_fi=   [0.0302,   0.0392, 0.0494, 0.0208, 0.0545, 0.00031];
as443_wo=[0.0447	0.0392	0.0494	0.00073	0.0625 0.00031 ];

for     i= 1   :   k1
        filename1=[datadir1,filelist1(i).name];  
%              filename2=[datadir2,filelist2(s).name];  
                   filename3=[datadir3,filelist3(3).name];  
                       filename4=[datadir4,filelist4(i).name];  

                     load(filename1);
%                             load(filename2);
                                       load(filename3);
                                               load  (filename4)
                                               
           c_a(i,:,:)=chlocx;
               c_b(i,:,:)=C_b;
                    c_c(i,:,:)=C_c;
                           c_ppc(i,:,:)=C_ppc;
                                 c_psc(i,:,:)=C_psc;

       i                           
end

 load ('D:\hy\paper8\data\QA\lonlat.mat');

 % SI_p=cp./Chla*1;
 %  SI_n=cn./Chla*5;
 % SI_m=cm./Chla*50;
 % 
 % SI=SI_p+SI_n+SI_m;
 
 
 Chla=chlocx;
 ba=C_b./Chla;
  ca=C_c./Chla;
  psca=C_psc./Chla;
  ppca=C_ppc./Chla;
    upa=pig6./Chla;
    
% SI1=reshape(SI,[],1);
ratio_ba=reshape(ba,[],1);
ratio_ca=reshape(ca,[],1);
ratio_psca=reshape(psca,[],1);
ratio_ppca=reshape(ppca,[],1);
ratio_upa=reshape(upa,[],1);
chla=reshape(Chla,[],1);
% aph1=reshape(aph,[],1);

% SI1(isnan(upa))=[];
ratio_ba(isnan(upa))=[];
ratio_ca(isnan(upa))=[];
ratio_psca(isnan(upa))=[];
ratio_ppca(isnan(upa))=[];
chla(isnan(upa))=[];
% aph1(isnan(upa))=[];
% ratio_upa(isnan(upa))=[];

 
c=0.001:0.001:10;
    i=100  
    [a1,b]=find(chla>=0.95*c(i) & chla<1.05*c(i) );

      close all
        Num(i)=size(a1,1);
        chla_axis=c(i);
        chla_ex=chla(a1);
        ba_ex= ratio_ba(a1);
        ca_ex= ratio_ca(a1);
        psc_ex= ratio_psca(a1);
        ppc_ex= ratio_ppca(a1);
         aph_ex= aph1(a1);


 close all
figure
subplot(2,2,1)
set(gcf,'unit','centimeters','position',[0.1,0.2,36,26])%%出图位置
loglog(chla,chla,'color','none')
hold on 
scatter(chla,ratio_ba,10,'filled','k');
hold on
scatter(chla_ex, ba_ex,50,aph_ex,'filled');
caxis([0 0.05]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); 

axis([0.001 100 0.001  10])%%坐标轴范围
ylabel('Tchlb/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',

subplot(2,2,2)
% set(gca,'position',[0.33,0.15,0.23,0.8])%%图像位置，左下角点及所占比例
loglog(chla,chla,'color','none')
hold on 
scatter(chla,ratio_ca,10,'filled','k');
hold on
scatter(chla_ex, ca_ex,50,aph_ex,'filled');
caxis([0 0.05]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); 

axis([0.001 100 0.00000001  100])%%坐标轴范围
ylabel('Tchlb/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',
ylabel('Tchlc/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',

subplot(2,2,4)
% set(gca,'position',[0.33,0.15,0.23,0.8])%%图像位置，左下角点及所占比例
loglog(chla,chla,'color','none')
hold on 
scatter(chla,ratio_psca,10,'filled','k');
hold on
scatter(chla_ex, psc_ex,50,aph_ex,'filled');
caxis([0 0.05]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); 

axis([0.001 100 0.00000001  100])%%坐标轴范围
ylabel('Tchlb/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',
ylabel('PSC/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',

 subplot(2,2,3)
% set(gca,'position',[0.33,0.15,0.23,0.8])%%图像位置，左下角点及所占比例
loglog(chla,chla,'color','none')
hold on 
scatter(chla,ratio_ppca,10,'filled','k');
hold on
scatter(chla_ex, ppc_ex,50,aph_ex,'filled');
caxis([0 0.05]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型 
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','Fontsize',12); 

axis([0.001 100 0.001  10])%%坐标轴范围
ylabel('Tchlb/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',
ylabel('PPC/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',

        figure
loglog(chla,chla,'color','none')
hold on 
scatter(chla,SI1,10,'filled','k');
% hold on
% scatter(chla_ex, ppc_ex,50,aph_ex,'filled');
% caxis([0 0.05]) %   限制colorbar显示的最大值和最小值
% colormap(jet);    %%colorbar 类型 
% hc=colorbar; %  画colorbar
% set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
% set(hc,'FontWeight','bold','Fontsize',12); 

axis([0.001 100 1  50])%%坐标轴范围
ylabel('Tchlb/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',
ylabel('PPC/TChla','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','Black')%'FontWeight','bold',

       



        
        
      
      
        

    
    


 
 
 
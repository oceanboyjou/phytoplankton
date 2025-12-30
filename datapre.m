clc
clear all

% MODIS 412 443 469 488 531 547 555 645 667 678
% 考虑两类水体都有的特征波段
% chlc peaks 409  430  462 586
% PSC peaks  496  540
% 综合考虑结果 412 443 469    488 547 532
1
%%
% band=[ 412 443 469    488 532];   C=[];
% band=[ 412 443 469 488 531 555 667 678 ];   C=[];
% %%%chlc 反演
% rrs11=rrs1(band-400+1,:);
% c_rrs1=rrs11(:,:);
% c_rrs2=rrs2([5 6 7 8   10 11 14 16],:);
% c_rrs3=rrs3([1 2 3 4   6   7   10 11],:);
% c_rrs4=rrs4([2 5 8 10 14 18  28 29],:);
% c_rrs5=rrs5([2 3 4  5  7   8   12 13 ],:);
% c_rrs6=rrs6([1 2 3 4   7   8   13 15],:);
% c_rrs7=rrs7([1 2 3 4   6   7   10 11],:);
% c_rrs8=rrs8([1 2 3 4   6   7   11 12 ],:);
% c_rrs9=rrs9([1 2 3 4   6   7   11 12 ],:);
%
%
% C_2b=[ hplc1(:,3); hplc2(:,3); hplc3(:,3); hplc4(:,3); hplc5(:,3);...
%        hplc6(:,3); hplc7(:,3); hplc8(:,3); hplc9(:,3)  ];
% C_psc=[ hplc1(:,5); hplc2(:,5); hplc3(:,5); hplc4(:,5); hplc5(:,5);...
%        hplc6(:,5); hplc7(:,5); hplc8(:,5); hplc9(:,5)  ];
% c_rrs=[c_rrs1  c_rrs2  c_rrs3  c_rrs4  c_rrs5  c_rrs6  c_rrs7  c_rrs8  c_rrs9 ]'; %412 443
% k=0;num=[];
% for i=1:size(c_rrs,1)
%  [b1,~]=find(isnan(c_rrs(i,:)));
%  if size(b1,2)>=2
%      k=k+1;
%      num(k)=i;
%      end
%  end
%
% C_2b(num)=[];
% C_psc(num)=[];
%    c_rrs(num,:)=[];
%
%      c_rrs(234:287,8)= c_rrs(234:287,7);
%       [A,~]=find(C_2b==0)     ;
% C_2b(A)=[];
% C_psc(A)=[];
%
%    c_rrs(A,:)=[];
%


2
%%
%%% PSC反演工作 %%%
% 先试试532， 不行再试试547
load hplc5.mat
[A,~]=find(hplc5(:,2)<=0.005);
hplc5_1=hplc5;
hplc5_1(A,:)=[];
lon_situ(A,:)=[];
lat_situ(A,:)=[];


aa_675= 10.^(  (log10(hplc5_1(:,1))-1.804   )./0.975  );
agu4=(aa_675./0.86).^(1/1.11);

aa_406=1.13*agu4.^1.01;
aa_434=agu4;
aa_453=0.6*agu4.^0.95;
aa_470=0.51*agu4.^0.97;
aa_617=0.34*agu4.^1.14;
aa_675=0.86*agu4.^1.11;

agauss=[aa_406,aa_434,aa_453,aa_470,aa_617,aa_675];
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

Cb=[];
% b
Cb=10.^(       a2(1)+a2(2).*log10(aa_434)+a2(3).*log10(aa_453)+a2(4).*log10(aa_470)           );
% ratio=hplc5_1(:,2)./Cb;
% [A,~]=find(ratio>5 | ratio<0.2 );
% hplc5_1(A,:)=[];
% Cb(A)=[];

wc(1,:)=wucha(hplc5_1(:,2),Cb);
% rmse% mape %R2 %  NRMS%  meanratio

load hplc5.mat
[A,~]=find(hplc5(:,4)<=0.001);
hplc5_4=hplc5;
hplc5_4(A,:)=[];

aa_675= 10.^(  (log10(hplc5_4(:,1))-1.804   )./0.975  );
agu4=(aa_675./0.86).^(1/1.11);

aa_406=1.13*agu4.^1.01;
aa_434=agu4;
aa_453=0.6*agu4.^0.95;
aa_470=0.51*agu4.^0.97;
aa_617=0.34*agu4.^1.14;
aa_675=0.86*agu4.^1.11;

agauss=[aa_406,aa_434,aa_453,aa_470,aa_617,aa_675];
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

Cppc=[];
% ppc
Cppc=10.^(       a4(1)+a4(2).*log10(aa_453)+a4(3).*log10(aa_470)           );

% ratio=hplc5_4(:,4)./Cppc;
% [A,~]=find(ratio>4.5);
% hplc5_4(A,:)=[];
% Cppc(A)=[];
wc(2,:)=wucha(hplc5_4(:,4),Cppc);
% rmse% mape %R2 %  NRMS%  meanratio

% % m*n，转换为一列数组；
a_self=reshape(hplc5_1(:,2),[],1);
a_qaa=reshape(Cb,[],1);

% 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
d=0.005;faph=[];
for i=1:size(a_self,1)
    % %    对象复制
    tem(1)=a_self(i);
    tem(2)=a_qaa(i);
    % %          求距离
    if     isnan(tem(1))
        continue
    else
        dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
        %           求小于等于d的点数
        [M,~]=find(dd<=0.01);
        %         求个数faph
        faph(i,1)=size(M,1);
    end
    M=[];
    i
end

load frequency.mat
hc5=hc;
x=0.0001:0.1:100;
y=x;
close all
figure
% set(gcf,'unit','centimeters','position',[1,2,29,12])%%出图位置
set(gcf,'unit','centimeters','position',[1,2,35,14])%%出图位置

subplot(1,2,1)
loglog(hplc5_1(:,2),Cb,'w')
hold on
plot(x,y,'k-')
hold on
% scatter(chla, SI ,500,  Qa443,'.');%%675%440
scatter(a_self,a_qaa,10,faph,'filled');
caxis([0 500]) %   限制colorbar显示的最大值和最小值
colormap(hc5);    %%colorbar 类型
% hc=colorbar; %  画colorbar
% set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
% set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
set(gca,'position',[0.1,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
set(gcf,'color','w');
box on
axis([0.001 10 0.001 10])
% set(gca,'ytick',[1  10   50])
% set(gca,'xtick',[0.1  1 3 10 20])
text(0.002,6,'A ','FontName','Times New Roman','Fontsize',20 )
text(0.0015,3,'RMSE=0.13 mg m^-^3 ','FontName','Times New Roman','Fontsize',16)
text(0.0015,1.5,'MAPE=69.3%','FontName','Times New Roman','Fontsize',16)
text(0.0015,0.8,'{\itR}^2=0.27 ','FontName','Times New Roman','Fontsize',16)
text(0.0015,0.45,'MR=1.2','FontName','Times New Roman','Fontsize',16)
text(0.0015,0.27,'n=3115','FontName','Times New Roman','Fontsize',16 )

ylabel('Modeled TChlb from MUPI (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
xlabel('Measured TChlb (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[0.001 0.01 0.1 1 10]

hold on
% % m*n，转换为一列数组；
% hplc5_4(:,4),Cppc
a_self=reshape(hplc5_4(:,4),[],1);
a_qaa=reshape(Cppc,[],1);

% 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
d=0.005;faph=[];
for i=1:size(a_self,1)
    % %    对象复制
    tem(1)=a_self(i);
    tem(2)=a_qaa(i);
    % %          求距离
    if     isnan(tem(1))
        continue
    else
        dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
        %           求小于等于d的点数
        [M,~]=find(dd<=0.02);
        %         求个数faph
        faph(i,1)=size(M,1);
    end
    M=[];
    i
end


subplot(1,2,2)
loglog(hplc5_1(:,2),Cb,'w')
hold on
plot(x,y,'k-')
hold on
% scatter(chla, SI ,500,  Qa443,'.');%%675%440
scatter(a_self,a_qaa,10,faph,'filled');
caxis([0 500]) %   限制colorbar显示的最大值和最小值
colormap(flipud(hc5));    %%colorbar 类型
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
set(gca,'position',[0.50,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
set(gcf,'color','w');
box on
axis([0.001 50 0.001 50])
% set(gca,'ytick',[1  10   50])
% set(gca,'xtick',[0.1  1 3 10 20])
text(0.002,26,'B ','FontName','Times New Roman','Fontsize',20 )
text(0.0015,13,'RMSE=0.80 mg m^-^3 ','FontName','Times New Roman','Fontsize',16)
text(0.0015,6.4,'MAPE=41.3%','FontName','Times New Roman','Fontsize',16)
text(0.0015,3.1,'{\itR}^2=0.61 ','FontName','Times New Roman','Fontsize',16)
text(0.0015,1.5,'MR=0.77','FontName','Times New Roman','Fontsize',16)
text(0.0015,0.80,'n=5624','FontName','Times New Roman','Fontsize',16 )

ylabel('Modeled PPC from MUPI (mg m^-^3)','FontName','Times New Roman','Fontsize',16,'Color','black')%,'FontWeight','bold'
xlabel('Measured PPC (mg m^-^3)','FontName','Times New Roman','Fontsize',16,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[]



%%
% PPC=hplc5_4(:,4);
% [A,~]=find(PPC>0.001);
% aa_675= 10.^(  (log10(hplc5_4(:,1))-1.804   )./0.975  );
% agu4=(aa_675./0.86).^(1/1.11);
% 
% aa_406=1.13*agu4.^1.01;
% aa_434=agu4;
% aa_453=0.6*agu4.^0.95;
% aa_470=0.51*agu4.^0.97;
% aa_617=0.34*agu4.^1.14;
% aa_675=0.86*agu4.^1.11;
% 
% PPC=log10(hplc5_4(A,4));
% aa_1=log10(aa_453(A));
% aa_2=log10(aa_470(A));
% fun=@(k,t)k(1)+k(2).*t(:,1)+k(3).*t(:,2);
% k0=[0.734, 1.311, -0.416];
% xdata=[aa_1,aa_2];
% ydata=PPC;
% [x,resnorm,~,exitflag,output] = lsqcurvefit(fun,k0,xdata,ydata)
% % ppc
% % x =1.0e+03 *
% % %    0.3064   -4.7249    4.6285
% % PPC2=10.^(      306.4-4724.9.*log10(aa_453)+4628.5.*log10(aa_470)           );
% 
% PPC2=10.^(      x(1)+x(2).*log10(aa_453)+x(3).*log10(aa_470)           );
% ratio=hplc5_4(:,4)./PPC2;
% [A,~]=find(ratio>3.5);
% hplc5_4(A,:)=[];
% PPC2(A)=[];
% 
% wc(4,:)=wucha(hplc5_4(:,4),PPC2);
% rmse% mape %R2 %  NRMS%  meanratio

% %
% 
% 
% chlb=log10(hplc5_1(:,2));
% 
% aa_675= 10.^(  (log10(hplc5_1(:,1))-1.804   )./0.975  );
% agu4=(aa_675./0.86).^(1/1.11);
% 
% aa_406=1.13*agu4.^1.01;
% aa_434=agu4;
% aa_453=0.6*agu4.^0.95;
% aa_470=0.51*agu4.^0.97;
% aa_617=0.34*agu4.^1.14;
% aa_675=0.86*agu4.^1.11;
% 
% aa_1=log10(aa_434);
% aa_2=log10(aa_453);
% aa_3=log10(aa_470);
% fun=@(k,t)k(1)+k(2).*t(:,1)+k(3).*t(:,2)+k(4).*t(:,3);
% k0=[-0.066 2.47 -3.073 1.379];
% xdata=[aa_1,aa_2,aa_3];
% ydata=chlb;
% [x,resnorm,~,exitflag,output] = lsqcurvefit(fun,k0,xdata,ydata)
% % ppc
% % x =1.0e+03 *
% % %    0.3064   -4.7249    4.6285
% Cb2=10.^(      x(1)+x(2).*log10(aa_434)+x(3).*log10(aa_453)+x(4).*log10(aa_470)           );
% 
% wc(3,:)=wucha(hplc5_1(:,2),Cb2);
% % rmse% mape %R2 %  NRMS%  meanratio
% 
% % % m*n，转换为一列数组；
% a_self=reshape(hplc5_1(:,2),[],1);
% a_qaa=reshape(Cb2,[],1);
% 
% % 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
% d=0.005;faph=[];
% for i=1:size(a_self,1)
%     % %    对象复制
%     tem(1)=a_self(i);
%     tem(2)=a_qaa(i);
%     % %          求距离
%     if     isnan(tem(1))
%         continue
%     else
%         dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
%         %           求小于等于d的点数
%         [M,~]=find(dd<=0.01);
%         %         求个数faph
%         faph(i,1)=size(M,1);
%     end
%     M=[];
%     i
% end
% 
% 
% 
% x=0.0001:0.1:100;
% y=x;
% 
% figure
% set(gcf,'unit','centimeters','position',[1,2,29,12])%%出图位置
% 
% subplot(1,2,1)
% loglog(hplc5_1(:,2),Cb2,'w')
% hold on
% plot(x,y,'k-')
% hold on
% % scatter(chla, SI ,500,  Qa443,'.');%%675%440
% scatter(a_self,a_qaa,10,faph,'filled');
% caxis([0 500]) %   限制colorbar显示的最大值和最小值
% colormap(jet);    %%colorbar 类型
% % hc=colorbar; %  画colorbar
% % set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
% % set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
% set(gca,'position',[0.1,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
% set(gcf,'color','w');
% box on
% axis([0.001 10 0.001 10])
% % set(gca,'ytick',[1  10   50])
% % set(gca,'xtick',[0.1  1 3 10 20])
% text(0.002,6,'A ','FontName','Times New Roman','Fontsize',20 )
% text(0.0015,3,'RMSE=0.13 mg m^-^3 ','FontName','Times New Roman','Fontsize',16)
% text(0.0015,1.5,'MAPE=132%','FontName','Times New Roman','Fontsize',16)
% text(0.0015,0.8,'{\itR}^2=0.27 ','FontName','Times New Roman','Fontsize',16)
% text(0.0015,0.45,'MR=1.2','FontName','Times New Roman','Fontsize',16)
% text(0.0015,0.27,'n=3115','FontName','Times New Roman','Fontsize',16 )
% 
% ylabel('Modeled TChlb from MUPI (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
% xlabel('Measured TChlb (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
% set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[0.001 0.01 0.1 1 10]
% 
% hold on
% % % m*n，转换为一列数组；
% % hplc5_4(:,4),Cppc
% a_self=reshape(hplc5_4(:,4),[],1);
% a_qaa=reshape(PPC2,[],1);
% 
% % 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
% d=0.005;faph=[];
% for i=1:size(a_self,1)
%     % %    对象复制
%     tem(1)=a_self(i);
%     tem(2)=a_qaa(i);
%     % %          求距离
%     if     isnan(tem(1))
%         continue
%     else
%         dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
%         %           求小于等于d的点数
%         [M,~]=find(dd<=0.02);
%         %         求个数faph
%         faph(i,1)=size(M,1);
%     end
%     M=[];
%     i
% end
% 
% 
% subplot(1,2,2.)
% loglog(hplc5_4(:,2),PPC2,'w')
% hold on
% plot(x,y,'k-')
% hold on
% % scatter(chla, SI ,500,  Qa443,'.');%%675%440
% scatter(a_self,a_qaa,10,faph,'filled');
% caxis([0 500]) %   限制colorbar显示的最大值和最小值
% colormap(jet);    %%colorbar 类型
% hc=colorbar; %  画colorbar
% set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
% set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
% set(gca,'position',[0.50,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
% set(gcf,'color','w');
% box on
% axis([0.001 50 0.001 50])
% % set(gca,'ytick',[1  10   50])
% % set(gca,'xtick',[0.1  1 3 10 20])
% text(0.002,26,'B ','FontName','Times New Roman','Fontsize',20 )
% text(0.0015,13,'RMSE=0.80 mg m^-^3 ','FontName','Times New Roman','Fontsize',16)
% text(0.0015,6.4,'MAPE=38%','FontName','Times New Roman','Fontsize',16)
% text(0.0015,3.1,'{\itR}^2=0.61 ','FontName','Times New Roman','Fontsize',16)
% text(0.0015,1.5,'MR=0.77','FontName','Times New Roman','Fontsize',16)
% text(0.0015,0.80,'n=5624','FontName','Times New Roman','Fontsize',16 )
% 
% ylabel('Modeled PPC from MUPI (mg m^-^3)','FontName','Times New Roman','Fontsize',16,'Color','black')%,'FontWeight','bold'
% xlabel('Measured PPC (mg m^-^3)','FontName','Times New Roman','Fontsize',16,'Color','black')%,'FontWeight','bold'
% set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[]
% 

% 做重新拟合感觉没多大提升，所以还是不做重新拟合了！
%%
% % 做下chlc和psc的拟合% %
% % 做下chlc和psc的拟合% %
% % 做下chlc和psc的拟合% %
load hplc5.mat
[A,~]=find(hplc5(:,3)<=0.001);
hplc5_3=hplc5;
hplc5_3(A,:)=[];
lon_situ(A,:)=[];
lat_situ(A,:)=[];

% % m*n，转换为一列数组；
a_self=reshape(hplc5_3(:,1),[],1);
a_qaa=reshape(hplc5_3(:,3),[],1);

% 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
d=0.005;faph=[];
for i=1:size(a_self,1)
    % %    对象复制
    tem(1)=a_self(i);
    tem(2)=a_qaa(i);
    % %          求距离
    if     isnan(tem(1))
        continue
    else
        dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
        %           求小于等于d的点数
        [M,~]=find(dd<=0.02);
        %         求个数faph
        faph(i,1)=size(M,1);
    end
    M=[];
    i
end


% cftool

x=0.005:0.001:100;
y=0.1415.*x.^1.0585;
% y2=-5.59.*exp(-0.03526.*x)+5.581;
% close all
figure
set(gcf,'unit','centimeters','position',[1,2,35,14])%%出图位置
% set(gcf,'unit','centimeters','position',[1,2,29,12])%%出图位置

subplot(1,2,1)
loglog(hplc5_3(:,3),hplc5_3(:,3),'w')
hold on
scatter(a_self,a_qaa,10,faph,'filled');
hold on
h1=plot(x,y,'r--','LineWidth',2)

caxis([0 350]) %   限制colorbar显示的最大值和最小值
colormap(jet);    %%colorbar 类型
% hc=colorbar; %  画colorbar
% set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
% set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
set(gca,'position',[0.1,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
set(gcf,'color','w');
box on
axis([0.001 200 0.0001 200])
% set(gca,'ytick',[1  10   50])
% set(gca,'xtick',[0.1  1 3 10 20])
text(0.002,40,'C','FontName','Times New Roman','Fontsize',20 )
text(0.0015,13,'TChlc=0.1415{\times}TChla^{1.0585} ','FontName','Times New Roman','Fontsize',16)
text(0.0015,3.1,'{\itR}^2=0.50 ','FontName','Times New Roman','Fontsize',16)
text(0.0015,0.80,'n=5418','FontName','Times New Roman','Fontsize',16 )
legend(h1,'Nonlinear fitting','FontName','Times New Roman','Fontsize',14)
ylabel('Measured TChlc (mg m^-^3)','FontName','Times New Roman','Fontsize',18,'Color','black')%,'FontWeight','bold'
xlabel('Measured TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',18,'Color','black')%,'FontWeight','bold'
 set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[0.001 0.01 0.1 1 10]

hold on
% % m*n，转换为一列数组；
load hplc5.mat
[A,~]=find(hplc5(:,5)<=0.001);
hplc5_5=hplc5;
hplc5_5(A,:)=[];
lon_situ(A,:)=[];
lat_situ(A,:)=[];

% % m*n，转换为一列数组；
a_self=reshape(hplc5_5(:,1),[],1);
a_qaa=reshape(hplc5_5(:,5),[],1);

% 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
d=0.005;faph=[];
for i=1:size(a_self,1)
    % %    对象复制
    tem(1)=a_self(i);
    tem(2)=a_qaa(i);
    % %          求距离
    if     isnan(tem(1))
        continue
    else
        dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
        %           求小于等于d的点数
        [M,~]=find(dd<=0.04);
        %         求个数faph
        faph(i,1)=size(M,1);
    end
    M=[];
    i
end

y3=0.3186.*x.^0.9533;
subplot(1,2,2)
loglog(hplc5_5(:,5),hplc5_5(:,5),'w')
hold on
% scatter(chla, SI ,500,  Qa443,'.');%%675%440
scatter(a_self,a_qaa,10,faph,'filled');
hold on
h2=plot(x,y3,'r--','LineWidth',2)
caxis([0 500]) %   限制colorbar显示的最大值和最小值
colormap(flipud(hc5));    %%colorbar 类型
hc=colorbar; %  画colorbar
set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
set(gca,'position',[0.50,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
set(gcf,'color','w');
box on
axis([0.001 200 0.0001 200])
% set(gca,'ytick',[1  10   50])
 % set(gca,'xtick',[10^-3 0.01 0.1 1 10 100 200])
text(0.002,40,'D ','FontName','Times New Roman','Fontsize',20 )
text(0.0015,13,'PSC=0.3186{\times}TChla^{0.9533} ','FontName','Times New Roman','Fontsize',16)
text(0.0015,3.1,'{\itR}^2=0.69 ','FontName','Times New Roman','Fontsize',16)
text(0.0015,0.80,'n=5587','FontName','Times New Roman','Fontsize',16 )
legend(h2,'Nonlinear fitting','FontName','Times New Roman','Fontsize',14)

ylabel('Measured PSC (mg m^-^3)','FontName','Times New Roman','Fontsize',18,'Color','black')%,'FontWeight','bold'
xlabel('Measured TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',18,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[]



%%

% load hplc5.mat
% [A,~]=find(hplc5(:,2)<=0.001);
% hplc5_3=hplc5;
% hplc5_3(A,:)=[];
% lon_situ(A,:)=[];
% lat_situ(A,:)=[];
% 
% % % m*n，转换为一列数组；
% a_self=reshape(hplc5_3(:,1),[],1);
% a_qaa=reshape(hplc5_3(:,2),[],1);
% 
% % 搜索圆的半径d，挨个求到改点的距离，取小于等于d的个数为密度
% d=0.005;faph=[];
% for i=1:size(a_self,1)
%     % %    对象复制
%     tem(1)=a_self(i);
%     tem(2)=a_qaa(i);
%     % %          求距离
%     if     isnan(tem(1))
%         continue
%     else
%         dd=sqrt((a_self-tem(1) ).^2+(a_qaa-tem(2)).^2);
%         %           求小于等于d的点数
%         [M,~]=find(dd<=0.02);
%         %         求个数faph
%         faph(i,1)=size(M,1);
%     end
%     M=[];
%     i
% end
% x=0.005:0.001:100;
% y=0.0604.*x.^0.8591;
% 
% 
% %  cftool
% 
% figure
% set(gcf,'unit','centimeters','position',[1,2,35,13.5])%%出图位置
% 
% subplot(1,2,1)
% loglog(hplc5_3(:,2),hplc5_3(:,2),'w')
% hold on
% scatter(a_self,a_qaa,10,faph,'filled');
% hold on
% h1=plot(x,y,'r--','LineWidth',2)
% 
% caxis([0 350]) %   限制colorbar显示的最大值和最小值
% colormap(jet);    %%colorbar 类型
% % hc=colorbar; %  画colorbar
% % set(get(hc,'Title'),'string','Density','fontname','Times New Roman','Fontsize',14);
% % set(hc,'FontWeight','bold','ytick',0:100:500,'Fontsize',12,'location','eastoutside');
% set(gca,'position',[0.1,0.20,0.30,0.70])%%图像位置，左下角点及所占比例
% set(gcf,'color','w');
% box on
% axis([0.001 200 0.0001 200])
% % set(gca,'ytick',[1  10   50])
% % set(gca,'xtick',[0.1  1 3 10 20])
% text(0.002,40,'C','FontName','Times New Roman','Fontsize',20 )
% text(0.0015,13,'TChlc=0.1415{\times}TChla^{1.0585} ','FontName','Times New Roman','Fontsize',16)
% text(0.0015,3.1,'{\itR}^2=0.273 ','FontName','Times New Roman','Fontsize',16)
% text(0.0015,0.80,'n=5418','FontName','Times New Roman','Fontsize',16 )
% legend(h1,'Nonlinear fitting','FontName','Times New Roman','Fontsize',14)
% ylabel('Measured TChlc (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
% xlabel('Measured TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
% set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','Black')%'FontWeight','bold',,'xticklabel',[0.001 0.01 0.1 1 10]
% 
% hold on
% % % m*n，转换为一列数组；
% load hplc5.mat




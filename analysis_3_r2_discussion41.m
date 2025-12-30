clc;  
clear all; %清空 

datadir1='D:\hy\paper8\data\finaldata\'; %指所在的文件夹
filelist1=dir([datadir1,'*.mat']); %指定批量数据的类型
k1=length(filelist1); 

 OutputPath='D:\hy\paper8\data\finaldata\1\'; %输出目录


for     s= 1  :  108
        filename1=[datadir1,filelist1(s).name];  
                     load(filename1);
              if size(aaa1,1)==0      
                      num_vaiddata(s)=size(aaa1,1);
           continue
    else
                 aaa1(     find(     isnan(    aaa1(:,1)     )    ),: )  =[]; 
                 apigss1(     find(     isnan(    aaa1(:,1)     )    ),: )  =[]; 
                 Qaa1(     find(     isnan(    aaa1(:,1)     )    ),: )  =[]; 
                 aaa1(     find(     isnan(    aaa1(:,1)     )    ),: )  =[]; 
               

 sta_Qa=[]; sta_apig=[]; value_apig=[]; value_Qa=[];

                 for i=1:size(aaa1,1)
                 a=aaa1(i,:)';
                 b=apigss1(i,:)';
                 c=Qaa1(i,:)';
                 d=circshift(b,1);  %移位函数   1 列移位， 2为行移位
                 [e,lags]=xcorr(a,b,12,'coeff');
%                      figure(1)
%                      subplot(2,1,1)
%                       stem(lags,e)
                   sta_apig(i)=lags(find(abs(e)==max(abs(e))))  ;
                   value_apig(i)=e(find(abs(e)==max(abs(e)))) ;
                 f=circshift(c,1);  %移位函数   1 列移位， 2为行移位
                 lags=[];
                 [g,lags]=xcorr(a,c,12,'coeff');
                 
                  sta_Qa(i)=lags(find(abs(g)==max(abs(g))))  ;
                   value_Qa(i)=g(find(abs(g)==max(abs(g)))) ;
                     %                  hold on  
%                  subplot(2,1,2)
%                      stem(lags,g)
                 end
                 
end

                   j=0;
                  while j<2
                      j=j+1;
                  most1_pig(s,j)=size(find(sta_apig==mode(sta_apig)),2)./size(value_Qa,2);
                  most1_value(s,j)=mode(sta_apig);
                  sta_apig(sta_apig==mode(sta_apig))=[];
                      
                  end
%                   most1_pig(s,1)=size(find(sta_apig==mode(sta_apig)),2)./size(sta_apig,2);
%                   most1_value(s,1)=mode(sta_apig);
%                   sta_apig(sta_apig==mode(sta_apig))=[];
%                   most1_pig(s,2)=size(find(sta_apig==mode(sta_apig)),2)./size(sta_Qa,2);
%                   most1_value(s,2)=mode(sta_apig);
                  
                    j=0;
                  while j<2
                      j=j+1;
                  most2_Qa(s,j)=size(find(sta_Qa==mode(sta_Qa)),2)./size(value_Qa,2);
                  most2_value(s,j)=mode(sta_Qa);
                  sta_Qa(sta_Qa==mode(sta_Qa))=[];
                      
                  end
        
                     s                   
end

x1=[0.01:0.01:0.1];
x2=[0.2:0.1:9.9];
x=[];
x=[x1 x2];

%  bar(x,most1_pig,'stack','DisplayName','most1_pig')
plot(x,most1_pig)
%%
    close all
figure
set(gcf,'unit','centimeters','position',[1,10,33,16])%%出图位置

subplot(1,2,1)
% yyaxis left
 semilogx(x,most1_pig(:,1),'--','Linewidth',1.5,'color',[87 96 105 ]./255)
 hold on
  semilogx(x,most1_pig(:,2),'-','Linewidth',1.5,'color',[87 96 105 ]./255)

 
 axis([0.01 6 0 1])%%坐标轴范围
ylabel('Sample number (n)','FontName','Times New Roman','Fontsize',14,'Color','k')%,'FontWeight','bold'    ,'rotation',270
 set(gca,'FontName','Times New Roman','Fontsize',14,'XColor','Black','YColor','k')%'FontWeight','bold',

% yyaxis right
 semilogx(x,most2_Qa(:,1),'--','Linewidth',1.0,'color','b')
  hold on
  semilogx(x,most2_Qa(:,2),'-','Linewidth',1.0,'color','b')

 axis([0.01 6 0 1])%%坐标轴范围
 
ylabel('Percentage','FontName','Times New Roman','Fontsize',14)%,'FontWeight','bold'    ,'rotation',270
xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','k')%'FontWeight','bold',

%   plot(x',zeros(55,1),'-','Linewidth',1.0,'color','k')
 hl=legend('The first mode of {\ita}_p_i_g^*;','The second mode of {\ita}_p_i_g^*;',...
                    'The first mode of {\itQ}_a^*;','The second mode of {\itQ}_a^*; ') 
set(hl,'location','northoutside')     %'Orientation','horizon'
set(hl,'Box','off');
% % % % % % % % % % % % % % % % % % % % % % % % % % 
subplot(1,2,2)
semilogx(x,'color','none')
hold on
h1= plot(x,most1_value(:,1),'o-','Linewidth',1.0,'color',[87 96 105 ]./255,'MarkerSize',8,'MarkerEdgeColor','r')
 hold on
h2=plot(x,most1_value(:,2),'o-','Linewidth',1.0,'color',[87 96 105 ]./255,'MarkerSize',8,'MarkerEdgeColor','b')
 hold on
 h3=plot(x,most2_value(:,1),'<-','Linewidth',1.0,'color','b','MarkerSize',5,'MarkerEdgeColor','r')
 hold on
h4= plot(x,most2_value(:,2),'>-','Linewidth',1.0,'color','b','MarkerSize',5,'MarkerEdgeColor','b')

 axis([0.01 6 -12 12])%%坐标轴范围
ylabel('Steps for the highest correlation','FontName','Times New Roman','Fontsize',14,'Color','k')%,'FontWeight','bold'    ,'rotation',270

xlabel('TChla (mg m^-^3)','FontName','Times New Roman','Fontsize',14,'Color','black')%,'FontWeight','bold'
set(gca,'FontName','Times New Roman','Fontsize',16,'XColor','Black','YColor','k','ytick',-12:2:12)%'FontWeight','bold',

%   plot(x',zeros(55,1),'-','Linewidth',1.0,'color','k')
 hl=legend([h1,h2,h3,h4],'The first mode of {\ita}_p_i_g^*;','The second mode of {\ita}_p_i_g^*;',...
                    'The first mode of {\itQ}_a^*;','The second mode of {\itQ}_a^*; ') 
set(hl,'location','northoutside')     %'Orientation','horizon'
set(hl,'Box','off');











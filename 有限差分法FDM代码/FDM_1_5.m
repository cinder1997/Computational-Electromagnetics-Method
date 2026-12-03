%% ------ 使用有限差分法求解矩阵波导中的纵向场-TM波 ------ %%
clear;clc;close all;
%% 场源和边界条件设置
h=0.001; %网格步长
N=30;    %X方向网格数
M=20;    %Y方向网格数
a=h*N;   %矩形的宽
b=h*M;   %矩形的高

f=15e9;   %激励波频率
epsilon0=8.854e-12;
mu0=4*pi*1e-7;

%设置四条边上的边界条件
% g_up=zeros(1,M-1);    %第一类边界条件
% g_down=zeros(1,M-1);  %第一类边界条件
% g_left=zeros(1,N-1);  %第一类边界条件
% g_right=zeros(1,N-1); %第一类边界条件
%设置场源分布
% F=zeros(N-1,M-1); 

%% 前处理：网格剖分，偏微分方程和边界条件的离散，导出矩阵方程的系数矩阵A
%构造系数矩阵A
D =full(spdiags([1,-4,1],-1:1,M-1,M-1)); %spdiags用于创建三对角矩阵
I=eye(M-1);
I_midd=eye(N-1);
I_down=full(spdiags([1 0 0],-1:1,N-1,N-1));
I_up=full(spdiags([0 0 1],-1:1,N-1,N-1));
A=full(kron(I_midd,D))+full(kron(I_down,I))+full(kron(I_up,I)); %使用kronecker张量积构造系数矩阵，其形式为三对角矩阵

%% 求解矩阵A的特征值问题A*x=beta*x
[Ez, beta] = eigs(A, 3, 'lm'); %使用matlab自带算法求解矩阵特征值问题，返回A的前3个特征值和特征向量


%% 后处理:计算电场，绘制图像
beta=diag(beta);
kc_1=sqrt(-beta(1)/h^2)         %主模TM11的波数
Ez_1=reshape(Ez(:,1),M-1,N-1);  %主模TM11的纵向场分量
fc_1=1/(2*sqrt(mu0*epsilon0))*sqrt((1/a)^2+(1/b)^2) %计算TM11模的截止频率

%绘制纵向电场
figure;
hpic=heatmap(Ez_1); 
title('矩阵波导的TM11模-纵向电场Ez');

%绘制横向电场和磁场
gamma=sqrt(kc_1^2-(2*pi*f)^2*epsilon0*mu0);
[Ez_gradX,Ez_gradY]=gradient(Ez_1,h,h);
Ex_1=-gamma./(kc_1^2).*Ez_gradX;
Ey_1=-gamma./(kc_1^2).*Ez_gradY;
figure;
[X_mesh,Y_mesh]=meshgrid(linspace(0,a,M-1),linspace(0,b,N-1));
quiver(Ex_1,Ey_1,'b');
title('矩阵波导的TM11模-横向电场');
figure;
Hx_1=-abs(1j*(2*pi*f)*epsilon0/(kc_1^2)).*Ez_gradY;
Hy_1=abs(1j*(2*pi*f)*epsilon0/(kc_1^2)).*Ez_gradX;
quiver(Hx_1,Hy_1,'r');
title('矩阵波导的TM11模-横向磁场');
%% ------ 使用有限差分法求解正方形金属槽内的电位_自定义网格数 ------ %%
%最基础的例子：3*3网格，上边界电位为1，下、左、右边界电位为0，内部无源
clear;clc;close all;
a=1;   %正方形边长
n=4;   %单方向网格数，总网格数为N*N
h=a/n; %网格步长

D=[-4 1 0;1 -4 1;0 1 -4];
I=eye(3);
Z=zeros(3);
A=[D I Z;I D I;Z I D]; %系数矩阵
b=[0 0 0 0 0 0 -1 -1 -1];%包含非齐次项和边界条件的已知量向量

Phi=A\b'; %使用matlab自带算法求解矩阵方程Ax=b
Phi=reshape(Phi,n-1,n-1)';

figure;
hpic=heatmap(Phi); %绘图
hpic.YDisplayData = flip(hpic.YDisplayData); %反转Y轴
title('矩阵金属槽内的电位');

% pcolor(Phi);
% %shading interp;   % 插值着色（更平滑）
% colorbar;
% axis equal tight;
    
% x = linspace(0, a, n-1);
% y = linspace(0, a, n-1);
% imagesc(x,y,Phi);
% colorbar;
% axis xy;     % 反转Y轴
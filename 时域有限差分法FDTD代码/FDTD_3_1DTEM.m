%% --------------------------- 一维TEM波的FDTD模拟  --------------------------- %%
% 计算区域为均匀介质(真空)
% 最外侧截断边界为理想导体边界
clear;clc;close all;
f=3e9;                             %激励频率
exci_mag=1;                        %激励幅度
eps0=8.854e-12;
mu0=4*pi*1e-7;
sigma0=0;
c=sqrt(1/(eps0*mu0));
lambda=c/f;
Lz=10*lambda;                      %计算区域总长
dz=lambda/12;                      %空间步长，需满足数值色散要求
Nz=floor(Lz/dz);
T_total=1/f*40;                    %计算总时长
dt=dz/c;                           %时间步长，需满足CFL稳定性条件
Nt=floor(T_total/dt);

Ex=zeros(Nz+1,1);
Hy=zeros(Nz+1,1);
figure;
h_fig=plot(linspace(0,Lz,Nz+1),Ex);
ylim([-exci_mag*3,exci_mag*3]);
xlabel('z');ylabel('Ex');
title('一维TEM波电场(均匀介质、理想导体边界)');

for n=1:Nt
    %更新磁场
    Hy(1:Nz)=Hy(1:Nz)-dt/mu0.*diff(Ex(1:Nz+1))./dz;

    %更新电场
    Ex(2:Nz)=(2*eps0-sigma0*dt)/(2*eps0+sigma0*dt).*Ex(2:Nz)-(2*dt)/(2*eps0+sigma0*dt).*diff(Hy(1:Nz))./dz;

    %截断边界（理想导体边界)
    Ex(1)=0;
    Ex(Nz+1)=0;

    %添加激励
    Ex(1)=Ex(1)+exci_mag.*sin(2*pi*f*n*dt); %正弦波激励
    % Ex(1)=Ex(1)+exci_mag.*exp(-4*pi*((n*dt-T_total/10)/(T_total/10))^2); %高斯脉冲激励

    %更新图像
    set(h_fig,'YData',Ex');
    drawnow;
    pause(0.02);
end
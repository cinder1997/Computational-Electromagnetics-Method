%% --------------------------- 二维TE波的FDTD模拟  --------------------------- %%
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
Lx=10*lambda;                      %计算区域总长
Ly=10*lambda;
dx=lambda/12;                      %空间步长，需满足数值色散要求
dy=lambda/12;
Nx=floor(Lx/dx);
Ny=floor(Ly/dy);
T_total=1/f*20;                    %计算总时长
dt=1/(c*sqrt((1/dx)^2+(1/dy)^2));  %时间步长，需满足CFL稳定性条件
Nt=floor(T_total/dt);

Hz=zeros(Nx+1,Ny+1);
Ex=zeros(Nx+1,Ny+1);
Ey=zeros(Nx+1,Ny+1);
figure;
h_fig=imagesc([0 Lx],[0 Ly],Hz');
clim([-exci_mag/5,exci_mag/5]);
set(gca, 'YDir', 'normal');
axis equal tight;
colorbar;
xlabel('x');ylabel('y');
title('二维TE波磁场（均匀介质、理想导体边界）');

for n=1:Nt
    %更新磁场
    Hz(1:Nx,1:Ny)=Hz(1:Nx,1:Ny)-dt/mu0.*( diff(Ey(1:Nx+1,1:Ny),1,1)./dx-diff(Ex(1:Nx,1:Ny+1),1,2)./dy );

    %更新电场
    Ex(1:Nx,2:Ny)=(2*eps0-sigma0*dt)/(2*eps0+sigma0*dt).*Ex(1:Nx,2:Ny)+(2*dt)/(2*eps0+sigma0*dt).*diff(Hz(1:Nx,1:Ny),1,2)./dy;
    Ey(2:Nx,1:Ny)=(2*eps0-sigma0*dt)/(2*eps0+sigma0*dt).*Ey(2:Nx,1:Ny)-(2*dt)/(2*eps0+sigma0*dt).*diff(Hz(1:Nx,1:Ny),1,1)./dx;

    %截断边界（理想导体边界)
    Ex(:,1)=0;
    Ex(:,Ny+1)=0;
    Ey(1,:)=0;
    Ey(Nx+1,:)=0;

    %添加激励
    Hz(floor(Nx/2),floor(Ny/2))=Hz(floor(Nx/2),floor(Ny/2))+exci_mag.*sin(2*pi*f*n*dt); %正弦波激励
    % Hz(floor(Nx/2),floor(Ny/2))=Hz(floor(Nx/2),floor(Ny/2))+exci_mag.*exp(-4*pi*((n*dt-T_total/10)/(T_total/10))^2); %高斯脉冲激励

    %更新图像
    set(h_fig,'cdata',Hz');
    drawnow;
    pause(0.02);
end
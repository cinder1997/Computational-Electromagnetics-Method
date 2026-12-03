%% --------------------------- 二维TM波的FDTD模拟  --------------------------- %%
% 计算区域为非均匀介质(非色散、各向同性)
% 最外侧截断边界为一阶吸收边界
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

Ez=zeros(Nx+1,Ny+1);
Hx=zeros(Nx+1,Ny+1);
Hy=zeros(Nx+1,Ny+1);
figure;
h_fig=imagesc([0 Lx],[0 Ly],Ez');
clim([-exci_mag/5,exci_mag/5]);
set(gca, 'YDir', 'normal');
axis equal tight;
colorbar;
xlabel('x');ylabel('y');
title('二维TM波电场（非均匀介质、一阶吸收边界）');

%设置计算区域的电磁参数
eps_r=ones(Nx+1,Ny+1);
mu_r=ones(Nx+1,Ny+1);
sigma=zeros(Nx+1,Ny+1);
%设置非均匀介质
% eps_r(floor(Nx/2+Nx/8):floor(Nx/2+Nx/8+Nx/4),floor(Ny/2-Ny/4):floor(Ny/2-Ny/4+Ny/2))=5; %电介质
sigma(floor(Nx/2+Nx/8):floor(Nx/2+Nx/8+Nx/4),floor(Ny/2-Ny/4):floor(Ny/2-Ny/4+Ny/2))=1e7; %导体
rectangle('Position', [Lx/2+Lx/8,Ly/2-Ly/4,Lx/4,Ly/2],'EdgeColor', 'r', 'LineWidth', 1,'LineStyle', '-');%绘制非均匀介质轮廓
%计算等效电磁参数
c=sqrt(1./(eps0.*eps_r.*mu0.*mu_r));
eps_effz=eps0.*( eps_r(1:Nx-1,1:Ny-1)+eps_r(2:Nx,1:Ny-1)+eps_r(1:Nx-1,2:Ny)+eps_r(2:Nx,2:Ny) )./4;
sigma_effz=( sigma(1:Nx-1,1:Ny-1)+sigma(2:Nx,1:Ny-1)+sigma(1:Nx-1,2:Ny)+sigma(2:Nx,2:Ny) )./4;
mu_effx=mu0.*( mu_r(1:Nx-1,1:Ny)+mu_r(2:Nx,1:Ny) )./2;
mu_effy=mu0.*( mu_r(1:Nx,1:Ny-1)+mu_r(1:Nx,2:Ny) )./2;

for n=1:Nt
    %更新磁场
    Hx(2:Nx,1:Ny)=Hx(2:Nx,1:Ny)-dt./mu_effx.*diff(Ez(2:Nx,:),1,2)./dy;
    Hy(1:Nx,2:Ny)=Hy(1:Nx,2:Ny)+dt./mu_effy.*diff(Ez(:,2:Ny),1,1)./dx;

    %更新电场
    Ez_save=Ez;
    Ez(2:Nx,2:Ny)=(2.*eps_effz-sigma_effz.*dt)./(2.*eps_effz+sigma_effz.*dt).*Ez(2:Nx,2:Ny)+...
        (2*dt)./(2.*eps_effz+sigma_effz.*dt).*( diff(Hy(1:Nx,2:Ny),1,1)./dx-diff(Hx(2:Nx,1:Ny),1,2)./dy );

    %截断边界（一阶吸收边界)
    Ez(1,2:Ny)=(dx-c(1,2:Ny).*dt)./(c(1,2:Ny).*dt+dx).*Ez(1,2:Ny)+(c(1,2:Ny).*dt-dx)./(c(1,2:Ny).*dt+dx).*Ez(2,2:Ny)+Ez_save(2,2:Ny);
    Ez(Nx+1,2:Ny)=(dx-c(Nx,2:Ny).*dt)./(c(Nx,2:Ny).*dt+dx).*Ez(Nx+1,2:Ny)+(c(Nx,2:Ny).*dt-dx)./(c(Nx,2:Ny).*dt+dx).*Ez(Nx,2:Ny)+Ez_save(Nx,2:Ny);
    Ez(2:Nx,1)=(dy-c(2:Nx,1).*dt)./(c(2:Nx,1).*dt+dy).*Ez(2:Nx,1)+(c(2:Nx,1).*dt-dy)./(c(2:Nx,1).*dt+dy).*Ez(2:Nx,2)+Ez_save(2:Nx,2);
    Ez(2:Nx,Ny+1)=(dy-c(2:Nx,Ny).*dt)./(c(2:Nx,Ny).*dt+dy).*Ez(2:Nx,Ny+1)+(c(2:Nx,Ny).*dt-dy)./(c(2:Nx,Ny).*dt+dy).*Ez(2:Nx,Ny)+Ez_save(2:Nx,Ny);

    %添加激励
    Ez(floor(Nx/2),floor(Ny/2))=Ez(floor(Nx/2),floor(Ny/2))+exci_mag.*sin(2*pi*f*n*dt); %正弦波激励
    % Ez(floor(Ny/2),floor(Nx/2))=Ez(floor(Ny/2),floor(Nx/2))+exci_mag.*exp(-4*pi*((n*dt-T_total/10)/(T_total/10))^2); %高斯脉冲激励

    %更新图像
    set(h_fig,'cdata',Ez');
    drawnow;
    pause(0.02);
end
%% --------------------------- 一维TEM波的FDTD模拟  --------------------------- %%
% 计算区域为非均匀介质(非色散、各向同性)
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
title('一维TEM波电场（非均匀介质、理想导体边界）');

%设置计算区域的电磁参数
eps_r=ones(Nz+1,1);
mu_r=ones(Nz+1,1);
sigma_r=zeros(Nz+1,1);
%设置非均匀介质
eps_r(floor(Nz/2):floor(Nz/2+Nz/4))=5; %电介质
% sigma_r(floor(Nz/2):floor(Nz/2+Nz/4))=1e7; %导体
xline([Lz/2 Lz/2+Lz/4], '--m', 'LabelOrientation', 'horizontal', 'FontSize', 12);%绘制非均匀介质轮廓
%计算等效电磁参数
eps_effx=eps0.*(eps_r(1:Nz-1)+eps_r(2:Nz))./2;
mu_effy=mu0.*mu_r(1:Nz);
sigma_effx=(sigma_r(1:Nz-1)+sigma_r(2:Nz))./2;

for n=1:Nt
    %更新磁场
    Hy(1:Nz)=Hy(1:Nz)-dt./mu_effy.*diff(Ex(1:Nz+1))./dz;

    %更新电场
    Ex(2:Nz)=(2.*eps_effx-sigma_effx.*dt)./(2.*eps_effx+sigma_effx.*dt).*Ex(2:Nz)-...
        (2*dt)./(2.*eps_effx+sigma_effx.*dt).*diff(Hy(1:Nz))./dz;

    %截断边界（理想导体边界)
    Ex(1)=0;
    Ex(Nz+1)=0;

    %添加激励
    % Ex(1)=Ex(1)+exci_mag.*sin(2*pi*f*n*dt); %正弦波激励
    Ex(1)=Ex(1)+exci_mag.*exp(-4*pi*((n*dt-T_total/10)/(T_total/10))^2); %高斯脉冲激励

    %更新图像
    set(h_fig,'YData',Ex');
    drawnow;
    pause(0.02);
end
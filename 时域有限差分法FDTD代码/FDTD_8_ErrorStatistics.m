%% --------------------------- 一维TEM波的FDTD模拟-统计长时间下的数值误差  --------------------------- %%
% 计算区域为均匀介质(真空)
% 最外侧截断边界为一阶吸收边界
clear;clc;close all;
f=3e9;                             %激励频率
exci_mag=1;                        %激励幅度
eps0=8.854e-12;
mu0=4*pi*1e-7;
sigma0=0;
c=sqrt(1/(eps0*mu0));
lambda=c/f;
k=2*pi/lambda;                     %解析波数
Lz=10*lambda;                      %计算区域总长
dz=lambda/12;                      %空间步长，需满足数值色散要求
Nz=floor(Lz/dz);
z=dz.*(0:1:Nz)';
T_total=1/f*100;                   %计算总时长
dt=dz/c;                           %时间步长，需满足CFL稳定性条件
Nt=floor(T_total/dt);
t=dt.*(1:1:Nt+1)';
error=zeros(1,length(t));

Ex=zeros(Nz+1,1);
Hy=zeros(Nz+1,1);
Ex_Analysis=cos(k.*z-pi/2);
figure;
h_fig=plot(z,Ex,'b',z,Ex_Analysis,'r--');
ylim([-exci_mag*2,exci_mag*2]);%设置颜色范围，防止闪烁
legend('数值解','解析解');
xlabel('z');ylabel('Ex');
title('一维TEM波电场（均匀介质、一阶吸收边界）');

for n=1:Nt
    %更新磁场
    Hy(1:Nz)=Hy(1:Nz)-dt/mu0.*diff(Ex(1:Nz+1))./dz;

    %更新电场
    Ex_save=Ex;
    Ex(2:Nz)=(2*eps0-sigma0*dt)/(2*eps0+sigma0*dt).*Ex(2:Nz)-...
        (2*dt)/(2*eps0+sigma0*dt).*diff(Hy(1:Nz))./dz;

    %截断边界（右侧为一阶吸收边界)
    Ex(1)=0;
    Ex(Nz+1)=(dz-c.*dt)./(c.*dt+dz).*Ex(Nz+1)+(c.*dt-dz)./(c.*dt+dz).*Ex(Nz)+Ex_save(Nz);

    %添加激励
    Ex(1)=Ex(1)+exci_mag.*sin(2*pi*f*n*dt); %正弦波激励
    % Ex(1)=Ex(1)+exci_mag.*exp(-4*pi*((n*dt-T_total/10)/(T_total/10))^2); %高斯脉冲激励

    %计算数值解与解析解之间的误差
    pahse_difference=z-c*n*dt;
    is_arrive=pahse_difference;
    is_arrive(pahse_difference<=0)=1;
    is_arrive(pahse_difference>0)=0;
    Ex_Analysis=sin(2*pi*f*n*dt-k.*z).*is_arrive;  % 解析解
    error(n) = norm(Ex_Analysis - Ex);             % 均匀根误差

    %更新图像
    set(h_fig(1),'YData',Ex');
    set(h_fig(2),'YData',Ex_Analysis');
    drawnow;
    pause(0.02);
end

figure;
plot(t,error);
xlabel('t');ylabel('error');
title('数值误差');
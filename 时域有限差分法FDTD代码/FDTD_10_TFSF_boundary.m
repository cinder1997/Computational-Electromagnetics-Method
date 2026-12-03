%% --------------------------- 二维TM波的FDTD模拟  --------------------------- %%
% 计算区域为非均匀介质(非色散、各向同性)
% 最外侧截断边界为坐标伸缩完全匹配层CPML
% 实现总场-散射场连接边界条件
clear;clc;close all;
f=3e9;                             %激励频率
exci_mag=1;                        %激励幅度
eps0=8.854e-12;
mu0=4*pi*1e-7;
sigma0=0;
c=sqrt(1/(eps0*mu0));
lambda=c/f;
Lx=20*lambda;                      %计算区域总长
Ly=20*lambda;
dx=lambda/12;                      %空间步长，需满足数值色散要求
dy=lambda/12;
Nx=floor(Lx/dx);
Ny=floor(Ly/dy);
T_total=1/f*40;                    %计算总时长
dt=1/(c*sqrt((1/dx)^2+(1/dy)^2));  %时间步长，需满足CFL稳定性条件
Nt=floor(T_total/dt);

%设置右侧CPML参数
Ncpml=10;%CPML厚度
m=4;
kappa_max=8;
kappaR_x=1+(kappa_max-1).*((1:Ncpml)'/Ncpml).^m;
sigma_max=(m+1)/(sqrt(1)*150*pi*dx);
sigmaR_x=sigma_max.*((1:Ncpml)'/Ncpml).^m;
a_max=0.05;
aR_x=a_max.*((1:Ncpml)'/Ncpml).^m;
expR_x=exp(-(sigmaR_x./(eps0.*kappaR_x)+aR_x./eps0).*dt);
cR_x=sigmaR_x./(sigmaR_x.*kappaR_x+(kappaR_x.^2).*aR_x).*(expR_x-1);
psiR_Hixz=0;%入射场卷积项
psiR_Eixy=0;
psiR_Hxz=0;%散射场卷积项
psiR_Exy=0;
%设置左侧CPML参数
kappaL_x=flip(kappaR_x);
sigmaL_x=flip(sigmaR_x);
aL_x=flip(aR_x);
expL_x=flip(expR_x);
cL_x=flip(cR_x);
psiL_Hixz=0;
psiL_Eixy=0;
psiL_Hxz=0;
psiL_Exy=0;
%设置上方CPML参数
kappaU_y=kappaR_x';
sigmaU_y=sigmaR_x';
aU_y=aR_x';
expU_y=expR_x';
cU_y=cR_x';
psiU_Hiyz=0;
psiU_Eiyx=0;
psiU_Hyz=0;
psiU_Eyx=0;
%设置下方CPML参数
kappaD_y=flip(kappaU_y);
sigmaD_y=flip(sigmaU_y);
aD_y=flip(aU_y);
expD_y=flip(expU_y);
cD_y=flip(cU_y);
psiD_Hiyz=0;
psiD_Eiyx=0;
psiD_Hyz=0;
psiD_Eyx=0;

%定义入射场
Ez_i=zeros(Nx+1,Ny+1);
Hx_i=zeros(Nx+1,Ny+1);
Hy_i=zeros(Nx+1,Ny+1);
%定义总场和散射场
Ez=zeros(Nx+1,Ny+1); 
Hx=zeros(Nx+1,Ny+1);
Hy=zeros(Nx+1,Ny+1);
Nc=30;%总场-散射场连接边界的位置
figure;
subplot(1,2,1);
h1_fig=imagesc([0 Lx],[0 Ly],Ez_i');
clim([-exci_mag/10,exci_mag/10]);
colorbar;axis equal tight;set(gca, 'YDir', 'normal');
xlabel('x');ylabel('y');
title('二维TM波入射电场（线源激励）');
rectangle('Position', [Lx*(Ncpml/(Nx+1)),Ly*(Ncpml/(Ny+1)),Lx*((Nx+1-2*Ncpml)/(Nx+1)),Ly*((Ny+1-2*Ncpml)/(Ny+1))]...
            ,'EdgeColor', 'g', 'LineWidth', 1,'LineStyle', '-');  %绘制CPML轮廓
subplot(1,2,2);
h2_fig=imagesc([0 Lx],[0 Ly],Ez');
clim([-exci_mag/10,exci_mag/10]);
colorbar;axis equal tight;set(gca, 'YDir', 'normal');
xlabel('x');ylabel('y');
title('二维TM波总电场和散射电场（线源激励）');
rectangle('Position', [Lx*(Ncpml/(Nx+1)),Ly*(Ncpml/(Ny+1)),Lx*((Nx+1-2*Ncpml)/(Nx+1)),Ly*((Ny+1-2*Ncpml)/(Ny+1))]...
            ,'EdgeColor', 'g', 'LineWidth', 1,'LineStyle', '-');  %绘制CPML轮廓
rectangle('Position', [Lx*(Nc/(Nx+1)),Ly*(Nc/(Ny+1)),Lx*((Nx+1-2*Nc)/(Nx+1)),Ly*((Ny+1-2*Nc)/(Ny+1))]...
            ,'EdgeColor', 'b', 'LineWidth', 1,'LineStyle', '-');  %绘制总场-散射场连接边界

%设置区域内的电磁参数
eps_r=ones(Nx+1,Ny+1);
mu_r=ones(Nx+1,Ny+1);
sigma=zeros(Nx+1,Ny+1);
%设置非均匀介质(非均匀介质要放置在总场区,总场区坐标范围[Nc+1:Nx+1-Nc,Nc+1:Ny+1-Nc])
% eps_r(floor(Nx/2-Nx/8):floor(Nx/2+Nx/8),floor(Ny/2-Ny/8):floor(Ny/2+Ny/8))=5; %电介质
sigma(floor(Nx/2-Nx/8):floor(Nx/2+Nx/8),floor(Ny/2-Ny/8):floor(Ny/2+Ny/8))=1e7;%导体
rectangle('Position', [Lx/2-Lx/8,Ly/2-Ly/8,Lx/4,Ly/4],'EdgeColor', 'r', 'LineWidth', 1,'LineStyle', '-');%绘制非均匀介质轮廓
%计算等效电磁参数
eps_effz=eps0.*( eps_r(1:Nx-1,1:Ny-1)+eps_r(2:Nx,1:Ny-1)+eps_r(1:Nx-1,2:Ny)+eps_r(2:Nx,2:Ny) )./4;
sigma_effz=( sigma(1:Nx-1,1:Ny-1)+sigma(2:Nx,1:Ny-1)+sigma(1:Nx-1,2:Ny)+sigma(2:Nx,2:Ny) )./4;
mu_effx=mu0.*( mu_r(1:Nx-1,1:Ny)+mu_r(2:Nx,1:Ny) )./2;
mu_effy=mu0.*( mu_r(1:Nx,1:Ny-1)+mu_r(1:Nx,2:Ny) )./2;

for n=1:Nt
    %更新入射磁场
    Hx_i(2:Nx,1:Ny)=Hx_i(2:Nx,1:Ny)-dt./mu0.*diff(Ez_i(2:Nx,:),1,2)./dy;
    Hy_i(1:Nx,2:Ny)=Hy_i(1:Nx,2:Ny)+dt./mu0.*diff(Ez_i(:,2:Ny),1,1)./dx;
    Hy_i(Nx+1-Ncpml:Nx,2:Ny)=Hy_i(Nx+1-Ncpml:Nx,2:Ny)+dt./mu_effy(Nx+1-Ncpml:Nx,:).*((1./kappaR_x-1).*diff(Ez_i(Nx+1-Ncpml:Nx+1,2:Ny),1,1)./dx+psiR_Hixz); %处理右侧CPML入射磁场
    Hy_i(1:Ncpml,2:Ny)= Hy_i(1:Ncpml,2:Ny)+dt./mu_effy(1:Ncpml,:).*((1./kappaL_x-1).*diff(Ez_i(1:Ncpml+1,2:Ny),1,1)./dx+psiL_Hixz);                        %处理左侧CPML入射磁场
    Hx_i(2:Nx,Ny+1-Ncpml:Ny)=Hx_i(2:Nx,Ny+1-Ncpml:Ny)-dt./mu_effx(:,Ny+1-Ncpml:Ny).*((1./kappaU_y-1).*diff(Ez_i(2:Nx,Ny+1-Ncpml:Ny+1),1,2)./dy+psiU_Hiyz); %处理上侧CPML入射磁场
    Hx_i(2:Nx,1:Ncpml)= Hx_i(2:Nx,1:Ncpml)-dt./mu_effx(:,1:Ncpml).*((1./kappaD_y-1).*diff(Ez_i(2:Nx,1:Ncpml+1),1,2)./dy+psiD_Hiyz);                        %处理下侧CPML入射磁场
    psiR_Eixy=cR_x.*diff(Hy_i(Nx-Ncpml:Nx,2:Ny),1,1)./dx+expR_x.*psiR_Eixy;
    psiL_Eixy=cL_x(2:Ncpml).*diff(Hy_i(1:Ncpml,2:Ny),1,1)./dx+expL_x(2:Ncpml).*psiL_Eixy;
    psiU_Eiyx=cU_y.*diff(Hx_i(2:Nx,Ny-Ncpml:Ny),1,2)./dy+expU_y.*psiU_Eiyx;
    psiD_Eiyx=cD_y(2:Ncpml).*diff(Hx_i(2:Nx,1:Ncpml),1,2)./dy+expD_y(2:Ncpml).*psiD_Eiyx;
    %更新入射电场
    Ez_i(2:Nx,2:Ny)=(2.*eps0-sigma0.*dt)./(2.*eps0+sigma0.*dt).*Ez_i(2:Nx,2:Ny)+...
                (2*dt)./(2.*eps0+sigma0.*dt).*( diff(Hy_i(1:Nx,2:Ny),1,1)./dx-diff(Hx_i(2:Nx,1:Ny),1,2)./dy );
    Ez_i(Nx+1-Ncpml:Nx,2:Ny)=Ez_i(Nx+1-Ncpml:Nx,2:Ny)+(2.*dt)./(2.*eps_effz(Nx-Ncpml:Nx-1,:)+sigma_effz(Nx-Ncpml:Nx-1,:).*dt).*( (1./kappaR_x-1).*diff(Hy_i(Nx-Ncpml:Nx,2:Ny),1,1)./dx+psiR_Eixy); %处理右侧CPML入射电场
    Ez_i(2:Ncpml,2:Ny)=Ez_i(2:Ncpml,2:Ny)+(2.*dt)./(2.*eps_effz(1:Ncpml-1,:)+sigma_effz(1:Ncpml-1,:).*dt).*( (1./kappaL_x(2:Ncpml)-1).*diff(Hy_i(1:Ncpml,2:Ny),1,1)./dx+psiL_Eixy);                %处理左侧CPML入射电场
    Ez_i(2:Nx,Ny+1-Ncpml:Ny)=Ez_i(2:Nx,Ny+1-Ncpml:Ny)-(2.*dt)./(2.*eps_effz(:,Ny-Ncpml:Ny-1)+sigma_effz(:,Ny-Ncpml:Ny-1).*dt).*( (1./kappaU_y-1).*diff(Hx_i(2:Nx,Ny-Ncpml:Ny),1,2)./dy+psiU_Eiyx); %处理上侧CPML入射电场
    Ez_i(2:Nx,2:Ncpml)=Ez_i(2:Nx,2:Ncpml)-(2.*dt)./(2.*eps_effz(:,1:Ncpml-1)+sigma_effz(:,1:Ncpml-1).*dt).*( (1./kappaD_y(2:Ncpml)-1).*diff(Hx_i(2:Nx,1:Ncpml),1,2)./dy+psiD_Eiyx);                %处理下侧CPML入射电场
    psiR_Hixz=cR_x.*diff(Ez_i(Nx+1-Ncpml:Nx+1,2:Ny),1,1)./dx+expR_x.*psiR_Hixz;
    psiL_Hixz=cL_x.*diff(Ez_i(1:Ncpml+1,2:Ny),1,1)./dx+expL_x.*psiL_Hixz;
    psiU_Hiyz=cU_y.*diff(Ez_i(2:Nx,Ny+1-Ncpml:Ny+1),1,2)./dy+expU_y.*psiU_Hiyz;
    psiD_Hiyz=cD_y.*diff(Ez_i(2:Nx,1:Ncpml+1),1,2)./dy+expD_y.*psiD_Hiyz;
    %添加激励(激励要放置在散射场区)
    Ez_i(floor(Ncpml+(Nc-Ncpml)/2),floor(Ny/2))=Ez_i(floor(Ncpml+(Nc-Ncpml)/2),floor(Ny/2))+exci_mag.*sin(2*pi*f*n*dt);   %正弦波激励


    %更新总磁场、散射磁场
    Hx(2:Nx,1:Ny)=Hx(2:Nx,1:Ny)-dt./mu_effx.*diff(Ez(2:Nx,:),1,2)./dy;
    Hy(1:Nx,2:Ny)=Hy(1:Nx,2:Ny)+dt./mu_effy.*diff(Ez(:,2:Ny),1,1)./dx;
    Hy(Nx+1-Ncpml:Nx,2:Ny)=Hy(Nx+1-Ncpml:Nx,2:Ny)+dt./mu_effy(Nx+1-Ncpml:Nx,:).*((1./kappaR_x-1).*diff(Ez(Nx+1-Ncpml:Nx+1,2:Ny),1,1)./dx+psiR_Hxz); %处理右侧CPML散射磁场
    Hy(1:Ncpml,2:Ny)= Hy(1:Ncpml,2:Ny)+dt./mu_effy(1:Ncpml,:).*((1./kappaL_x-1).*diff(Ez(1:Ncpml+1,2:Ny),1,1)./dx+psiL_Hxz);                        %处理左侧CPML散射磁场
    Hx(2:Nx,Ny+1-Ncpml:Ny)=Hx(2:Nx,Ny+1-Ncpml:Ny)-dt./mu_effx(:,Ny+1-Ncpml:Ny).*((1./kappaU_y-1).*diff(Ez(2:Nx,Ny+1-Ncpml:Ny+1),1,2)./dy+psiU_Hyz); %处理上侧CPML散射磁场
    Hx(2:Nx,1:Ncpml)= Hx(2:Nx,1:Ncpml)-dt./mu_effx(:,1:Ncpml).*((1./kappaD_y-1).*diff(Ez(2:Nx,1:Ncpml+1),1,2)./dy+psiD_Hyz);                        %处理下侧CPML散射磁场
    psiR_Exy=cR_x.*diff(Hy(Nx-Ncpml:Nx,2:Ny),1,1)./dx+expR_x.*psiR_Exy;
    psiL_Exy=cL_x(2:Ncpml).*diff(Hy(1:Ncpml,2:Ny),1,1)./dx+expL_x(2:Ncpml).*psiL_Exy;
    psiU_Eyx=cU_y.*diff(Hx(2:Nx,Ny-Ncpml:Ny),1,2)./dy+expU_y.*psiU_Eyx;
    psiD_Eyx=cD_y(2:Ncpml).*diff(Hx(2:Nx,1:Ncpml),1,2)./dy+expD_y(2:Ncpml).*psiD_Eyx;
    %更新总电场、散射电场
    Ez(2:Nx,2:Ny)=(2.*eps_effz-sigma_effz.*dt)./(2.*eps_effz+sigma_effz.*dt).*Ez(2:Nx,2:Ny)+...
                (2*dt)./(2.*eps_effz+sigma_effz.*dt).*( diff(Hy(1:Nx,2:Ny),1,1)./dx-diff(Hx(2:Nx,1:Ny),1,2)./dy );
    Ez(Nx+1-Ncpml:Nx,2:Ny)=Ez(Nx+1-Ncpml:Nx,2:Ny)+(2.*dt)./(2.*eps_effz(Nx-Ncpml:Nx-1,:)+sigma_effz(Nx-Ncpml:Nx-1,:).*dt).*( (1./kappaR_x-1).*diff(Hy(Nx-Ncpml:Nx,2:Ny),1,1)./dx+psiR_Exy); %处理右侧CPML散射电场
    Ez(2:Ncpml,2:Ny)=Ez(2:Ncpml,2:Ny)+(2.*dt)./(2.*eps_effz(1:Ncpml-1,:)+sigma_effz(1:Ncpml-1,:).*dt).*( (1./kappaL_x(2:Ncpml)-1).*diff(Hy(1:Ncpml,2:Ny),1,1)./dx+psiL_Exy);                %处理左侧CPML散射电场
    Ez(2:Nx,Ny+1-Ncpml:Ny)=Ez(2:Nx,Ny+1-Ncpml:Ny)-(2.*dt)./(2.*eps_effz(:,Ny-Ncpml:Ny-1)+sigma_effz(:,Ny-Ncpml:Ny-1).*dt).*( (1./kappaU_y-1).*diff(Hx(2:Nx,Ny-Ncpml:Ny),1,2)./dy+psiU_Eyx); %处理上侧CPML散射电场
    Ez(2:Nx,2:Ncpml)=Ez(2:Nx,2:Ncpml)-(2.*dt)./(2.*eps_effz(:,1:Ncpml-1)+sigma_effz(:,1:Ncpml-1).*dt).*( (1./kappaD_y(2:Ncpml)-1).*diff(Hx(2:Nx,1:Ncpml),1,2)./dy+psiD_Eyx);                %处理下侧CPML散射电场
    psiR_Hxz=cR_x.*diff(Ez(Nx+1-Ncpml:Nx+1,2:Ny),1,1)./dx+expR_x.*psiR_Hxz;
    psiL_Hxz=cL_x.*diff(Ez(1:Ncpml+1,2:Ny),1,1)./dx+expL_x.*psiL_Hxz;
    psiU_Hyz=cU_y.*diff(Ez(2:Nx,Ny+1-Ncpml:Ny+1),1,2)./dy+expU_y.*psiU_Hyz;
    psiD_Hyz=cD_y.*diff(Ez(2:Nx,1:Ncpml+1),1,2)./dy+expD_y.*psiD_Hyz;
    %总场-散射场连接边界
    Ez(Nc+1,Nc+1:Ny+1-Nc)=Ez(Nc+1,Nc+1:Ny+1-Nc)-dt./eps0.*Hy_i(Nc,Nc+1:Ny+1-Nc)./dx;            %左侧电场连接边界
    Ez(Nx+2-Nc,Nc+1:Ny+1-Nc)=Ez(Nx+2-Nc,Nc+1:Ny+1-Nc)+dt./eps0.*Hy_i(Nx+1-Nc,Nc+1:Ny+1-Nc)./dx; %右侧电场连接边界
    Ez(Nc+1:Nx+1-Nc,Nc+1)=Ez(Nc+1:Nx+1-Nc,Nc+1)+dt./eps0.*Hx_i(Nc+1:Nx+1-Nc,Nc)./dy;            %下侧电场连接边界
    Ez(Nc+1:Nx+1-Nc,Ny+2-Nc)=Ez(Nc+1:Nx+1-Nc,Ny+2-Nc)-dt./eps0.*Hx_i(Nc+1:Nx+1-Nc,Ny+1-Nc)./dy; %上侧电场连接边界
    Hy(Nc,Nc+1:Ny+1-Nc)=Hy(Nc,Nc+1:Ny+1-Nc)-dt./mu0.*Ez_i(Nc+1,Nc+1:Ny+1-Nc)./dx;               %左侧磁场连接边界
    Hy(Nx+1-Nc,Nc+1:Ny+1-Nc)=Hy(Nx+1-Nc,Nc+1:Ny+1-Nc)+dt./mu0.*Ez_i(Nx+2-Nc,Nc+1:Ny+1-Nc)./dx;  %右侧磁场连接边界
    Hx(Nc+1:Nx+1-Nc,Nc)=Hx(Nc+1:Nx+1-Nc,Nc)+dt./mu0.*Ez_i(Nc+1:Nx+1-Nc,Nc+1)./dy;               %下侧磁场连接边界
    Hx(Nc+1:Nx+1-Nc,Ny+1-Nc)=Hx(Nc+1:Nx+1-Nc,Ny+1-Nc)-dt./mu0.*Ez_i(Nc+1:Nx+1-Nc,Ny+2-Nc)./dy;  %上侧磁场连接边界

    %更新图像
    subplot(1,2,1); 
    set(h1_fig,'cdata',Ez_i');
    subplot(1,2,2); 
    set(h2_fig,'cdata',Ez');
    drawnow;
    % pause(0.02);
end
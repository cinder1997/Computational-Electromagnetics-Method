%% --------------------------- 二维TM波的FDTD模拟  --------------------------- %%
% 计算区域为非均匀介质(非色散、各向同性)
% 最外侧截断边界为坐标伸缩完全匹配层CPML
% 实现总场-散射场连接边界条件，并引入平面波激励
% 引入远场外推边界，实现近场外推远场，并由此计算雷达散射截面RCS
clear;clc;close all;
f=3e9;                             %激励频率
exci_mag=1;                        %激励幅度
eps0=8.854e-12;
mu0=4*pi*1e-7;
sigma0=0;
c0=sqrt(1/(eps0*mu0));
lambda=c0/f;
Lx=10*lambda;                      %计算区域总长
Ly=10*lambda;
dx=lambda/20;                      %空间步长，需满足数值色散要求
dy=lambda/20;
Nx=floor(Lx/dx);
Ny=floor(Ly/dy);
T_total=1/f*40;                    %计算总时长
dt=1/(c0*sqrt((1/dx)^2+(1/dy)^2)); %时间步长，需满足CFL稳定性条件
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
psiR_Hxz=0;%散射场卷积项
psiR_Exy=0;
%设置左侧CPML参数
kappaL_x=flip(kappaR_x);
sigmaL_x=flip(sigmaR_x);
aL_x=flip(aR_x);
expL_x=flip(expR_x);
cL_x=flip(cR_x);
psiL_Hxz=0;
psiL_Exy=0;
%设置上方CPML参数
kappaU_y=kappaR_x';
sigmaU_y=sigmaR_x';
aU_y=aR_x';
expU_y=expR_x';
cU_y=cR_x';
psiU_Hyz=0;
psiU_Eyx=0;
%设置下方CPML参数
kappaD_y=flip(kappaU_y);
sigmaD_y=flip(sigmaU_y);
aD_y=flip(aU_y);
expD_y=flip(expU_y);
cD_y=flip(cU_y);
psiD_Hyz=0;
psiD_Eyx=0;

%定义一维入射场
dy1=dy;
Ny1=floor(sqrt(Nx^2+Ny^2));
Ez1_i=zeros(Ny1+1,1);            
Hx1_i=zeros(Ny1+1,1);
window=hann(Nt);%窗函数，给激励信号加窗以降低频谱泄露
%定义二维入射场
Ez_i=zeros(Nx+1,Ny+1);            
Hx_i=zeros(Nx+1,Ny+1);
Hy_i=zeros(Nx+1,Ny+1);
phi=0;%平面波入射角度
[grid_j,grid_i]=meshgrid(Ncpml+1:Ny-Ncpml,Ncpml+1:Nx-Ncpml);
k_Ez=((grid_i.*dx-Lx/2).*cos(phi)+(grid_j.*dy-Ly/2).*sin(phi)+Ny1*dy1/2)./dy1;  %计算二维平面波与一维平面波的映射系数
p_Ez=floor(k_Ez);
w_Ez=k_Ez-p_Ez; 
%定义二维总场和散射场
Ez=zeros(Nx+1,Ny+1);    
Hx=zeros(Nx+1,Ny+1);
Hy=zeros(Nx+1,Ny+1);
Nc=30;%总场-散射场连接边界的位置
figure;
subplot(1,2,1);
h1_fig=imagesc([0 Lx],[0 Ly],Ez_i');
clim([-exci_mag*2,exci_mag*2]);
colorbar;axis equal tight;set(gca, 'YDir', 'normal');
xlabel('x');ylabel('y');
title('二维TM波入射电场(平面波激励)');
rectangle('Position', [Lx*(Ncpml/(Nx+1)),Ly*(Ncpml/(Ny+1)),Lx*((Nx+1-2*Ncpml)/(Nx+1)),Ly*((Ny+1-2*Ncpml)/(Ny+1))]...
            ,'EdgeColor', 'g', 'LineWidth', 1,'LineStyle', '-'); 
subplot(1,2,2);
h2_fig=imagesc([0 Lx],[0 Ly],Ez');
clim([-exci_mag*2,exci_mag*2]);
colorbar;axis equal tight;set(gca, 'YDir', 'normal');
xlabel('x');ylabel('y');
title('二维TM波总电场和散射电场(平面波激励)');
rectangle('Position', [Lx*(Ncpml/(Nx+1)),Ly*(Ncpml/(Ny+1)),Lx*((Nx+1-2*Ncpml)/(Nx+1)),Ly*((Ny+1-2*Ncpml)/(Ny+1))]...
            ,'EdgeColor', 'g', 'LineWidth', 1,'LineStyle', '-'); 
rectangle('Position', [Lx*(Nc/(Nx+1)),Ly*(Nc/(Ny+1)),Lx*((Nx+1-2*Nc)/(Nx+1)),Ly*((Ny+1-2*Nc)/(Ny+1))]...
            ,'EdgeColor', 'b', 'LineWidth', 1,'LineStyle', '-'); 


%设置区域内的电磁参数
eps_r=ones(Nx+1,Ny+1);
mu_r=ones(Nx+1,Ny+1);
sigma=zeros(Nx+1,Ny+1);
c=sqrt(1./(eps0.*eps_r.*mu0.*mu_r));
%设置非均匀介质(非均匀介质要放置在总场区,总场区坐标范围[Nc+1:Nx+1-Nc,Nc+1:Ny+1-Nc])
% eps_r(floor(Nx/2-Nx/8):floor(Nx/2+Nx/8),floor(Ny/2-Ny/8):floor(Ny/2+Ny/8))=5; %电介质
sigma(floor(Nx/2-Nx/8):floor(Nx/2+Nx/8),floor(Ny/2-Ny/8):floor(Ny/2+Ny/8))=1e7;%导体
rectangle('Position', [Lx/2-Lx/8,Ly/2-Ly/8,Lx/4,Ly/4],'EdgeColor', 'r', 'LineWidth', 1,'LineStyle', '-');%绘制非均匀介质轮廓
%计算等效电磁参数
eps_effz=eps0.*( eps_r(1:Nx-1,1:Ny-1)+eps_r(2:Nx,1:Ny-1)+eps_r(1:Nx-1,2:Ny)+eps_r(2:Nx,2:Ny) )./4;
sigma_effz=( sigma(1:Nx-1,1:Ny-1)+sigma(2:Nx,1:Ny-1)+sigma(1:Nx-1,2:Ny)+sigma(2:Nx,2:Ny) )./4;
mu_effx=mu0.*( mu_r(1:Nx-1,1:Ny)+mu_r(2:Nx,1:Ny) )./2;
mu_effy=mu0.*( mu_r(1:Nx,1:Ny-1)+mu_r(1:Nx,2:Ny) )./2;

Nn=floor((Nc-Ncpml)/2+Ncpml);    %远场外推边界的位置
Ez_inc_harmonic=0;               %时谐入射电场
Ez_sca_harmonicL=0;              %外推边界的时谐散射电场
Ez_sca_harmonicR=0;
Ez_sca_harmonicD=0;
Ez_sca_harmonicU=0;
Hy_sca_harmonicL=0;              %外推边界的时谐散射磁场
Hy_sca_harmonicR=0;
Hx_sca_harmonicD=0;
Hx_sca_harmonicU=0;
% fc=(0.01:0.01:5)*3e9;            %时谐场频率范围
fc=3e9;
subplot(1,2,2);
rectangle('Position', [Nn/(Nx+1)*Lx,Nn/(Ny+1)*Ly,(Nx+1-2*Nn)/(Nx+1)*Lx, ...
    (Ny+1-2*Nn)/(Ny+1)*Ly],'EdgeColor', 'black', 'LineWidth', 0.5,'LineStyle', '--'); %绘制远场外推边界

for n=1:Nt
    %更新一维入射电磁场
    Hx1_i(1:Ny1)=Hx1_i(1:Ny1)-dt/mu0.*diff(Ez1_i(1:Ny1+1))./dy1;
    Ez1_i_save=Ez1_i;
    Ez1_i(2:Ny1)=Ez1_i(2:Ny1)-dt/eps0.*diff(Hx1_i(1:Ny1))./dy1;
    %一维问题截断边界（采用一阶吸收边界)
    Ez1_i(Ny1+1)=(dy1-c0.*dt)./(c0.*dt+dy1).*Ez1_i(Ny1+1)+(c0.*dt-dy1)./(c0.*dt+dy1).*Ez1_i(Ny1)+Ez1_i_save(Ny1);
    %添加激励
    Ez1_i(1)=exci_mag.*sin(2*pi*f*n*dt).*window(n); %正弦波激励，给激励信号加窗以降低频谱泄露
    % Ez1_i(1)=exci_mag.*cos(2*pi*f*n*dt).*exp(-4*pi*((n*dt-T_total/10)/(T_total/10))^2); %调制高斯脉冲激励


    %将一维入射电磁场映射为二维入射电磁场
    Hx_i(Ncpml+1:Nx-Ncpml,Ncpml+1:Ny-Ncpml)=sin(phi).*((1-w_Ez).*Hx1_i(p_Ez)+w_Ez.*Hx1_i(p_Ez+1));
    Hy_i(Ncpml+1:Nx-Ncpml,Ncpml+1:Ny-Ncpml)=-cos(phi).*((1-w_Ez).*Hx1_i(p_Ez)+w_Ez.*Hx1_i(p_Ez+1));
    Ez_i(Ncpml+1:Nx-Ncpml,Ncpml+1:Ny-Ncpml)=(1-w_Ez).*Ez1_i(p_Ez)+w_Ez.*Ez1_i(p_Ez+1);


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

    %使用离散傅里叶变换计算时谐场
    Ez_inc_harmonic=Ez_inc_harmonic+Ez1_i(1).*exp(-1i*2*pi*fc*n*dt).*dt;               %计算时谐入射电场
    Ez_sca_harmonicL=Ez_sca_harmonicL+Ez(Nn,Nn:Ny+1-Nn)'.*exp(-1i*2*pi*fc*n*dt).*dt;   %计算外推边界的时谐散射电场
    Ez_sca_harmonicR=Ez_sca_harmonicR+Ez(Nx+1-Nn,Nn:Ny+1-Nn)'.*exp(-1i*2*pi*fc*n*dt).*dt;
    Ez_sca_harmonicD=Ez_sca_harmonicD+Ez(Nn:Nx+1-Nn,Nn).*exp(-1i*2*pi*fc*n*dt).*dt;
    Ez_sca_harmonicU=Ez_sca_harmonicU+Ez(Nn:Nx+1-Nn,Ny+1-Nn).*exp(-1i*2*pi*fc*n*dt).*dt;
    Hy_sca_harmonicL=Hy_sca_harmonicL+(Hy(Nn-1,Nn:Ny+1-Nn)+Hy(Nn,Nn:Ny+1-Nn))'/2.*exp(-1i*2*pi*fc*n*dt).*dt; %计算外推边界的时谐散射磁场
    Hy_sca_harmonicR=Hy_sca_harmonicR+(Hy(Nx-Nn,Nn:Ny+1-Nn)+Hy(Nx+1-Nn,Nn:Ny+1-Nn))'/2.*exp(-1i*2*pi*fc*n*dt).*dt;
    Hx_sca_harmonicD=Hx_sca_harmonicD+(Hx(Nn:Nx+1-Nn,Nn-1)+Hx(Nn:Nx+1-Nn,Nn))/2.*exp(-1i*2*pi*fc*n*dt).*dt;
    Hx_sca_harmonicU=Hx_sca_harmonicD+(Hx(Nn:Nx+1-Nn,Ny-Nn)+Hx(Nn:Nx+1-Nn,Ny+1-Nn))/2.*exp(-1i*2*pi*fc*n*dt).*dt;

    %更新图像
    subplot(1,2,1);
    set(h1_fig,'cdata',Ez_i');
    subplot(1,2,2);
    set(h2_fig,'cdata',Ez');
    drawnow;
    % pause(0.02);
end


%近-远场外推
rs=3*Lx;                 %接收点到计算区域中心点的距离
phis=0:pi/180:2*pi;      %接收角度
Ez_farField=zeros(length(phis),length(fc));
RCS=zeros(length(phis),length(fc));
k0=sqrt(mu0*eps0)*2*pi*fc;
ai=[0.5;ones(size(Ez_sca_harmonicR,1)-2,1);0.5];
aj=[0.5;ones(size(Ez_sca_harmonicD,1)-2,1);0.5];
for i=1:length(phis)
    r=sqrt( (Nx*dx/2+rs*cos(phis(i)))^2+(Ny*dy/2+rs*sin(phis(i)))^2 );
    phi=atan2(Ly/2+rs*sin(phis(i)),Lx/2+rs*cos(phis(i)));
    fz=dy.*sum( exp(1j.*k0.*(Nn:Ny+1-Nn)'*dy.*sin(phi)).* (-aj.*Hy_sca_harmonicL.*exp(1j.*k0.*Nn*dx.*cos(phi)) +aj.*Hy_sca_harmonicR.*exp(1j.*k0.*(Nx+1-Nn)*dx.*cos(phi)) ),1) ...
        +dx.*sum( exp(1j.*k0.*(Nn:Nx+1-Nn)'*dx.*cos(phi)).* (ai.*Hx_sca_harmonicD.*exp(1j.*k0.*Nn*dy.*sin(phi)) -ai.*Hx_sca_harmonicU.*exp(1j.*k0.*(Ny+1-Nn)*dy.*sin(phi)) ),1 )  ;
    fmx=dx.*sum( exp(1j.*k0.*(Nn:Nx+1-Nn)'*dx.*cos(phi)).* (ai.*Ez_sca_harmonicD.*exp(1j.*k0.*Nn*dy.*sin(phi)) -ai.*Ez_sca_harmonicU.*exp(1j.*k0.*(Ny+1-Nn)*dy.*sin(phi)) ),1 ) ;
    fmy=dy.*sum( exp(1j.*k0.*(Nn:Ny+1-Nn)'*dy.*sin(phi)).* (-aj.*Ez_sca_harmonicL.*exp(1j.*k0.*Nn*dx.*cos(phi)) +aj.*Ez_sca_harmonicR.*exp(1j.*k0.*(Nx+1-Nn)*dx.*cos(phi)) ),1 ) ;
    Ez_farField(i,:)=1/2.*sqrt(1j.*k0./(2*pi*r)).*exp(-1j.*k0*r).*( -sqrt(mu0/eps0).*fz-fmx.*sin(phi)+fmy.*cos(phi) );
    RCS(i,:)=10*log10( 2*pi*rs/lambda.*( abs(Ez_farField(i,:))./abs(Ez_inc_harmonic) ).^2 );
end

%输出RCS结果
figure;
subplot(1,2,1);
rectangle('Position', [0,0,Lx,Ly],'EdgeColor', 'black','FaceColor', [0.8 0.8 1], 'LineWidth', 0.5,'LineStyle', '-');
rectangle('Position', [Lx/2-rs,Ly/2-rs,2*rs,2*rs],'Curvature', [1 1],'EdgeColor', 'r'); 
axis equal;
xlabel('x');ylabel('y');
title('计算区域与远区观察点位置');
subplot(1,2,2);
polarplot(phis, RCS(:,1), 'LineWidth', 1.5);
rlim([-40 40]); %限幅,防止极坐标图自动将负半径映射到反向角度
title('雷达散射截面RCS(dB)');
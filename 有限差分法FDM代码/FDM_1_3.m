%% ------ 使用有限差分法求解矩阵金属槽内的电位_不等长网格以及第二类边界条件的处理 ------ %%
clear;clc;close all;
%% 场源和边界条件设置
a=10;   %矩形的高
b=15;   %矩形的宽
N=30;    %Y方向网格数
M=40;   %X方向网格数
hy=a/N; %Y方向网格步长
hx=b/M; %X方向网格步长
%设置四条边上的边界条件
g_up=200.*ones(1,M);    %第一类边界条件
g_down=zeros(1,M);      %第一类边界条件
g_left=zeros(1,N-1);      %第2类边界条件
g_right=200.*ones(1,N-1); %第一类边界条件
%设置场源分布
F=zeros(N-1,M); 

%% 前处理：网格剖分，偏微分方程和边界条件的离散，导出矩阵方程的系数矩阵A和常向量b
%构造系数矩阵A
D =full(spdiags([hy^2,-2*(hx^2+hy^2),hy^2],-1:1,M,M)); %spdiags用于创建三对角矩阵
D(1,2)=2*hy^2;
I=(hx^2).*eye(M);
I_midd=eye(N-1);
I_down=full(spdiags([1 0 0],-1:1,N-1,N-1));
I_up=full(spdiags([0 0 1],-1:1,N-1,N-1));
A=full(kron(I_midd,D))+full(kron(I_down,I))+full(kron(I_up,I)); %使用kronecker张量积构造系数矩阵，其形式为三对角矩阵
%构造右端向量b
B=(hx^2)*(hy^2).*F;
B(1,:)=B(1,:)-(hx^2).*g_down;
B(N-1,:)=B(N-1,:)-(hx^2).*g_up;
B(:,1)=B(:,1)-2*(hy^2)*hx.*g_left';
B(:,M)=B(:,M)-(hy^2).*g_right';
B=B.';
b=B(:);

%% 求解矩阵方程Ax=B
% X=A\b; %使用matlab自带算法求解矩阵方程Ax=b

% X=lguass(A,b); %使用高斯主元消去法求解矩阵方程
% 
% [L,U,P]=lr_decomposition(A); %对系数矩阵做带主元的LR分解
% X = lr_solver(L, U, P,b);    %使用LR分解求解矩阵方程
% 
% [L, D, P] = ldl(A);                  %对系数矩阵做LDLT分解
% X = P * (L' \ (D \ (L \ (P' * b)))); %使用LDLT分解求解矩阵方程
% 
X=jacobi(A,b);   %使用雅可比迭代法计算 
% X=seguass(A,b); %使用高斯-赛德尔迭代法计算
% X=SOR(A,b,1.5);   %使用逐次超松弛迭代法计算
% X=GD(A,b);   %使用梯度下降法计算
% X=CG(A,b);   %使用共轭梯度法法计算
% 
% X0=zeros(length(b),1);
% [X, iter, resvec]=PCG_jacobi(A,b,zeros(length(b),1),1e-5,200);  %使用Jacobi预条件共轭梯度法法计算，注意该方法要求A对角线元素全部>0
% [X, iter, resvec]=Pcg_ssor(A,b,X0,1e-5,200,1.0);   %使用SSOR预条件共轭梯度法法计算
% [X, iter, resvec]=iccg(A,b,X0,1e-5,200);   %使用ILU预条件共轭梯度法法计算，注意该方法要求A为稀疏对称正定矩阵

%误差分析
A_cond=cond(A)          % 系数矩阵的条件数
R = A*X - b;            % 残差矩阵
normR = norm(R, 'fro')  % Frobenius 范数

%% 后处理:计算电场，绘制图像
figure;
Phi =reshape(X,M,N-1)';
hpic=heatmap(Phi); %绘图
hpic.YDisplayData = flip(hpic.YDisplayData); %反转Y轴
title('矩阵金属槽内的电位');

Ex=zeros(size(Phi));
Ex(:,1)=-(Phi(:,2)-Phi(:,1))./(hx);
for i=2:M-1
    Ex(:,i)=-(Phi(:,i+1)-Phi(:,i-1))./(2*hx);
end
Ex(:,M)=-(g_right'-Phi(:,M))./(2*hx);

Ey=zeros(size(Phi));
Ey(1,:)=-(Phi(2,:)-g_down)./(2*hy);
for i=2:N-2
    Ey(i,:)=-(Phi(i+1,:)-Phi(i-1,:))./(2*hy);
end
Ey(N-1,:)=-(g_up-Phi(N-2,:))./(2*hy);
figure;
% [X_mesh,Y_mesh]=meshgrid(linspace(0,a,N-1),linspace(0,a,N-1));
quiver(Ex,Ey,'r');
title('矩阵金属槽内的电场');
%% ------ 使用有限差分法求解矩阵电容内的电位_不再做网格拼接，而是逐点迭代 ------ %%
clear;clc;close all;
% M=input('单边结点数');
M=20;
N=M;
% count=input('最大迭代数');
count=100;
tol=10e-5;
V0=10;  %上侧电位
V1=0;   %下侧电位
R=5;    %R是两个区域的介电常数之比
factor=2/(1+sin(pi/(N-1))); %SOR超松弛因子

%初始化场量
U=zeros(M,N); 
for j=1:N
    U(1,j)=V0;
    U(M,j)=V1;
end
for i=2:M-1
    for j=1:N
        U(i,j)=V0-(V0-V1)*(i-1)/(M-1);
    end
end
figure;
hpic=heatmap(U);
title('初始电位分布');

%迭代
k=0;
while k<count
    err=0;
    for i=2:M-1    %每一行
        for j=1:N  %每一列
            temp=U(i,j);
            if j==1     %最左侧
                RES=1/4*(U(i+1,j)+2*U(i,j+1)+U(i-1,j)) -U(i,j) ;
            elseif j==N %最右侧
                RES=1/4*(U(i+1,j)+2*U(i,j-1)+U(i-1,j)) -U(i,j) ;
            elseif j==i %对角线
                RES=1/2/(1+R)*( U(i-1,j)+U(i,j+1)+R*(U(i+1,j)+U(i,j-1)) )-U(i,j);
            else        %其余场点
                RES=1/4*(U(i+1,j)+U(i,j+1)+U(i-1,j)+U(i,j-1)) -U(i,j) ;
            end
            U(i,j)=U(i,j)+factor*RES;
            err=err+abs(temp-U(i,j));
        end
    end
    k=k+1;
    disp(err);
    if err<tol
        break;
    end
end

figure;
hpic=heatmap(U);
title('迭代完成结果');
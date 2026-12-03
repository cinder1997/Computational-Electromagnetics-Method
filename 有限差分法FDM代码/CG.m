function x =CG(A,b)
% 求解线性方程组的共轭梯度法，A为系数矩阵，b为常向量,M为预条件子
% e为精度要求（默认1e-5）,m为迭代次数上限(默认200)
    n=length(b);m=200;e=1e-5;
    k=0;
    x0=zeros(n,1);
    r0=b-A*x0;
    P0=r0;                           %初始搜索方向:负梯度方向
    alpha0=dot(r0,r0)./dot(A*r0,r0); %初始步长
    x=x0+alpha0*P0;
    while norm(x0-x,inf)>e & k<m
        k=k+1;
        x0=x;
        r=b-A*x;
        beta=dot(A*P0,r)./dot(A*P0,P0);
        P=r-beta*P0;                %新的搜索方向，与之前的方向都共轭(垂直)
        alpha=dot(b,P)./dot(A*P,P); %新的步长
        x=x0+alpha*P;
        P0=P;
        disp(k);disp(norm(x0-x,inf));
    end
    if(k==m)
        disp('迭代次数已达到上限仍未收敛');
    end
end


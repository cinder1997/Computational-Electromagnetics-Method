function x = SOR(A,b,omega)
% 求解线性方程组的Guass-seidel迭代法，A为系数矩阵，b为常向量,omega为松弛因子
% e为精度要求（默认1e-5）,m为迭代次数上限(默认200)
    if nargin<3
        omega=1.5;
    end
    n=length(b);m=200;e=1e-5;
    x0=zeros(n,1);
    k=0;x=x0;
    x0=x+2*e;
    l=tril(A,-1);
    u=triu(A,1);
    while norm(x0-x,inf)>e & k<m
        k=k+1;
        x0=x;
        for i=1:n
            x1(i)=(b(i)-l(i,1:i-1)*x(1:i-1,1)-u(i,i+1:n)*x0(i+1:n,1))/A(i,i);
            x(i)=(1-omega)*x0(i)+omega*x1(i);
        end
        disp(k);disp(norm(x0-x,inf));
    end
    if(k==m)
        disp('迭代次数已达到上限仍未收敛');
    end
end


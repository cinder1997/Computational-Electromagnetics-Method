function x = jacobi(A,b)
% 求解线性方程组的Jacobi迭代法，A为系数矩阵，b为常向量
% e为精度要求（默认1e-5）,m为迭代次数上限(默认200)
    n=length(b);m=200;e=1e-5;x0=zeros(n,1);
    k=0;x=x0;
    x0=x+2*e;
    d_inv=diag(1./diag(A));%对角阵的逆等于对角元素取倒数
    l=-tril(A,-1);
    u=-triu(A,1);
    while norm(x0-x,inf)>e & k<m
        k=k+1;
        x0=x;
        x=d_inv*(l+u)*x+d_inv*b;
        % disp(k);disp(norm(x0-x,inf));
    end
    if(k==m)
        disp('迭代次数已达到上限仍未收敛');
    end
end


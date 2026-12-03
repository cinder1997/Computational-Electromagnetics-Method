function x = seguass(A,b)
% 求解线性方程组的Guass-seidel迭代法，A为系数矩阵，b为常向量
% e为精度要求（默认1e-5）,m为迭代次数上限(默认200)
    n=length(b);m=200;e=1e-5;x0=zeros(n,1);
    k=0;x=x0;
    x0=x+2*e;
    al=tril(A);
    ial=inv(al);
    while norm(x0-x,inf)>e & k<m
        k=k+1;
        x0=x;
        x=-ial*(A-al)*x0+ial*b;
        disp(k);disp(norm(x0-x,inf));
    end
    if(k==m)
        disp('迭代次数已达到上限仍未收敛');
    end
end


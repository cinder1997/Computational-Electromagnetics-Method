% function x =PCG_jacobi(A,b)
% % 求解线性方程组的预条件共轭梯度法，A为系数矩阵，b为常向量，采用Jacobi预条件子
% % e为精度要求（默认1e-5）,m为迭代次数上限(默认200)
%     n=length(b);m=200;e=1e-5;
%     k=0;
%     x0=zeros(n,1);
%     r0=b-A*x0;                       %初始残量
%     z0=r0./diag(A);                  %Jacobi预处理
%     P0=z0;                           %初始搜索方向
%     alpha0=dot(r0,z0)./dot(A*P0,P0); %初始步长
%     x=x0+alpha0*P0;
%     while norm(x0-x,inf)>e & k<m
%         k=k+1;
%         x0=x;
%         r=r0-alpha0*A*P0;
%         z=r./diag(A);
%         beta=dot(z,r)./dot(z0,r);
%         P=z+beta*P0;                %新的搜索方向，与之前的方向都共轭(垂直)
%         alpha=dot(r,z)./dot(A*P,P); %新的步长
%         x=x0+alpha*P;
%         P0=P;
%         alpha0=alpha;
%         z0=z;
%         disp(k);disp(norm(x0-x,inf));
%     end
%     if(k==m)
%         disp('迭代次数已达到上限仍未收敛');
%     end
% end



function [x, iter, resvec] = PCG_jacobi(A, b, x0, tol, maxit)
% JACOBI_PCG   Jacobi-preconditioned Conjugate Gradient method
%
% Input:
%   A      - SPD matrix (n x n)
%   b      - right-hand side vector (n x 1)
%   x0     - initial guess (n x 1)
%   tol    - tolerance for ||r||_2
%   maxit  - maximum number of iterations
%
% Output:
%   x      - computed solution
%   iter   - actual iteration count
%   resvec - residual norm history

    % --- 对角预条件子 ---
    D = diag(A);
    if any(D <= 0)
        error('Jacobi preconditioner requires positive diagonal entries.');
    end

    n = length(b);
    x = x0;
    r = b - A*x;

    % Jacobi 预处理: z = M^{-1} r
    z = r ./ D;

    p = z;
    rz_old = r' * z;

    resvec = zeros(maxit+1,1);
    resvec(1) = norm(r);

    for k = 1:maxit
        Ap = A * p;

        alpha = rz_old / (p' * Ap);

        x = x + alpha * p;
        r = r - alpha * Ap;

        resvec(k+1) = norm(r);
        if resvec(k+1) < tol
            iter = k;
            resvec(iter+2:end) = [];
            return;
        end

        % 再次 Jacobi 预处理
        z = r ./ D;

        rz_new = r' * z;
        beta = rz_new / rz_old;

        p = z + beta * p;
        rz_old = rz_new;
    end

    iter = maxit;
    warning('Jacobi-PCG did not converge within maxit iterations.');
end
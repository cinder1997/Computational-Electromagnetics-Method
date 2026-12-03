function [x, iter, resvec] = iccg(A, b, x0, tol, maxit)
% ICCG: Incomplete Cholesky Preconditioned CG

    % --- 不完全 Cholesky 分解 ---
    L = ichol(A);

    x = x0;
    r = b - A*x;

    % 解 M*z = r
    z = L' \ (L \ r);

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

        % 预条件求解
        z = L' \ (L \ r);

        rz_new = r' * z;
        beta = rz_new / rz_old;

        p = z + beta * p;
        rz_old = rz_new;
    end

    iter = maxit;
    warning('ICCG did not converge.');
end
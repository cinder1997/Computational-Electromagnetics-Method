function [x, iter, resvec] = Pcg_ssor(A, b, x0, tol, maxit, omega)
% SSOR-preconditioned Conjugate Gradient Method

    x = x0;
    r = b - A*x;

    z = ssor_solve(A, r, omega);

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

        z = ssor_solve(A, r, omega);
        rz_new = r' * z;
        beta = rz_new / rz_old;

        p = z + beta * p;
        rz_old = rz_new;
    end

    iter = maxit;
    warning('SSOR-PCG did not converge.');
end

function z = ssor_solve(A, r, omega)
% SSOR preconditioner solve: M*z = r
% M = (D - omega*L) * inv(omega*(2-omega)*D) * (D - omega*L)'

    n = length(r);

    % 提取 D 和 L
    D = diag(diag(A));
    L = tril(A, -1);

    % 前向代入: (D - omega*L) * y = r
    y = (D - omega*L) \ r;

    % 后向代入: (D - omega*L)^T * w = y
    w = (D - omega*L)' \ y;

    % 对角缩放
    z = omega*(2-omega) * (D \ w);
end
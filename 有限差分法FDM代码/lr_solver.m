function x = lr_solver(L, U, P,b)
% 使用带主元的LR分解求解矩阵方程Ax=b

    n = length(b);

    % Pb
    b = P * b;

    % Ly = Pb (前代)
    y = zeros(n, 1);
    for i = 1:n
        y(i) = b(i) - L(i, 1:i-1) * y(1:i-1);
    end

    % Ux = y (回代)
    x = zeros(n, 1);
    for i = n:-1:1
        x(i) = (y(i) - U(i, i+1:n) * x(i+1:n)) / U(i, i);
    end
end
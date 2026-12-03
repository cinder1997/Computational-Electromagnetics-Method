function [L, U, P] = lr_decomposition(A)
% 带选主元的LR分解函数:PA = LU
% P：置换矩阵（行交换）
% L：单位下三角矩阵
% U：上三角矩阵

    [n, m] = size(A);
    if n ~= m
        error('Matrix must be square.');
    end

    L = eye(n);
    U = zeros(n);
    P = eye(n);

    A = A;

    for k = 1:n-1
        % ---- 选主元 ----
        [~, idx] = max(abs(A(k:n, k)));
        idx = idx + k - 1;

        % ---- 行交换 ----
        if idx ~= k
            A([k idx], :) = A([idx k], :);
            P([k idx], :) = P([idx k], :);
            if k > 1
                L([k idx], 1:k-1) = L([idx k], 1:k-1);
            end
        end

        % ---- 计算 L 和 U ----
        for i = k+1:n
            L(i, k) = A(i, k) / A(k, k);
            A(i, k:n) = A(i, k:n) - L(i, k) * A(k, k:n);
        end

        U(k, k:n) = A(k, k:n);
    end

    U(n, n) = A(n, n);
end



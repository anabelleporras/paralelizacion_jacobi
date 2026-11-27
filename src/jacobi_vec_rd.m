function [x, iter, res_hist] = jacobi_vec_rd(A, b, x0, tol, max_iter)
%JACOBI_VEC_RD Jacobi vectorizado con residuo barato.
%
%   [x, iter, res_hist] = jacobi_vec_rd(A, b, x0, tol, max_iter)
%
%   Mismas entradas y salidas que jacobi_seq_rd. Aquí el residuo sale gratis:
%   el vector b - A*x que ya se calcula para actualizar ES el residuo de x^(k-1),
%   así que cada iteración hace un solo producto matriz-vector en vez de dos.

    d = diag(A);
    x = x0;
    norma_b = norm(b);
    res_hist = zeros(max_iter, 1);
    iter = 0;

    for k = 1:max_iter
        r = b - A * x;            % residuo de x^(k-1)
        x = x + r ./ d;

        R = norm(r) / norma_b;
        iter = k;
        res_hist(k) = R;
        if R < tol
            break;
        end
    end

    res_hist = res_hist(1:iter);
end

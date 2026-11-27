function [x, iter, res_hist] = jacobi_par_rd(A, b, x0, tol, max_iter)
%JACOBI_PAR_RD Jacobi paralelo (parfor) con residuo barato dentro del parfor.
%
%   [x, iter, res_hist] = jacobi_par_rd(A, b, x0, tol, max_iter)
%
%   Mismas entradas y salidas que jacobi_seq_rd. Requiere un pool abierto:
%   parpool("Threads", p)
%
%   A diferencia de jacobi_par, el residuo ya no es un producto matriz-vector
%   secuencial fuera del parfor. Cada worker suma los cuadrados de
%   d(i) * (x_nuevo(i) - x(i)) de sus componentes, y MATLAB combina esas
%   sumas parciales (variable de reducción s). Fuera del parfor solo queda
%   una raíz cuadrada y la comparación con tol: la fracción secuencial de
%   Amdahl pasa de O(n^2) a O(1).

    n = length(b);
    At = A.';
    d = diag(A);
    x = x0;
    norma_b = norm(b);
    res_hist = zeros(max_iter, 1);
    iter = 0;

    for k = 1:max_iter
        x_nuevo = zeros(n, 1);
        s = 0;
        parfor i = 1:n
            xi = (b(i) - At(:, i).' * x + d(i) * x(i)) / d(i);
            x_nuevo(i) = xi;
            s = s + (d(i) * (xi - x(i)))^2;   % reducción: residuo de x^(k-1)
        end

        R = sqrt(s) / norma_b;
        x = x_nuevo;
        iter = k;
        res_hist(k) = R;
        if R < tol
            break;
        end
    end

    res_hist = res_hist(1:iter);
end

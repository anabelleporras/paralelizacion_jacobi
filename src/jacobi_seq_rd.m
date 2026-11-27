function [x, iter, res_hist] = jacobi_seq_rd(A, b, x0, tol, max_iter)
%JACOBI_SEQ_RD Jacobi secuencial con residuo barato, O(n) por iteración.
%
%   [x, iter, res_hist] = jacobi_seq_rd(A, b, x0, tol, max_iter)
%
%   Igual que jacobi_seq, pero el residuo se obtiene de la propia
%   actualización de Jacobi en lugar de un producto matriz-vector:
%
%       r^(k) = b - A x^(k) = D (x^(k+1) - x^(k))
%
%   En la iteración k se calcula x^(k) a partir de x^(k-1), y con eso el
%   residuo de x^(k-1). Por eso el criterio de parada va una iteración
%   atrasado: se espera una iteración más que en jacobi_seq (35 en vez de 34),
%   y la x devuelta tiene un residuo todavía menor que tol.

    n = length(b);
    At = A.';                 % columnas de At = filas de A (acceso contiguo)
    d = diag(A);
    x = x0;
    x_nuevo = zeros(n, 1);
    norma_b = norm(b);
    res_hist = zeros(max_iter, 1);
    iter = 0;

    for k = 1:max_iter
        for i = 1:n
            x_nuevo(i) = (b(i) - At(:, i).' * x + d(i) * x(i)) / d(i);
        end

        % Residuo de x^(k-1): mismo criterio en las tres versiones _rd
        R = norm(d .* (x_nuevo - x)) / norma_b;
        x = x_nuevo;
        iter = k;
        res_hist(k) = R;
        if R < tol
            break;
        end
    end

    res_hist = res_hist(1:iter);
end

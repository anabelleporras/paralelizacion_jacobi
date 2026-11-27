%% Paralelización del método de Jacobi para sistemas lineales 
% |Jacobi secuencial vs. paralelo|
% 
% |Sección 1: validación con un sistema pequeño.|
% 
% |Sección 2: experimentos de tiempo, aceleración y eficiencia.|
% 
% |Sección 3: tablas y gráficas.|

clear; clc; close all;

maxNumCompThreads(1);     % el cliente usa un solo hilo: T_1 es realmente secuencial

tol      = 1e-10;         % tolerancia sobre R_k
max_iter = 500;
semilla  = 2026;
%%
%% 1. Validación con un sistema pequeño
n = 500;
[A, b, x_exacta] = generar_sistema(n, semilla);
x0 = zeros(n, 1);

[x_s, it_s, res_s] = jacobi_seq(A, b, x0, tol, max_iter);
[x_v, it_v, res_v] = jacobi_vec(A, b, x0, tol, max_iter);

delete(gcp('nocreate'));
parpool("Threads", 4);
[x_p, it_p, res_p] = jacobi_par(A, b, x0, tol, max_iter);
delete(gcp('nocreate'));

fprintf('--- Validación (n = %d) ---\n', n);
fprintf('Iteraciones:     seq = %d, vec = %d, par = %d\n', it_s, it_v, it_p);
fprintf('Residuo final:   seq = %.2e, vec = %.2e, par = %.2e\n', ...
    res_s(end), res_v(end), res_p(end));
fprintf('Error relativo vs. solución exacta: %.2e\n', ...
    norm(x_s - x_exacta) / norm(x_exacta));
fprintf('||x_seq - A\\b|| / ||A\\b|| = %.2e\n', norm(x_s - A\b) / norm(A\b));
fprintf('||x_par - x_seq||        = %.2e\n', norm(x_p - x_s));

figure;
semilogy(res_s, 'o-'); hold on;
semilogy(res_p, 'x--');
semilogy(res_v, '.-');
xlabel('Iteración k');
ylabel('R_k = ||Ax^{(k)} - b||_2 / ||b||_2');
legend('Secuencial', 'Paralelo (p = 4)', 'Vectorizado', 'Location', 'northeast');
title(sprintf('Convergencia del método de Jacobi, n = %d', n));
grid on;
%%
%% 2. Experimentos de tiempo
lista_n = [500 1000 2000 4000 6000 8000 10000];
lista_p = [1 2 4 6 8 10 12];
reps    = 3;              % se reporta la mediana de las repeticiones

resultados  = [];
tiempo_pool = [];
x_ref = cell(size(lista_n));

% 2a. Versiones secuencial y vectorizada
for a = 1:numel(lista_n)
    n = lista_n(a);
    [A, b] = generar_sistema(n, semilla);
    x0 = zeros(n, 1);

    [t, x, it, res] = medir(@() jacobi_seq(A, b, x0, tol, max_iter), reps);
    x_ref{a} = x;
    resultados = [resultados; fila(n, "secuencial", 1, t, it, res(end), 0)]; %#ok<AGROW>

    [t, x, it, res] = medir(@() jacobi_vec(A, b, x0, tol, max_iter), reps);
    resultados = [resultados; fila(n, "vectorizado", 1, t, it, res(end), ...
        norm(x - x_ref{a}))]; %#ok<AGROW>

    fprintf('n = %5d listo (secuencial y vectorizado)\n', n);
end

% 2b. Versión paralela para cada número de workers
for p = lista_p
    delete(gcp('nocreate'));
    tic;
    parpool("Threads", p);
    tiempo_pool = [tiempo_pool; table(p, toc, ...
        'VariableNames', {'p', 'arranque_pool_s'})]; %#ok<AGROW>

    % Calentamiento: la primera llamada a parfor tiene un costo extra
    [A, b] = generar_sistema(50, semilla);
    jacobi_par(A, b, zeros(50, 1), tol, 5);

    for a = 1:numel(lista_n)
        n = lista_n(a);
        [A, b] = generar_sistema(n, semilla);
        x0 = zeros(n, 1);

        [t, x, it, res] = medir(@() jacobi_par(A, b, x0, tol, max_iter), reps);
        resultados = [resultados; fila(n, "paralelo", p, t, it, res(end), ...
            norm(x - x_ref{a}))]; %#ok<AGROW>

        fprintf('p = %d, n = %5d listo\n', p, n);
    end
end
delete(gcp('nocreate'));
%%

%% 3. Aceleración, eficiencia y gráficas
sec = resultados(resultados.version == "secuencial", :);
par = resultados(resultados.version == "paralelo", :);

par.T1 = zeros(height(par), 1);
for k = 1:height(par)
    par.T1(k) = sec.tiempo_s(sec.n == par.n(k));
end
par.Sp  = par.T1 ./ par.tiempo_s;
par.eta = par.Sp ./ par.p;

writetable(resultados,  'resultados.csv');
writetable(par,         'aceleracion.csv');
writetable(tiempo_pool, 'tiempo_pool.csv');
disp(par(:, {'n', 'p', 'tiempo_s', 'Sp', 'eta', 'iteraciones', 'dif_vs_seq'}));

figure; hold on;
for p = lista_p
    sel = par.p == p;
    plot(par.n(sel), par.Sp(sel), 'o-', 'DisplayName', sprintf('p = %d', p));
end
yline(1, 'k--', 'HandleVisibility', 'off');
xlabel('Dimensión del sistema n');
ylabel('Aceleración S_p = T_1 / T_p');
title('Aceleración del método de Jacobi paralelo');
legend('Location', 'northwest'); grid on;

figure; hold on;
for p = lista_p
    sel = par.p == p;
    plot(par.n(sel), par.eta(sel), 'o-', 'DisplayName', sprintf('p = %d', p));
end
xlabel('Dimensión del sistema n');
ylabel('Eficiencia \eta_p = S_p / p');
title('Eficiencia del método de Jacobi paralelo');
legend('Location', 'northwest'); grid on;
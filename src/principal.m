%% principal.m — Experimento de Jacobi secuencial y paralelo (MA-1006, Grupo 3)
% Compara las versiones secuencial, paralela (parfor) y vectorizada del método
% de Jacobi. Ejecutar completo con "Run" desde la carpeta src/.
%
%   Exp. 1  Las tres versiones con residuo completo ||Ax - b||_2 / ||b||_2 y
%           10 repeticiones: mediana y rango intercuartílico (Q1–Q3) del tiempo.
%   Exp. 2  Sobrecosto de una llamada a parfor, separado del cálculo útil:
%           parfor vacío, parfor que reparte At(:, i), y parfor que lee de
%           parallel.pool.Constant (ver sobrecosto_parfor.m).
%   Exp. 3  Las tres versiones con residuo barato D(x^(k+1) - x^(k)), O(n),
%           calculado dentro del parfor (versiones *_rd.m).
%
% Salidas:  ../resultados/<equipo>/exp1_exp3_tiempos.csv
%           ../resultados/<equipo>/exp1_exp3_aceleracion.csv
%           ../resultados/<equipo>/exp2_sobrecosto.csv
%           ../resultados/<equipo>/tiempo_pool.csv
%           ../figs/<equipo>_*.png
%
% Tiempo estimado: unos 30 min en el Apple M2.
% Cada ejecución sobrescribe los CSV y las figuras de ese equipo.

clear; clc; close all;

%% 0. Configuración (lo único que se cambia entre equipos)
equipo  = "mac";                  % carpeta de salida y prefijo de las figuras
lista_p = [1 2 4 6 8];            % hilos a probar (M2: 4 + 4 núcleos)
lista_n = [500 1000 2000 4000 6000 8000 10000];
reps    = 10;                     % repeticiones por medición (Exp. 1 y 3)
reps_s  = 5;                      % repeticiones del Exp. 2 (cada una = 34 llamadas)

tol      = 1e-10;
max_iter = 500;
semilla  = 2026;
iters_s  = 34;                    % llamadas a parfor por medición en el Exp. 2

maxNumCompThreads(1);             % el cliente usa un solo hilo: T_1 es secuencial

aqui    = fileparts(mfilename('fullpath'));
dir_res = fullfile(aqui, '..', 'resultados', char(equipo));
dir_fig = fullfile(aqui, '..', 'figs');
if ~exist(dir_res, 'dir'), mkdir(dir_res); end
if ~exist(dir_fig, 'dir'), mkdir(dir_fig); end

fprintf('%s | %s | %d núcleos físicos | equipo = %s\n', ...
        version, computer, feature('numcores'), equipo);

%% 1. Validación rápida de las versiones con residuo barato (n = 500)
n = 500;
[A, b, xe] = generar_sistema(n, semilla);
x0 = zeros(n, 1);

[xs,  its,  rs]  = jacobi_seq(A, b, x0, tol, max_iter);
[xsr, itsr, rsr] = jacobi_seq_rd(A, b, x0, tol, max_iter);
[xvr, itvr, rvr] = jacobi_vec_rd(A, b, x0, tol, max_iter);
delete(gcp('nocreate')); parpool("Threads", 4);
[xpr, itpr, rpr] = jacobi_par_rd(A, b, x0, tol, max_iter);
delete(gcp('nocreate'));

fprintf('\n--- Validación residuo barato (n = %d) ---\n', n);
fprintf('Iteraciones:  seq = %d | seq_rd = %d, vec_rd = %d, par_rd = %d\n', ...
        its, itsr, itvr, itpr);
fprintf('Residuo verdadero final ||Ax-b||/||b||:  seq = %.2e | seq_rd = %.2e\n', ...
        rs(end), norm(A*xsr - b)/norm(b));
fprintf('Error vs. solución exacta:  seq_rd = %.2e, par_rd = %.2e\n', ...
        norm(xsr - xe)/norm(xe), norm(xpr - xe)/norm(xe));
fprintf('||x_par_rd - x_seq_rd|| = %.2e,  ||x_vec_rd - x_seq_rd|| = %.2e\n\n', ...
        norm(xpr - xsr), norm(xvr - xsr));

%% 2. Exp. 1 y 3, versiones sin pool: secuencial y vectorizada
% Cada fila: versión, tipo de residuo, función
sin_pool = {"secuencial",  "completo", @jacobi_seq;
            "vectorizado", "completo", @jacobi_vec;
            "secuencial",  "barato",   @jacobi_seq_rd;
            "vectorizado", "barato",   @jacobi_vec_rd};

T = table();
x_ref = cell(numel(lista_n), 2);          % {n, 1 = completo | 2 = barato}

for a = 1:numel(lista_n)
    n = lista_n(a);
    [A, b, xe] = generar_sistema(n, semilla);
    x0 = zeros(n, 1);
    for v = 1:size(sin_pool, 1)
        f = sin_pool{v, 3};
        [tt, x, it, res] = medir_rep(@() f(A, b, x0, tol, max_iter), reps);
        kr = 1 + (sin_pool{v, 2} == "barato");
        if sin_pool{v, 1} == "secuencial", x_ref{a, kr} = x; end
        T = [T; fila_rep(n, sin_pool{v, 1}, sin_pool{v, 2}, 1, tt, it, ...
                         res(end), norm(x - xe)/norm(xe), norm(x - x_ref{a, kr}))]; %#ok<AGROW>
    end
    fprintf('n = %5d listo (secuencial y vectorizado, ambos residuos)\n', n);
end

%% 3. Exp. 1, 2 y 3 con pool: paralelo y sobrecosto, para cada p
S = table();
P = table();

for p = lista_p
    delete(gcp('nocreate'));
    tic;
    parpool("Threads", p);
    P = [P; table(p, toc, 'VariableNames', {'p', 'arranque_pool_s'})]; %#ok<AGROW>

    % Calentamiento: la primera llamada a parfor tiene un costo extra
    [A, b] = generar_sistema(50, semilla);
    jacobi_par(A, b, zeros(50, 1), tol, 5);
    jacobi_par_rd(A, b, zeros(50, 1), tol, 5);

    for a = 1:numel(lista_n)
        n = lista_n(a);
        [A, b, xe] = generar_sistema(n, semilla);
        x0 = zeros(n, 1);

        % Exp. 1: residuo completo, fuera del parfor
        [tt, x, it, res] = medir_rep(@() jacobi_par(A, b, x0, tol, max_iter), reps);
        T = [T; fila_rep(n, "paralelo", "completo", p, tt, it, res(end), ...
                         norm(x - xe)/norm(xe), norm(x - x_ref{a, 1}))]; %#ok<AGROW>

        % Exp. 3: residuo barato, dentro del parfor
        [tt, x, it, res] = medir_rep(@() jacobi_par_rd(A, b, x0, tol, max_iter), reps);
        T = [T; fila_rep(n, "paralelo", "barato", p, tt, it, res(end), ...
                         norm(x - xe)/norm(xe), norm(x - x_ref{a, 2}))]; %#ok<AGROW>

        % Exp. 2: sobrecosto por llamada a parfor
        At = A.';
        s = sobrecosto_parfor(At, iters_s, reps_s);
        clear At
        S = [S; table(n, p, 1e3*s.vacio, 1e3*s.columna, 1e3*s.constante, s.crear_constante, ...
             'VariableNames', {'n', 'p', 'vacio_ms', 'columna_ms', 'constante_ms', ...
                               'crear_constante_s'})]; %#ok<AGROW>

        fprintf('p = %2d, n = %5d listo\n', p, n);
    end
end
delete(gcp('nocreate'));

%% 4. Aceleración (T_1 = secuencial con el MISMO tipo de residuo) y archivos
par = T(T.version == "paralelo", :);
par.T1 = zeros(height(par), 1);
for k = 1:height(par)
    sel = T.version == "secuencial" & T.residuo == par.residuo(k) & T.n == par.n(k);
    par.T1(k) = T.t_mediana(sel);
end
par.Sp  = par.T1 ./ par.t_mediana;
par.eta = par.Sp ./ par.p;

writetable(T,   fullfile(dir_res, 'exp1_exp3_tiempos.csv'));
writetable(par, fullfile(dir_res, 'exp1_exp3_aceleracion.csv'));
writetable(S,   fullfile(dir_res, 'exp2_sobrecosto.csv'));
writetable(P,   fullfile(dir_res, 'tiempo_pool.csv'));

disp(par(:, {'n', 'p', 'residuo', 't_mediana', 't_q1', 't_q3', 'Sp', 'iteraciones'}));
disp(S);

%% 5. Figuras
% 5a. Aceleración: residuo completo (Exp. 1) frente a residuo barato (Exp. 3)
fig = figure('Position', [100 100 1100 420]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
tipos = ["completo", "barato"];
titulos = ["Residuo completo (fuera del parfor)", "Residuo barato (dentro del parfor)"];
ymax = max(1.2, 1.1 * max(par.Sp));
for j = 1:2
    nexttile; hold on;
    for p = lista_p
        sel = par.p == p & par.residuo == tipos(j);
        plot(par.n(sel), par.Sp(sel), 'o-', 'LineWidth', 1.5, ...
             'DisplayName', sprintf('p = %d', p));
    end
    yline(1, 'k--', 'HandleVisibility', 'off');
    ylim([0 ymax]); grid on;
    xlabel('Dimensión del sistema n');
    ylabel('S_p = T_1 / T_p');
    title(titulos(j));
    legend('Location', 'northwest');
end
title(tl, sprintf('Aceleración de Jacobi paralelo, %s (mediana de %d repeticiones)', equipo, reps));
exportgraphics(fig, fullfile(dir_fig, equipo + "_aceleracion_residuos.png"), 'Resolution', 200);

% 5b. Sobrecosto por llamada a parfor, con p = 4
fig = figure('Position', [100 100 620 440]);
sel = S.p == 4;
loglog(S.n(sel), S.vacio_ms(sel),     'o-', 'LineWidth', 1.5); hold on;
loglog(S.n(sel), S.columna_ms(sel),   's-', 'LineWidth', 1.5);
loglog(S.n(sel), S.constante_ms(sel), '^-', 'LineWidth', 1.5);
grid on;
xlabel('Dimensión del sistema n');
ylabel('Tiempo por llamada a parfor (ms)');
legend('parfor vacío', 'reparte At(:, i)', 'lee de pool.Constant', 'Location', 'northwest');
title(sprintf('Sobrecosto de parfor, p = 4, %s', equipo));
exportgraphics(fig, fullfile(dir_fig, equipo + "_sobrecosto_parfor.png"), 'Resolution', 200);

% 5c. Tiempos con rango intercuartílico (residuo completo, Exp. 1)
fig = figure('Position', [100 100 620 440]); hold on;
series = {"secuencial", 1; "vectorizado", 1; "paralelo", 2; "paralelo", 4; "paralelo", max(lista_p)};
for j = 1:size(series, 1)
    sel = T.version == series{j, 1} & T.p == series{j, 2} & T.residuo == "completo";
    t = T(sel, :);
    errorbar(t.n, t.t_mediana, t.t_mediana - t.t_q1, t.t_q3 - t.t_mediana, 'o-', ...
             'LineWidth', 1.5, 'DisplayName', sprintf('%s, p = %d', series{j, 1}, series{j, 2}));
end
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('Dimensión del sistema n');
ylabel('Tiempo total (s), mediana y Q1–Q3');
legend('Location', 'northwest');
title(sprintf('Tiempo de solución, %s', equipo));
exportgraphics(fig, fullfile(dir_fig, equipo + "_tiempos_iqr.png"), 'Resolution', 200);

fprintf('\nListo. Resultados en %s y figuras en %s\n', dir_res, dir_fig);

%% Función auxiliar
function T = fila_rep(n, version, residuo, p, tt, it, res, err, dif)
%FILA_REP Una fila de resultados con mediana y cuartiles del tiempo.
    [q1, med, q3] = cuartiles(tt);
    T = table(n, string(version), string(residuo), p, med, q1, q3, min(tt), it, res, err, dif, ...
        'VariableNames', {'n', 'version', 'residuo', 'p', 't_mediana', 't_q1', 't_q3', ...
                          't_min', 'iteraciones', 'residuo_final', 'error_rel', 'dif_vs_seq'});
end

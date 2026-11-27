function S = sobrecosto_parfor(At, iters, reps)
%SOBRECOSTO_PARFOR Mide cuánto cuesta una llamada a parfor, sin el cálculo útil.
%
%   S = sobrecosto_parfor(At, iters, reps)
%
%   Requiere un pool abierto. Ejecuta iters llamadas a parfor seguidas (iters
%   = 34 imita una corrida de Jacobi) con tres cuerpos casi vacíos, y devuelve
%   el tiempo POR LLAMADA (mediana de reps repeticiones), en segundos:
%
%     S.vacio    parfor que solo escribe y(i): costo de lanzar y sincronizar.
%     S.columna  parfor que toma At(:, i) como en jacobi_par, sin calcular nada:
%                agrega el costo de repartir la matriz "sliced" en cada llamada.
%     S.constante  igual que columna, pero leyendo de un parallel.pool.Constant
%                creado una sola vez: si el costo de "columna" viene de copiar
%                At en cada llamada, aquí debería desaparecer.
%     S.crear_constante  tiempo de crear la Constant (una sola vez, en s).
%
%   Si S.columna crece con n^2 y S.constante no, el sobrecosto de jacobi_par
%   se debe a repartir At en cada iteración, no al costo fijo del parfor.

    n = size(At, 2);
    tv = zeros(reps, 1);
    tc = zeros(reps, 1);
    tk = zeros(reps, 1);

    for r = 1:reps
        tic;
        for k = 1:iters
            y = zeros(n, 1);
            parfor i = 1:n
                y(i) = i;
            end
        end
        tv(r) = toc / iters;

        tic;
        for k = 1:iters
            y = zeros(n, 1);
            parfor i = 1:n
                c = At(:, i);          % misma indexación que jacobi_par
                y(i) = c(1);
            end
        end
        tc(r) = toc / iters;
    end

    tic;
    Ac = parallel.pool.Constant(At);
    t_crear = toc;

    for r = 1:reps
        tic;
        for k = 1:iters
            y = zeros(n, 1);
            parfor i = 1:n
                c = Ac.Value(:, i);
                y(i) = c(1);
            end
        end
        tk(r) = toc / iters;
    end
    clear Ac

    S.vacio = median(tv);
    S.columna = median(tc);
    S.constante = median(tk);
    S.crear_constante = t_crear;
end

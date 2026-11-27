function [tiempos, x, it, res] = medir_rep(f, reps)
%MEDIR_REP Ejecuta f() reps veces y devuelve TODOS los tiempos (s).
%
%   [tiempos, x, it, res] = medir_rep(f, reps)
%
%   A diferencia de medir.m, no resume: devuelve el vector de tiempos para
%   poder reportar mediana y rango intercuartílico (ver cuartiles.m).
%   x, it y res son los de la última repetición (son idénticos en todas).

    tiempos = zeros(reps, 1);
    for r = 1:reps
        tic;
        [x, it, res] = f();
        tiempos(r) = toc;
    end
end

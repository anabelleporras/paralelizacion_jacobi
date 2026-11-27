function [q1, med, q3] = cuartiles(v)
%CUARTILES Primer cuartil, mediana y tercer cuartil de un vector.
%
%   [q1, med, q3] = cuartiles(v)
%
%   Interpolación lineal entre datos ordenados (método 7 de Hyndman y Fan,
%   el mismo que usa quantile en R y numpy por defecto). Se implementa aquí
%   para no depender del Statistics and Machine Learning Toolbox.

    v = sort(v(:));
    q = @(p) interpolar(v, p);
    q1  = q(0.25);
    med = q(0.50);
    q3  = q(0.75);
end

function y = interpolar(v, p)
    m = numel(v);
    h = (m - 1) * p + 1;
    lo = floor(h);
    hi = min(lo + 1, m);
    y = v(lo) + (h - lo) * (v(hi) - v(lo));
end

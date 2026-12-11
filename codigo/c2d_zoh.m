function [Ad, Bd] = c2d_zoh(A, B, Ts)
%C2D_ZOH  Discretizacion exacta con retenedor de orden cero (solo base MATLAB).
    n = size(A, 1);  m = size(B, 2);
    M = expm([A, B; zeros(m, n+m)]*Ts);
    Ad = M(1:n, 1:n);
    Bd = M(1:n, n+1:n+m);
end

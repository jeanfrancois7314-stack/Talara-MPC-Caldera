function [x, info] = qp_hildreth(H, f, A, b, Hinv)
%QP_HILDRETH  QP convexo con restricciones lineales (solo base MATLAB).
%
%       min  0.5*x'*H*x + f'*x      s.t.   A*x <= b
%
%   Metodo de Hildreth (descenso por coordenadas sobre el problema dual),
%   el algoritmo clasico del MPC con restricciones (Wang, 2009). Evita
%   depender de Optimization Toolbox; es suficiente para los QP pequenos
%   (< 30 variables) del MPC de la caldera.
%
%   [x, info] = qp_hildreth(H, f, A, b, Hinv)   Hinv es opcional (inv(H)).

    if nargin < 5 || isempty(Hinv), Hinv = inv(H); end
    x = -Hinv*f;                              % solucion sin restricciones
    info.iter = 0;  info.activo = false;
    if all(A*x <= b + 1e-9), return; end       % no hay restricciones activas

    info.activo = true;
    P   = A*Hinv*A';
    d   = b + A*Hinv*f;
    m   = numel(b);
    lam = zeros(m, 1);
    pd  = diag(P);
    for it = 1:2000
        lam_old = lam;
        for i = 1:m
            if pd(i) > 1e-12
                w = P(i,:)*lam - pd(i)*lam(i);
                lam(i) = max(0, -(d(i) + w)/pd(i));
            end
        end
        info.iter = it;
        if max(abs(lam - lam_old)) < 1e-8, break; end
    end
    x = -Hinv*(f + A'*lam);
end

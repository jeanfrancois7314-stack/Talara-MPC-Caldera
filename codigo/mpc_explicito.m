function ex = mpc_explicito(mpc, lim, clase)
%MPC_EXPLICITO  Ley de control del MPC en forma cerrada (sin optimizador en linea).
%   ex = mpc_explicito(mpc, lim, clase)     clase: 'double' (defecto) o 'single'
%
%   Sin restricciones activas, el MPC con indice
%        J = sum (y_j - r)' Qy (y_j - r) + sum du_m' R du_m
%   tiene solucion  dU* = -(Theta'Qbar Theta + Rbar)^-1 Theta'Qbar (yfree - rr).
%   Solo se aplica el primer movimiento du_0, que resulta LINEAL en las variables
%   medidas/estimadas:
%        du = Kr*(r - dy) - Kx*x - Ku*u_prev - Kq*d
%   (x: estado estimado de 6 variables, dy: disturbio de salida estimado,
%    d: carga medida qs - qs_nom). Las restricciones se imponen recortando u
%   (velocidad y rango); el observador usa la u APLICADA (anti-windup).
    if nargin < 3, clase = 'double'; end
    P = mpc.P;  n = mpc.n;
    K  = (mpc.H/2) \ (mpc.Theta'*mpc.Qbar);       % (2M x 2P)
    K1 = K(1:2, :);                                % primer movimiento
    E  = repmat(eye(2), P, 1);

    ex.Kr  = K1*E;            % 2x2   referencia (y disturbio de salida)
    ex.Kx  = K1*mpc.Phi;      % 2xn   estado estimado
    ex.Ku  = K1*mpc.PsiBu;    % 2x2   accion previa
    ex.Kq  = K1*mpc.PsiBq;    % 2x1   carga medida (anticipacion)
    ex.Lc  = mpc.Lc;          % (n+2)x2  correccion del observador
    ex.Ca  = mpc.Ca;          % 2x(n+2)
    ex.Aa  = mpc.Aa;          % (n+2)x(n+2)
    ex.Bau = mpc.Bau;         % (n+2)x2
    ex.Baq = mpc.Baq;         % (n+2)x1
    ex.umin = lim.umin(:);  ex.umax = lim.umax(:);  ex.dumax = lim.dumax(:);
    f = fieldnames(ex);
    for i = 1:numel(f), ex.(f{i}) = cast(ex.(f{i}), clase); end
    ex.n = n;  ex.P = P;  ex.M = mpc.M;  ex.Ts = mpc.Ts;  ex.clase = clase;
end

% ANMPC_PASO  Un ciclo del MPC no lineal ADAPTATIVO (EKF de estado + disturbio + parametros).
%   [u, st] = anmpc_paso(M, st, ydv, rdv, dqs, uprev, adapt, mask, qth, Rn, h)
%   Misma logica que usa estudio_adaptativo.m, en un archivo propio para el bloque de Simulink.
function [u, st] = anmpc_paso(M, st, ydv, rdv, dqs, uprev, adapt, mask, qth, Rn, h)
%  Un ciclo del NMPC adaptativo: EKF (estado + disturbio + parametros) -> respuesta libre no lineal
%  con el modelo adaptado -> sensibilidades locales -> QP -> primer movimiento.
    P0 = M.P0;  Ts = M.Ts;  Np = M.P;  Mm = M.M;  u0 = M.u0;  p0 = M.p0;
    T6 = [1; 1e-6; 100; 1; 1; 1];
    y = [ydv(1); ydv(2) + p0];  r = [rdv(1); rdv(2) + p0];  qs = dqs + u0(3);  uab = u0(1:2) + uprev;
    z = st.z;  dy = st.dy;  th = st.th;  Pk = st.Pk;  P = param_de(P0, th);
    [Ad, Bu, Cy, As, Bs, Bds] = linealizar_e(P, z, uab, qs, Ts);
    [G, Hth] = dth_e(P0, z, uab, qs, th);
    A = zeros(12);  A(1:6, 1:6) = As;  A(1:6, 9:12) = G;
    B = zeros(12, 3);  B(1:6, 1:2) = Bs;  B(1:6, 3) = Bds;
    Ad12 = c2d_zoh(A, B, Ts);
    C  = [Cy, eye(2), Hth];
    Qn = zeros(12);  Qn(1:6, 1:6) = 1e-6*eye(6);  Qn(7:8, 7:8) = 1e-4*eye(2);  Qn(9:12, 9:12) = diag(qth);
    % --- correccion del EKF con la medicion ---
    e = y - (plant_output(z, P) + dy);
    K = Pk*C'/(C*Pk*C' + Rn*eye(2));
    K(9:12, :) = K(9:12, :).*repmat(double(adapt)*mask(:), 1, 2);
    d = K*e;
    z  = z + d(1:6)./T6;  dy = dy + d(7:8);  th = min(max(th + d(9:12), 0.4), 2.5);
    Pk = (eye(12) - K*C)*Pk;  P = param_de(P0, th);
    % --- respuesta libre NO LINEAL con el modelo adaptado ---
    zz = z;  Yf = zeros(2*Np, 1);
    for j = 1:Np
        zz = step_e(zz, uab, qs, Ts, P, h);
        Yf(2*j-1:2*j) = plant_output(zz, P) + dy;
    end
    Th = theta_blocks(Ad, Bu, Cy, Np, Mm);
    H  = 2*(Th'*M.Qbar*Th + M.Rbar);  H = (H + H')/2;
    f  = 2*Th'*M.Qbar*(Yf - repmat(r, Np, 1));
    b  = [repmat(M.umax - uprev, Mm, 1); repmat(uprev - M.umin, Mm, 1); repmat(M.dumax, Mm, 1); repmat(M.dumax, Mm, 1)];
    dU = qp_hildreth(H, f, M.Ac, b, inv(H));
    u = uprev + dU(1:2);
    u = min(max(u, uprev - M.dumax), uprev + M.dumax);
    u = min(max(u, M.umin), M.umax);
    znext = step_e(z, u0(1:2) + u, qs, Ts, P, h);
    st.z = znext;  st.dy = dy;  st.th = th;  st.Pk = Ad12*Pk*Ad12' + Qn;
end

function Pt = param_de(P0, th)
    Pt = P0;  Pt.Td = P0.Td*th(1);  Pt.Ad = P0.Ad*th(2);  Pt.tauQ = P0.tauQ*th(3);  Pt.etaQ = th(4);
end

function dz = ode_e(z, uc, qs, P)
%  Planta de 6 estados con rendimiento del calor etaQ (por defecto 1).
    eta = 1;  if isfield(P, 'etaQ'), eta = P.etaQ; end
    dx = boiler_core(z(1:4), z(6), z(5)*1e6*eta, qs, P);
    dz = [dx(:); (uc(2) - z(5))/P.tauQ; (uc(1) - z(6))/P.tauF];
end

function z = step_e(z, uc, qs, Ts, P, h)
    n = max(1, round(Ts/h));  h = Ts/n;
    for i = 1:n
        k1 = ode_e(z, uc, qs, P);  k2 = ode_e(z + h/2*k1, uc, qs, P);
        k3 = ode_e(z + h/2*k2, uc, qs, P);  k4 = ode_e(z + h*k3, uc, qs, P);
        z = z + h/6*(k1 + 2*k2 + 2*k3 + k4);
    end
end

function J = jac(fun, z0)
    f0 = fun(z0);  J = zeros(numel(f0), numel(z0));
    for i = 1:numel(z0)
        d = 1e-6*max(abs(z0(i)), 1);
        zp = z0;  zp(i) = zp(i) + d;  zm = z0;  zm(i) = zm(i) - d;
        J(:, i) = (fun(zp) - fun(zm))/(2*d);
    end
end

function [Ad, Bu, Cy, As, Bs, Bds] = linealizar_e(P, z, uab, qs, Ts)
    T = diag([1, 1e-6, 100, 1, 1, 1]);
    A  = jac(@(zz) ode_e(zz, uab, qs, P), z);
    B  = jac(@(uu) ode_e(z, uu, qs, P), uab);
    Bd = jac(@(dd) ode_e(z, uab, dd, P), qs);
    C  = jac(@(zz) plant_output(zz, P), z);
    As = T*A/T;  Bs = T*B;  Bds = T*Bd;  Cy = C/T;
    [Ad, Bx] = c2d_zoh(As, [Bs, Bds], Ts);  Bu = Bx(:, 1:2);
end

function [G, Hth] = dth_e(P0, z, uab, qs, th)
%  Sensibilidad de la dinamica (G) y de la salida (Hth) respecto a cada parametro.
    d = 1e-3;  T6 = [1; 1e-6; 100; 1; 1; 1];  G = zeros(6, 4);  Hth = zeros(2, 4);
    for i = 1:4
        tp = th;  tm = th;  tp(i) = tp(i) + d;  tm(i) = tm(i) - d;
        Pp = param_de(P0, tp);  Pm = param_de(P0, tm);
        G(:, i)   = (ode_e(z, uab, qs, Pp) - ode_e(z, uab, qs, Pm))/(2*d).*T6;
        Hth(:, i) = (plant_output(z, Pp) - plant_output(z, Pm))/(2*d);
    end
end

function Theta = theta_blocks(Ad, Bu, C, P, M)
    n = size(Ad, 1);  ny = size(C, 1);  nu = size(Bu, 2);
    Psi = cell(P, 1);  S = zeros(n);  Apow = eye(n);
    for j = 1:P
        S = S + Apow;  Apow = Apow*Ad;  Psi{j} = C*S;
    end
    Theta = zeros(ny*P, nu*M);
    for j = 1:P
        for m = 1:min(j, M)
            Theta((j-1)*ny+1:j*ny, (m-1)*nu+1:m*nu) = Psi{j-m+1}*Bu;
        end
    end
end

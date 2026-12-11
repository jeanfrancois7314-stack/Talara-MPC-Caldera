function [u, xa_next, info] = nmpc_step(nm, xa_prior, ydv, rdv, dqs, uprev)
%NMPC_STEP  Un ciclo del MPC no lineal. Mismas convenciones que mpc_move:
%   ydv, rdv: [nivel (m); presion (MPa) - p0];  dqs = qs - qs_nom;  uprev, u: desviaciones
%   xa = [z (6 estados fisicos absolutos); disturbio de salida (2)]
    P = nm.Pp;  Ts = nm.Ts;  Np = nm.P;  M = nm.M;  nu = 2;  ny = 2;  n = 6;
    u0 = nm.u0;  p0 = nm.p0;
    y   = [ydv(1); ydv(2) + p0];
    r   = [rdv(1); rdv(2) + p0];
    qs  = dqs + u0(3);
    uab = u0(1:2) + uprev;
    zh  = xa_prior(1:n);  dy = xa_prior(n+1:n+2);
    sw  = warning('off', 'all');                    % polinomios de vapor fuera de rango: sin ruido
    info = struct('ok', true);

    % ---- 1) modelo local y observador ---------------------------------------------
    if nm.lin_each
        [Ad, Bu, ~, Cy] = nmpc_linealizar(P, zh, uab, qs, Ts);
        Aa = blkdiag(Ad, eye(ny));  Ca = [Cy, eye(ny)];
        Pk = nm.Pk0;
        for it = 1:nm.nric
            K  = Aa*Pk*Ca'/(Ca*Pk*Ca' + nm.Rn);
            Pk = Aa*Pk*Aa' - K*Ca*Pk*Aa' + nm.Qn;
        end
        Lc = Pk*Ca'/(Ca*Pk*Ca' + nm.Rn);
    else
        Lc = nm.mpc.Lc;
    end
    e    = y - (plant_output(zh, P) + dy);
    corr = Lc*e;
    zh   = zh + corr(1:n)./[1; 1e-6; 100; 1; 1; 1];  % deshace el escalado de estados
    dy   = dy + corr(n+1:n+ny);

    % ---- 2) respuesta libre NO LINEAL ----------------------------------------------
    zz = zh;  Yfree = zeros(ny*Np, 1);
    for j = 1:Np
        zz = plant_step(zz, uab, qs, Ts, P, nm.h);
        Yfree((j-1)*ny+1:j*ny) = plant_output(zz, P) + dy;
    end

    % ---- 3) sensibilidad y QP ---------------------------------------------------------
    if nm.lin_each
        Theta = theta_blocks(Ad, Bu, Cy, Np, M);
        H = 2*(Theta'*nm.Qbar*Theta + nm.Rbar);  H = (H + H')/2;  Hinv = inv(H);
    else
        Theta = nm.mpc.Theta;  H = nm.mpc.H;  Hinv = nm.mpc.Hinv;
    end
    if ~all(isfinite(Yfree)) || ~all(isfinite(Theta(:)))
        du = [0; 0];  info.ok = false;               % respaldo: mantener la orden
    else
        f  = 2*Theta'*nm.Qbar*(Yfree - repmat(r, Np, 1));
        b  = [ repmat(nm.mpc.umax - uprev, M, 1);
               repmat(uprev - nm.mpc.umin, M, 1);
               repmat(nm.mpc.dumax, M, 1);
               repmat(nm.mpc.dumax, M, 1) ];
        dU = qp_hildreth(H, f, nm.mpc.Ac, b, Hinv);
        du = dU(1:nu);
    end
    u = uprev + du;
    u = min(max(u, uprev - nm.mpc.dumax), uprev + nm.mpc.dumax);
    u = min(max(u, nm.mpc.umin), nm.mpc.umax);

    % ---- 4) estado para el siguiente ciclo (modelo no lineal) ---------------------
    znext   = plant_step(zh, u0(1:2) + u, qs, Ts, P, nm.h);
    xa_next = [znext; dy];
    warning(sw);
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

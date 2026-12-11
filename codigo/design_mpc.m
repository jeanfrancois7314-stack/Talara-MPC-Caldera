function mpc = design_mpc(L, Ts, cfg)
%DESIGN_MPC  Controlador predictivo multivariable (MIMO) con restricciones.
%
%   mpc = design_mpc(L, Ts, cfg)
%
%   Modelo de prediccion: L (6 estados, con actuadores) discretizado con
%   retenedor de orden cero a Ts; entradas manipuladas  u = [qf; Q],
%   perturbacion medida qs (anticipacion), salidas y = [nivel; presion].
%
%   Formulacion (incremental, forma de velocidad):
%     min_{dU}  sum_{j=1..P} (y_j - r)' Qy (y_j - r) + sum_{m=0..M-1} du_m' R du_m
%     s.a.  umin <= u_prev + sum du <= umax,   dumin <= du <= dumax
%
%   Estimador: filtro de Kalman estacionario sobre el modelo aumentado con
%   un disturbio de salida constante por canal (accion integral / error nulo).
%
%   cfg: P, M, tol_l, tol_p, du_ref, lambda, umin, umax, dumax

    n = size(L.A, 1);  ny = 2;  nu = 2;
    [Ad, Bx] = c2d_zoh(L.A, [L.B, L.Bd], Ts);
    Bu = Bx(:, 1:2);  Bq = Bx(:, 3);  C = L.C;
    P = cfg.P;  M = cfg.M;

    % ---- matrices de prediccion ------------------------------------------
    Psi = cell(P, 1);              % Psi_j = C * sum_{i=0}^{j-1} Ad^i
    Phi = zeros(ny*P, n);          % C*Ad^j
    S = zeros(n); Apow = eye(n);
    for j = 1:P
        S = S + Apow;              % sum_{i=0}^{j-1} Ad^i
        Apow = Apow*Ad;            % Ad^j
        Psi{j} = C*S;
        Phi((j-1)*ny+1:j*ny, :) = C*Apow;
    end
    Theta = zeros(ny*P, nu*M);     % respuesta a los incrementos du_m
    for j = 1:P
        for m = 1:min(j, M)
            Theta((j-1)*ny+1:j*ny, (m-1)*nu+1:m*nu) = Psi{j-m+1}*Bu;
        end
    end
    PsiBu = zeros(ny*P, nu);  PsiBq = zeros(ny*P, 1);
    for j = 1:P
        PsiBu((j-1)*ny+1:j*ny, :) = Psi{j}*Bu;
        PsiBq((j-1)*ny+1:j*ny)    = Psi{j}*Bq;
    end

    % ---- pesos ------------------------------------------------------------
    Qy = diag([1/cfg.tol_l^2, 1/cfg.tol_p^2]);
    R  = cfg.lambda*diag(1./cfg.du_ref.^2);
    Qbar = kron(eye(P), Qy);   Rbar = kron(eye(M), R);
    H    = 2*(Theta'*Qbar*Theta + Rbar);
    H    = (H + H')/2;

    % ---- restricciones en forma  A*dU <= b0 + Bu_prev*u_prev -------------
    Acum = kron(tril(ones(M)), eye(nu));            % u_k+m = u_prev + Acum*dU
    Ac = [ Acum; -Acum; eye(nu*M); -eye(nu*M)];
    mpc.Ac = Ac;
    mpc.umin = cfg.umin(:);  mpc.umax = cfg.umax(:);  mpc.dumax = cfg.dumax(:);

    % ---- estimador de Kalman (modelo aumentado con disturbio de salida) --
    Aa = blkdiag(Ad, eye(ny));  Ca = [C, eye(ny)];
    Qn = blkdiag(cfg.Qx, cfg.Qd);  Rn = cfg.Rn;
    Pk = eye(n+ny);
    for it = 1:5000
        K   = Aa*Pk*Ca'/(Ca*Pk*Ca' + Rn);
        Pn  = Aa*Pk*Aa' - K*Ca*Pk*Aa' + Qn;
        if max(abs(Pn(:) - Pk(:))) < 1e-12*max(1,max(abs(Pn(:)))), Pk = Pn; break; end
        Pk = Pn;
    end
    mpc.Lc = Pk*Ca'/(Ca*Pk*Ca' + Rn);     % ganancia de correccion (forma actual)
    mpc.Aa = Aa;  mpc.Ca = Ca;
    mpc.Bau = [Bu; zeros(ny, nu)];  mpc.Baq = [Bq; zeros(ny, 1)];

    mpc.Ad = Ad; mpc.Bu = Bu; mpc.Bq = Bq; mpc.C = C;
    mpc.Phi = Phi; mpc.Theta = Theta; mpc.PsiBu = PsiBu; mpc.PsiBq = PsiBq;
    mpc.Qbar = Qbar; mpc.H = H; mpc.Hinv = inv(H);
    mpc.P = P; mpc.M = M; mpc.n = n; mpc.Ts = Ts;
end

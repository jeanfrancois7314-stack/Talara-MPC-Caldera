function estudio_adaptativo()
%ESTUDIO_ADAPTATIVO  MPC NO LINEAL ADAPTATIVO: estima parametros inciertos EN LINEA.
%
%   Idea: el modelo de prediccion tiene parametros que pueden estar mal o cambiar con el tiempo.
%   Un filtro de Kalman extendido (EKF) estima el estado Y los parametros theta a partir de
%   nivel y presion; en cada muestra el MPC predice y se relineariza con theta estimado.
%   theta = [Td, Ad, tauQ, etaQ]  (factores multiplicativos; etaQ = rendimiento del calor).
%
%   Experimentos (escenario "programa": nivel +5 cm en t=60, carga +10 % en t=500,
%   presion +0.1 MPa en t=1000):
%     A) el poder calorifico del combustible BAJA 15 % de golpe en t=300 s (etaQ: 1 -> 0.85)
%     B) sin cambio (etaQ = 1): el adaptativo no debe empeorar nada
%     C) el poder calorifico se DEGRADA en rampa de 1.0 a 0.85 entre t=300 y t=900 s
%     D) identificabilidad: cuanto se aprende de Td, Ad y tauQ por separado
%   Controladores: MPC lineal (perturbacion de SALIDA, el de siempre), MPC lineal con
%   perturbacion de ENTRADA (linea base fuerte), NMPC sin adaptar, ADAPTATIVO y ORACULO
%   (conoce el parametro exacto en todo instante: cota de lo que se puede lograr).
%   Uso:   >> estudio_adaptativo
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    out  = fullfile(raiz, 'resultados');  if ~exist(out, 'dir'), mkdir(out); end
    diary(fullfile(out, 'adaptativo.txt'));
    warning('off', 'all');
    Ts = 5; Tsim = 1500;
    W = preparar_diseno(Ts);  P = W.P;  mm = W.mpc;  cfg = W.cfg;
    [~, u0] = boiler_equilibrium(P);
    M = struct('P', mm.P, 'M', mm.M, 'Ts', Ts, 'Qbar', mm.Qbar, 'Ac', mm.Ac, 'umin', mm.umin, ...
        'umax', mm.umax, 'dumax', mm.dumax, 'P0', P, 'u0', u0, 'p0', P.p0/1e6);
    M.Rbar = kron(eye(mm.M), cfg.lambda*diag(1./cfg.du_ref.^2));
    p0 = P.p0/1e6;
    esc.r  = @(t) [0.05*(t >= 60); p0 + 0.1*(t >= 1000)];
    esc.qs = @(t) P.qs0*(1 + 0.10*(t >= 500));
    q = 1e-3;  qth = [q q q q];  mEta = [0 0 0 1];  th1 = [1 1 1 1]';
    uno = @(t) 1.0;
    step_eta = @(t) 1.0 - 0.15*(t >= 300);
    ramp_eta = @(t) 1.0 - 0.15*min(max((t - 300)/600, 0), 1);
    ven = [60 300; 300 500; 500 1000; 1000 1500];
    Ra = struct();  Rc = struct();

    fprintf('\n===== A) El poder calorifico baja 15 %% de golpe en t = 300 s =====\n');
    cab();
    Ra.sal = lazo_lin(mm, esc, P, step_eta, Ts, Tsim, false);          fila('MPC lineal (pert. de SALIDA)', Ra.sal, ven, Ts);
    Ra.ent = lazo_lin(mm, esc, P, step_eta, Ts, Tsim, true);           fila('MPC lineal (pert. de ENTRADA)', Ra.ent, ven, Ts);
    Ra.nom = lazo_adapt(M, esc, P, step_eta, false, mEta, qth, th1, [], Tsim);  fila('NMPC nominal (sin adaptar)', Ra.nom, ven, Ts);
    Ra.ada = lazo_adapt(M, esc, P, step_eta, true,  mEta, qth, th1, [], Tsim);  fila('ADAPTATIVO (estima etaQ)', Ra.ada, ven, Ts);
    Ra.ora = lazo_adapt(M, esc, P, step_eta, false, mEta, qth, th1, @(t) [1 1 1 step_eta(t)]', Tsim); fila('ORACULO (conoce etaQ)', Ra.ora, ven, Ts);
    fprintf('   etaQ estimado: t=300 -> %.3f | t=400 -> %.3f | final -> %.3f   (real despues de 300 s: 0.850)\n', ...
        Ra.ada.th(61, 4), Ra.ada.th(81, 4), Ra.ada.th(end, 4));

    fprintf('\n===== B) Sin cambio (etaQ = 1): el adaptativo no debe empeorar =====\n');
    cab();
    fila('MPC lineal (pert. de SALIDA)',  lazo_lin(mm, esc, P, uno, Ts, Tsim, false), ven, Ts);
    fila('MPC lineal (pert. de ENTRADA)', lazo_lin(mm, esc, P, uno, Ts, Tsim, true),  ven, Ts);
    fila('ADAPTATIVO (estima etaQ)',      lazo_adapt(M, esc, P, uno, true, mEta, qth, th1, [], Tsim), ven, Ts);

    fprintf('\n===== C) El poder calorifico se degrada en rampa (1.0 -> 0.85 entre 300 y 900 s) =====\n');
    cab();
    Rc.sal = lazo_lin(mm, esc, P, ramp_eta, Ts, Tsim, false);          fila('MPC lineal (pert. de SALIDA)', Rc.sal, ven, Ts);
    Rc.ent = lazo_lin(mm, esc, P, ramp_eta, Ts, Tsim, true);           fila('MPC lineal (pert. de ENTRADA)', Rc.ent, ven, Ts);
    Rc.ada = lazo_adapt(M, esc, P, ramp_eta, true,  mEta, qth, th1, [], Tsim);  fila('ADAPTATIVO (estima etaQ)', Rc.ada, ven, Ts);
    Rc.ora = lazo_adapt(M, esc, P, ramp_eta, false, mEta, qth, th1, @(t) [1 1 1 ramp_eta(t)]', Tsim); fila('ORACULO (conoce etaQ)', Rc.ora, ven, Ts);
    fprintf('   etaQ estimado vs real:  ');
    for tt = [300 600 900 1200], fprintf('t=%d: %.3f (real %.3f)   ', tt, Rc.ada.th(tt/Ts + 1, 4), ramp_eta(tt)); end
    fprintf('\n');

    fprintf('\n===== D) Identificabilidad de los otros parametros (planta con UN parametro mal) =====\n');
    fprintf('%-26s | %-10s | %9s %9s %9s | theta final estimado\n', 'Caso', 'Control', 'J nominal', 'J oraculo', 'J adapt.');
    casos = {'Td real = 1.2 x nominal', [1.2 1 1 1], [1 0 0 0]; 'Ad real = 0.8 x nominal', [1 0.8 1 1], [0 1 0 0]; ...
             'tauQ real = 1.5 x nominal', [1 1 1.5 1], [0 0 1 0]};
    for c = 1:size(casos, 1)
        Pp = param_de(P, casos{c, 2}');
        Rn_ = lazo_adapt(M, esc, Pp, uno, false, casos{c, 3}, qth, th1, [], Tsim);
        Ro_ = lazo_adapt(M, esc, Pp, uno, false, casos{c, 3}, qth, casos{c, 2}', [], Tsim);   % ideal: arranca ya con los parametros reales
        Rd_ = lazo_adapt(M, esc, Pp, uno, true,  casos{c, 3}, qth, th1, [], Tsim);
        fprintf('%-26s | %-10s | %9.0f %9.0f %9.0f | %s\n', casos{c, 1}, 'NMPC', Jtot(Rn_, Ts), Jtot(Ro_, Ts), Jtot(Rd_, Ts), mat2str(round(Rd_.th(end, :), 3)));
    end

    % ---- figuras -----------------------------------------------------------------------
    figA = figura('Adaptativo A: cambio brusco', Ra, step_eta, 'El poder calorifico baja 15 % en t = 300 s (la caldera "no lo sabe")');
    figC = figura('Adaptativo C: deriva', Rc, ramp_eta, 'El poder calorifico se degrada poco a poco (1.0 a 0.85)');
    drawnow;
    guardar(figA, out, 'adaptativo_A_cambio_brusco');  guardar(figC, out, 'adaptativo_C_deriva');
    save(fullfile(out, 'adaptativo.mat'), 'Ra', 'Rc');
    diary off;
    try
        zip(fullfile(raiz, 'resultados_adaptativo.zip'), {fullfile(out, 'adaptativo.txt'), fullfile(out, 'adaptativo_A_cambio_brusco.png'), fullfile(out, 'adaptativo_C_deriva.png')});
        fprintf('=== LISTO. Envia: %s\n', fullfile(raiz, 'resultados_adaptativo.zip'));
    catch ME
        fprintf('No se pudo crear el zip (%s). Envia los archivos adaptativo.* de la carpeta resultados.\n', ME.message);
    end
end

% ====================================== utilidades =========================================
function cab()
    fprintf('%-32s | %9s | %9s %11s %9s %9s\n', 'Controlador', 'J total', 'nivel', 'calor baja', 'carga', 'presion');
end

function fila(nombre, R, ven, Ts)
    w = zeros(1, size(ven, 1));
    for i = 1:size(ven, 1), w(i) = Jven(R, ven(i, 1), ven(i, 2), Ts); end
    fprintf('%-32s | %9.0f | %9.0f %11.0f %9.0f %9.0f\n', nombre, sum(w), w);
end

function J = Jven(R, a, b, Ts)
    idx = R.t >= a & R.t < b;  E = R.r(idx, :) - R.y(idx, :);
    J = sum((E(:,1)/0.02).^2 + (E(:,2)/0.05).^2)*Ts;
end

function J = Jtot(R, Ts), J = Jven(R, 60, 1500, Ts); end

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

function [u, st] = astep(M, st, ydv, rdv, dqs, uprev, adapt, mask, qth, Rn, h)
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

function R = lazo_adapt(M, esc, Pplant, eta_t, adapt, mask, qth, th0, oracle, T)
    Ts = M.Ts;  N = round(T/Ts);  p0 = M.p0;
    [x0, u0] = boiler_equilibrium(Pplant);  z = [x0; u0(2); u0(1)];
    [xm, um] = boiler_equilibrium(param_de(M.P0, th0));
    st.z = [xm; um(2); um(1)];  st.dy = [0; 0];  st.th = th0(:);
    st.Pk = diag([1e-6*ones(1, 6), 1e-4*ones(1, 2), 0.04*ones(1, 4)]);
    R.t = (0:N-1)'*Ts;  R.y = zeros(N, 2);  R.r = zeros(N, 2);  R.u = zeros(N, 2);  R.th = zeros(N, 4);
    uprev = [0; 0];
    for k = 1:N
        t = R.t(k);  qs = esc.qs(t);  rk = esc.r(t);
        Pt = Pplant;  Pt.etaQ = eta_t(t);  y = plant_output(z, Pt);
        if ~isempty(oracle), st.th = oracle(t); end
        [u, st] = astep(M, st, [y(1); y(2) - p0], [rk(1); rk(2) - p0], qs - u0(3), uprev, adapt, mask, qth, 1e-6, 2.5);
        R.y(k, :) = y';  R.r(k, :) = [rk(1), rk(2)];  R.u(k, :) = [u0(1) + u(1), u0(2) + u(2)];  R.th(k, :) = st.th';
        uprev = u;
        z = step_e(z, u0(1:2) + u, qs, Ts, Pt, 1.0);
    end
end

function R = lazo_lin(mm, esc, Pplant, eta_t, Ts, T, con_entrada)
%  MPC lineal (matrices nominales). con_entrada = false: estimador de perturbacion de SALIDA
%  (el MPC de siempre). con_entrada = true: perturbacion de ENTRADA sobre qf y Q.
    n = mm.n;  Np = mm.P;  Mm = mm.M;  p0 = Pplant.p0/1e6;  N = round(T/Ts);
    Ad = mm.Aa(1:n, 1:n);  Bu = mm.Bau(1:n, :);  C = mm.Ca(:, 1:n);
    [x0, u0] = boiler_equilibrium(Pplant);  z = [x0; u0(2); u0(1)];
    if con_entrada
        Aa = [Ad, Bu; zeros(2, n), eye(2)];  Ca = [C, zeros(2, 2)];
        Qn = blkdiag(1e-6*eye(n), 1e-4*eye(2));  Rn = 1e-6*eye(2);  Pk = eye(n + 2);
        for it = 1:8000
            K  = Aa*Pk*Ca'/(Ca*Pk*Ca' + Rn);
            Pn = Aa*Pk*Aa' - K*Ca*Pk*Aa' + Qn;
            if max(abs(Pn(:) - Pk(:))) < 1e-12*max(1, max(abs(Pn(:)))), Pk = Pn; break; end
            Pk = Pn;
        end
        Lc = Pk*Ca'/(Ca*Pk*Ca' + Rn);
        Bq = mm.Baq(1:n);
    end
    R.t = (0:N-1)'*Ts;  R.y = zeros(N, 2);  R.r = zeros(N, 2);  R.u = zeros(N, 2);
    xa = zeros(n + 2, 1);  uprev = [0; 0];
    for k = 1:N
        t = R.t(k);  qs = esc.qs(t);  rk = esc.r(t);
        Pt = Pplant;  Pt.etaQ = eta_t(t);  y = plant_output(z, Pt);
        ydv = [y(1); y(2) - p0];  rdv = [rk(1); rk(2) - p0];  dq = qs - u0(3);
        if ~con_entrada
            [u, xa] = mpc_move(mm, xa, ydv, rdv, dq, uprev);
        else
            xa = xa + Lc*(ydv - Ca*xa);  x = xa(1:n);  dud = xa(n+1:n+2);
            yfree = mm.Phi*x + mm.PsiBu*(uprev + dud) + mm.PsiBq*dq;
            f = 2*mm.Theta'*mm.Qbar*(yfree - repmat(rdv, Np, 1));
            b = [repmat(mm.umax - uprev, Mm, 1); repmat(uprev - mm.umin, Mm, 1); repmat(mm.dumax, Mm, 1); repmat(mm.dumax, Mm, 1)];
            dU = qp_hildreth(mm.H, f, mm.Ac, b, mm.Hinv);
            u = uprev + dU(1:2);
            xa = Aa*xa + [Bu*u + Bq*dq; 0; 0];
        end
        u = min(max(u, uprev - mm.dumax), uprev + mm.dumax);  u = min(max(u, mm.umin), mm.umax);
        R.y(k, :) = y';  R.r(k, :) = [rk(1), rk(2)];  R.u(k, :) = [u0(1) + u(1), u0(2) + u(2)];
        uprev = u;
        z = step_e(z, u0(1:2) + u, qs, Ts, Pt, 1.0);
    end
end

function f = figura(nombre, R, eta_t, tit)
    f = figure('Name', nombre, 'Position', [100 100 950 800], 'Color', 'w');
    try, theme(f, 'light'); catch, end
    c.sal = [0.84 0.15 0.16];  c.ent = [0.93 0.69 0.13];  c.ada = [0.17 0.63 0.17];  c.ora = [0.5 0.5 0.5];
    subplot(4, 1, 1); hold on; grid on;
    plot(R.sal.t, R.sal.y(:,1)*100, 'Color', c.sal, 'LineWidth', 1.3);  plot(R.ent.t, R.ent.y(:,1)*100, 'Color', c.ent, 'LineWidth', 1.3);
    plot(R.ada.t, R.ada.y(:,1)*100, 'Color', c.ada, 'LineWidth', 1.8);  plot(R.ora.t, R.ora.y(:,1)*100, '--', 'Color', c.ora, 'LineWidth', 1.3);
    plot(R.ada.t, R.ada.r(:,1)*100, 'k-.');  ylabel('Nivel [cm]'); title(tit);
    legend('MPC lineal (pert. salida)', 'MPC lineal (pert. entrada)', 'ADAPTATIVO', 'oraculo', 'referencia', 'Location', 'northeast');
    subplot(4, 1, 2); hold on; grid on;
    plot(R.sal.t, R.sal.y(:,2), 'Color', c.sal, 'LineWidth', 1.3);  plot(R.ent.t, R.ent.y(:,2), 'Color', c.ent, 'LineWidth', 1.3);
    plot(R.ada.t, R.ada.y(:,2), 'Color', c.ada, 'LineWidth', 1.8);  plot(R.ora.t, R.ora.y(:,2), '--', 'Color', c.ora, 'LineWidth', 1.3);
    ylabel('Presion [MPa]');
    subplot(4, 1, 3); hold on; grid on;
    plot(R.sal.t, R.sal.u(:,2), 'Color', c.sal, 'LineWidth', 1.3);  plot(R.ent.t, R.ent.u(:,2), 'Color', c.ent, 'LineWidth', 1.3);
    plot(R.ada.t, R.ada.u(:,2), 'Color', c.ada, 'LineWidth', 1.8);  ylabel('Orden de calor Q [MW]');
    subplot(4, 1, 4); hold on; grid on;
    plot(R.ada.t, arrayfun(eta_t, R.ada.t), 'k', 'LineWidth', 1.5);  plot(R.ada.t, R.ada.th(:, 4), 'Color', c.ada, 'LineWidth', 1.8);
    ylabel('Rendimiento del calor'); xlabel('t [s]'); legend('real (la caldera no lo sabe)', 'estimado por el adaptativo', 'Location', 'southwest');
    ylim([0.8 1.05]);
end

function guardar(f, out, nombre)
    try, exportgraphics(f, fullfile(out, [nombre '.png']), 'Resolution', 130); catch, saveas(f, fullfile(out, [nombre '.png'])); end
end

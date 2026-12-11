function demo_didactica()
%DEMO_DIDACTICA  Siete figuras intuitivas (se muestran en pantalla y se guardan en
%   resultados/didactica, mas resultados_didactica.zip).
%     1 Sin controlador (lazo abierto)        5 El estimador "aprende" el error del modelo
%     2 Sin controlador vs con MPC            6 El proceso cambia poco con la carga
%     3 Con y sin medir el vapor              7 Ruido del sensor
%     4 Lo que el MPC predice (su plan)
%   Uso:   >> demo_didactica
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    out  = fullfile(raiz, 'resultados', 'didactica');
    if ~exist(out, 'dir'), mkdir(out); end
    Ts = 5; Tsim = 1500; t0 = 60;
    W = preparar_diseno(Ts);  P = W.P;  [x0, u0] = boiler_equilibrium(P);  p0 = P.p0/1e6;
    [e1, ~] = definir_escenario(P, 1, t0);
    [e3, ~] = definir_escenario(P, 3, t0);
    verde = [0.17 0.63 0.17];  rojo = [0.84 0.15 0.16];  azul = [0.12 0.47 0.71];  gris = [0.5 0.5 0.5];

    % ===== 1) SIN CONTROLADOR =====================================================
    f = nueva('1 Lazo abierto', [100 100 1050 560]);
    casos = {'Subo el vapor demandado +5 %', [0; 0; 0.05*u0(3)];
             'Subo el calor Q +5 %',         [0; 0.05*u0(2); 0];
             'Subo el agua de alimentacion +5 %', [0.05*u0(1); 0; 0]};
    t = (0:200)';
    for c = 1:3
        du = casos{c, 2};  z = [x0; u0(2); u0(1)];  Y = zeros(numel(t), 2);
        for k = 1:numel(t)
            y = plant_output(z, P);  Y(k, :) = [y(1)*100, y(2)];
            a = double(t(k) >= 20);
            z = plant_step(z, [u0(1) + a*du(1); u0(2) + a*du(2)], u0(3) + a*du(3), 1, P, 0.5);
        end
        subplot(2, 3, c);     plot(t, Y(:,1) - Y(1,1), 'Color', azul, 'LineWidth', 1.8); grid on;
        title(casos{c, 1}); if c == 1, ylabel('Nivel [cm]'); end
        subplot(2, 3, 3 + c); plot(t, Y(:,2) - Y(1,2), 'Color', rojo, 'LineWidth', 1.8); grid on;
        xlabel('t [s]'); if c == 1, ylabel('Presion [MPa]'); end
    end
    subplot(2,3,1); texto('al principio SUBE (swell)', 0.30, 0.85, azul);
    subplot(2,3,3); texto('al principio BAJA (shrink)', 0.05, 0.85, azul);
    subplot(2,3,4); texto('la presion cae sin parar', 0.05, 0.12, rojo);
    sgtitle('Sin controlador: la caldera no se estabiliza sola');
    guardar(f, out, 'did1_lazo_abierto');

    % ===== 2) SIN CONTROLADOR vs CON MPC ==========================================
    R3 = lazo_mpc(P, W, e3, Ts, Tsim, true, W.mpc);
    t = (0:600)';  z = [x0; u0(2); u0(1)];  Yo = zeros(numel(t), 2);
    for k = 1:numel(t)
        Yo(k, :) = plant_output(z, P)';
        z = plant_step(z, [u0(1); u0(2)], u0(3)*(1 + 0.1*(t(k) >= t0)), 1, P, 0.5);
    end
    ok = Yo(:,2) >= 6;
    f = nueva('2 Sin controlador vs con MPC', [100 100 820 720]);
    subplot(3,1,1); plot(t(ok), Yo(ok,1)*100, 'Color', gris, 'LineWidth', 1.8); hold on;
    plot(R3.t, R3.y(:,1)*100, 'Color', verde, 'LineWidth', 1.8); grid on; ylabel('Nivel [cm]');
    legend('sin controlador', 'con MPC', 'Location', 'southwest');
    title('Mismo evento: el vapor demandado sube 10 % en t = 60 s');
    subplot(3,1,2); plot(t(ok), Yo(ok,2), 'Color', gris, 'LineWidth', 1.8); hold on;
    plot(R3.t, R3.y(:,2), 'Color', verde, 'LineWidth', 1.8); grid on; ylabel('Presion [MPa]');
    texto('sin control la presion se desploma (el modelo vale solo sobre 6 MPa)', 0.30, 0.20, [.35 .35 .35]);
    subplot(3,1,3); plot(R3.t, R3.u(:,2), 'Color', verde, 'LineWidth', 1.8); hold on;
    plot(R3.t, R3.u(:,1)*max(R3.u(:,2))/max(R3.u(:,1)), '--', 'Color', azul, 'LineWidth', 1.3); grid on;
    ylabel('Ordenes'); xlabel('t [s]'); legend('calor Q [MW]', 'agua qf (escalada)', 'Location', 'southeast');
    guardar(f, out, 'did2_sin_vs_con');

    % ===== 3) CON Y SIN MEDIR EL VAPOR ============================================
    Rn = lazo_mpc(P, W, e3, Ts, Tsim, false, W.mpc);
    f = nueva('3 Medir la perturbacion', [100 100 820 720]);
    subplot(3,1,1); plot(Rn.t, Rn.y(:,1)*100, 'Color', rojo, 'LineWidth', 1.8); hold on;
    plot(R3.t, R3.y(:,1)*100, 'Color', verde, 'LineWidth', 1.8); grid on; ylabel('Nivel [cm]');
    legend('MPC SIN medir el vapor', 'MPC midiendo el vapor', 'Location', 'southeast');
    title('Medir la perturbacion (vapor) marca la diferencia');
    subplot(3,1,2); plot(Rn.t, Rn.y(:,2), 'Color', rojo, 'LineWidth', 1.8); hold on;
    plot(R3.t, R3.y(:,2), 'Color', verde, 'LineWidth', 1.8); grid on; ylabel('Presion [MPa]');
    subplot(3,1,3); plot(Rn.t, Rn.u(:,2), 'Color', rojo, 'LineWidth', 1.8); hold on;
    plot(R3.t, R3.u(:,2), 'Color', verde, 'LineWidth', 1.8); grid on; ylabel('Q [MW]'); xlabel('t [s]');
    m1 = metricas(struct('t', R3.t, 'y', R3.y, 'r', R3.r, 'u', R3.u), t0, [0.02 0.05]);
    m2 = metricas(struct('t', Rn.t, 'y', Rn.y, 'r', Rn.r, 'u', Rn.u), t0, [0.02 0.05]);
    fprintf('Fig 3: IAE de nivel con vapor medido = %.3f ; sin medir = %.3f\n', m1.iae(1), m2.iae(1));
    guardar(f, out, 'did3_anticipacion');

    % ===== 4) LO QUE EL MPC PREDICE ===============================================
    f = nueva('4 Prediccion del MPC', [100 100 1050 640]);
    esc4 = {e1, e3};  tit4 = {'Escalon de referencia de nivel (+5 cm) en t = 60 s', 'Aumento de vapor +10 % en t = 60 s'};
    k0 = 13;  Np = W.mpc.P;
    for c = 1:2
        Rr = lazo_mpc(P, W, esc4{c}, Ts, 400, true, W.mpc);
        xap = Rr.xa_prior(k0, :)';  y = Rr.y(k0, :)';  r = Rr.r(k0, :)';
        uprev = Rr.u(k0-1, :)' - u0(1:2);  dq = esc4{c}.qs(Rr.t(k0)) - u0(3);
        [Yp, Yf] = prediccion_mpc(W.mpc, xap, [y(1); y(2) - p0], [r(1); r(2) - p0], dq, uprev);
        tp = Rr.t(k0) + (1:Np)'*Ts;  idx = 1:(k0 + Np);
        for i = 1:2
            subplot(2, 2, (i-1)*2 + c); hold on; grid on;
            if i == 1, sc = 100; off = 0; yl = 'Nivel [cm]'; else, sc = 1; off = p0; yl = 'Presion [MPa]'; end
            plot(Rr.t(idx), Rr.y(idx, i)*sc, 'Color', azul, 'LineWidth', 1.8);
            plot(tp, (Yp(:, i) + off)*sc, '--', 'Color', verde, 'LineWidth', 1.8);
            plot(tp, (Yf(:, i) + off)*sc, ':',  'Color', rojo,  'LineWidth', 1.6);
            plot(Rr.t(idx), Rr.r(idx, i)*sc, '-.', 'Color', 'k', 'LineWidth', 1);
            xline(Rr.t(k0), ':', 'Color', gris);  ylabel(yl);
            if i == 1, title(tit4{c}); end
            if i == 2, xlabel('t [s]'); end
            if i == 1 && c == 1, legend('lo que realmente pasa', 'plan del MPC (prediccion)', 'si no hiciera nada', 'referencia', 'Location', 'southeast'); end
        end
    end
    sgtitle('El MPC mira al futuro: calcula un plan de 200 s y aplica solo el primer paso');
    guardar(f, out, 'did4_prediccion');

    % ===== 5) EL ESTIMADOR "APRENDE" EL ERROR DEL MODELO ==========================
    Pm = P;  Pm.Td = 1.2*P.Td;  Pm.Ad = 0.8*P.Ad;  Pm.tauQ = 1.5*P.tauQ;  Pm.md = Pm.mt - Pm.mr;
    Ra = lazo_mpc(P,  W, e1, Ts, Tsim, true, W.mpc);
    Rb = lazo_mpc(Pm, W, e1, Ts, Tsim, true, W.mpc);
    f = nueva('5 El estimador aprende', [100 100 1050 640]);
    subplot(2,2,1); plot(Ra.t, Ra.y(:,1)*100, 'Color', verde, 'LineWidth', 1.8); hold on;
    plot(Rb.t, Rb.y(:,1)*100, 'Color', rojo, 'LineWidth', 1.8); plot(Ra.t, Ra.r(:,1)*100, 'k-.');
    grid on; ylabel('Nivel [cm]'); title('Resultado en la planta');
    legend('planta = modelo', 'planta distinta del modelo', 'referencia', 'Location', 'southeast');
    subplot(2,2,3); plot(Ra.t, Ra.y(:,2), 'Color', verde, 'LineWidth', 1.8); hold on;
    plot(Rb.t, Rb.y(:,2), 'Color', rojo, 'LineWidth', 1.8); grid on; ylabel('Presion [MPa]'); xlabel('t [s]');
    subplot(2,2,2); plot(Ra.t, Ra.dy(:,1)*100, 'Color', verde, 'LineWidth', 1.8); hold on;
    plot(Rb.t, Rb.dy(:,1)*100, 'Color', rojo, 'LineWidth', 1.8); grid on;
    ylabel('Error estimado en nivel [cm]'); title('Lo que el estimador "aprende" del error del modelo');
    subplot(2,2,4); plot(Ra.t, Ra.dy(:,2)*1000, 'Color', verde, 'LineWidth', 1.8); hold on;
    plot(Rb.t, Rb.dy(:,2)*1000, 'Color', rojo, 'LineWidth', 1.8); grid on;
    ylabel('Error estimado en presion [kPa]'); xlabel('t [s]');
    sgtitle('Planta con Td +20 %, Ad -20 % y retardo de Q +50 %: el modelo del controlador no lo sabe');
    ma = metricas(struct('t', Ra.t, 'y', Ra.y, 'r', Ra.r, 'u', Ra.u), t0, [0.02 0.05]);
    mb = metricas(struct('t', Rb.t, 'y', Rb.y, 'r', Rb.r, 'u', Rb.u), t0, [0.02 0.05]);
    fprintf('Fig 5: IAE de nivel planta=modelo %.3f ; planta distinta %.3f\n', ma.iae(1), mb.iae(1));
    guardar(f, out, 'did5_aprende');

    % ===== 6) EL PROCESO CAMBIA POCO CON LA CARGA =================================
    f = nueva('6 Dependencia con la carga', [100 100 1050 420]);
    subplot(1,2,1); hold on; grid on;  cols = {rojo, azul, verde};  fr = [0.5 0.75 1.0];
    t = (0:150)';
    for q = 1:3
        [xe, ue] = boiler_equilibrium(P, fr(q)*P.qs0, P.p0);
        z = [xe; ue(2); ue(1)];  Yl = zeros(numel(t), 1);
        for k = 1:numel(t)
            y = plant_output(z, P);  Yl(k) = y(1)*100;
            z = plant_step(z, [ue(1); ue(2)], ue(3) + 2.0*(t(k) >= 10), 1, P, 0.5);
        end
        plot(t, Yl - Yl(1), 'Color', cols{q}, 'LineWidth', 1.8);
    end
    legend('carga 50 %', 'carga 75 %', 'carga 100 %', 'Location', 'southwest');
    title('Mismo escalon de vapor (+2 kg/s) a distintas cargas'); xlabel('t [s]'); ylabel('Nivel [cm]');
    subplot(1,2,2); fc = linspace(0.45, 1.15, 15);  zc = zeros(size(fc));
    for q = 1:numel(fc), zc(q) = cero_g11(P, fc(q)*P.qs0); end
    plot(fc*100, zc, 'o-', 'Color', rojo, 'LineWidth', 1.8); grid on;
    title('Cero de fase no minima (qf -> nivel)'); xlabel('carga [% de 150 t/h]'); ylabel('frecuencia del cero [rad/s]');
    sgtitle('Cambia el proceso con la carga? Poco en el rango estudiado');
    fprintf('Fig 6: cero de fase no minima entre %.4f y %.4f rad/s (45-115 %% de carga)\n', min(zc), max(zc));
    guardar(f, out, 'did6_cambia_con_carga');

    % ===== 7) RUIDO DEL SENSOR ======================================================
    N = round(Tsim/Ts);  sg = 2*[0.004; 0.004];
    rng(101);  e7 = e3;  e7.ruido = randn(N, 2).*repmat(sg', N, 1);
    cfgR = W.cfg;  cfgR.Rn = diag(sg.^2);  mpcR = design_mpc(W.L6, Ts, cfgR);
    R0 = lazo_mpc(P, W, e3, Ts, Tsim, true, W.mpc);
    Ra = lazo_mpc(P, W, e7, Ts, Tsim, true, W.mpc);
    Rb = lazo_mpc(P, W, e7, Ts, Tsim, true, mpcR);
    f = nueva('7 Ruido del sensor', [100 100 850 740]);
    subplot(3,1,1); plot(Ra.t, Ra.ym(:,1)*100, 'Color', [.75 .75 .75]); hold on;
    plot(Ra.t, Ra.y(:,1)*100, 'Color', azul, 'LineWidth', 1.8); grid on; ylabel('Nivel [cm]');
    legend('lo que MIDE el sensor (con ruido)', 'nivel verdadero', 'Location', 'northeast');
    title('Ruido de sensor de 8 mm y 8 kPa');
    subplot(3,1,2); plot(R0.t, R0.u(:,2), 'Color', gris, 'LineWidth', 1.8); hold on;
    plot(Ra.t, Ra.u(:,2), 'Color', rojo, 'LineWidth', 1.1); plot(Rb.t, Rb.u(:,2), 'Color', verde, 'LineWidth', 1.4);
    grid on; ylabel('Orden de calor Q [MW]'); legend('sin ruido', 'con ruido, filtro estandar', 'con ruido, filtro reajustado');
    subplot(3,1,3); plot(R0.t, R0.u(:,1), 'Color', gris, 'LineWidth', 1.8); hold on;
    plot(Ra.t, Ra.u(:,1), 'Color', rojo, 'LineWidth', 1.1); plot(Rb.t, Rb.u(:,1), 'Color', verde, 'LineWidth', 1.4);
    grid on; ylabel('Orden de agua qf [kg/s]'); xlabel('t [s]');
    guardar(f, out, 'did7_ruido');

    fprintf('\n=== LISTO. Figuras en pantalla y guardadas en: %s\n', out);
    try
        zip(fullfile(raiz, 'resultados_didactica.zip'), out);
        fprintf('=== Envia: %s\n', fullfile(raiz, 'resultados_didactica.zip'));
    catch ME
        fprintf('No se pudo crear el zip (%s). Comprime la carpeta a mano.\n', ME.message);
    end
end

% ---------------------------------------------------------------------------------
function f = nueva(nombre, pos)
    f = figure('Name', nombre, 'Position', pos, 'Color', 'w');
    try, theme(f, 'light'); catch, end
end

function guardar(f, out, nombre)
    drawnow;
    try
        exportgraphics(f, fullfile(out, [nombre '.png']), 'Resolution', 130);
    catch
        saveas(f, fullfile(out, [nombre '.png']));
    end
end

function texto(s, x, y, col)
    text(x, y, s, 'Units', 'normalized', 'Color', col, 'FontSize', 9);
end

function R = lazo_mpc(P, W, esc, Ts, T, ff, mpc)
%  Lazo cerrado con MPC lineal (igual que run_sim) y registro del estimador.
    [x0, u0] = boiler_equilibrium(P);  z = [x0; u0(2); u0(1)];  p0 = P.p0/1e6;
    N = round(T/Ts);  n = mpc.n;
    R.t = (0:N-1)'*Ts;  R.y = zeros(N,2);  R.ym = zeros(N,2);  R.r = zeros(N,2);  R.u = zeros(N,2);
    R.dy = zeros(N,2);  R.xa_prior = zeros(N, n+2);
    xa = zeros(n+2, 1);  uprev = [0; 0];
    for k = 1:N
        tk = R.t(k);  qs = esc.qs(tk);  rk = esc.r(tk);  y = plant_output(z, P);  ym = y;
        if isfield(esc, 'ruido'), ym = y + esc.ruido(k, :)'; end
        ydv = [ym(1); ym(2) - p0];  rdv = [rk(1); rk(2) - p0];  dqs = qs - u0(3);
        R.xa_prior(k, :) = xa';
        xc = xa + mpc.Lc*(ydv - mpc.Ca*xa);
        R.dy(k, :) = xc(n+1:end)';
        [u, xa] = mpc_move(mpc, xa, ydv, rdv, dqs*double(ff), uprev);
        u = min(max(u, uprev - W.lim.dumax), uprev + W.lim.dumax);
        u = min(max(u, W.lim.umin), W.lim.umax);
        R.y(k, :) = y';  R.ym(k, :) = ym';  R.r(k, :) = [rk(1), rk(2)];
        R.u(k, :) = [u0(1) + u(1), u0(2) + u(2)];
        uprev = u;
        z = plant_step(z, [u0(1) + u(1); u0(2) + u(2)], qs, Ts, P, 1.0);
    end
end

function [Ypred, Yfree] = prediccion_mpc(mpc, xa_prior, y, r, qs_dev, uprev)
%  Mismo calculo que mpc_move, pero devuelve la trayectoria predicha (P x 2).
    n = mpc.n;  Np = mpc.P;  M = mpc.M;
    xa = xa_prior + mpc.Lc*(y - mpc.Ca*xa_prior);  x = xa(1:n);  dy = xa(n+1:end);
    yfree = mpc.Phi*x + mpc.PsiBu*uprev + mpc.PsiBq*qs_dev + repmat(dy, Np, 1);
    f = 2*mpc.Theta'*mpc.Qbar*(yfree - repmat(r, Np, 1));
    b = [repmat(mpc.umax - uprev, M, 1); repmat(uprev - mpc.umin, M, 1); repmat(mpc.dumax, M, 1); repmat(mpc.dumax, M, 1)];
    dU = qp_hildreth(mpc.H, f, mpc.Ac, b, mpc.Hinv);
    Ypred = reshape(yfree + mpc.Theta*dU, 2, Np)';
    Yfree = reshape(yfree, 2, Np)';
end

function w = cero_g11(P, qs)
%  Cero de fase no minima (semiplano derecho) del canal qf -> nivel, en el equilibrio a qs.
    [xe, ue] = boiler_equilibrium(P, qs, P.p0);
    T4 = diag([1, 1e-6, 100, 1]);
    A  = jac(@(x) boiler_core(x, ue(1), ue(2)*1e6, qs, P), xe);
    B  = jac(@(u) boiler_core(xe, u, ue(2)*1e6, qs, P), ue(1));
    Cc = jac(@(x) nivel_de(x, ue(1), ue(2)*1e6, qs, P), xe);
    As = T4*A/T4;  Bs = T4*B;  Cs = Cc/T4;
    z = eig([As, Bs; -Cs, 0], blkdiag(eye(4), 0));
    z = z(isfinite(z) & abs(imag(z)) < 1e-9 & real(z) > 1e-3);
    if isempty(z), w = NaN; else, w = min(real(z)); end
end

function l = nivel_de(x, qf, Q, qs, P)
    [~, a] = boiler_core(x, qf, Q, qs, P);  l = a.l;
end

function J = jac(fun, z0)
    f0 = fun(z0);  J = zeros(numel(f0), numel(z0));
    for i = 1:numel(z0)
        d = 1e-6*max(abs(z0(i)), 1);
        zp = z0;  zp(i) = zp(i) + d;
        zm = z0;  zm(i) = zm(i) - d;
        J(:, i) = (fun(zp) - fun(zm))/(2*d);
    end
end

function estudio_pi2dof()
%ESTUDIO_PI2DOF  PI con ponderacion de consigna (2 grados de libertad) frente al MPC.
%   Hasta ahora el PI no tenia filtro de referencia ni ponderacion b, lo que exagera su
%   sobrepaso. Aqui el termino proporcional usa  b*r - y  (la integral sigue usando r - y):
%        v = Kc*(b.*r - y) + Ki*xi
%   Se prueban b = 1 (PI original), 0.7, 0.5, 0.25 y 0 en los escenarios de referencia
%   (1: nivel +0.05 m, 2: presion +0.10 MPa) y se compara con el MPC lineal.
%   Uso:   >> estudio_pi2dof        (guarda resultados/pi2dof.txt, figura y resultados_pi2dof.zip)
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    out  = fullfile(raiz, 'resultados');  if ~exist(out, 'dir'), mkdir(out); end
    diary(fullfile(out, 'pi2dof.txt'));
    Ts = 5; Tsim = 1500; t0 = 60; tolx = [0.02 0.05];
    W = preparar_diseno(Ts);  P = W.P;
    bs = [1 0.7 0.5 0.25 0];
    cm = W.lim; cm.tipo = 'mpc'; cm.mpc = W.mpc; cm.ff = true; cm.nxa = size(W.mpc.Aa, 1);
    fprintf('\n== PI con ponderacion de consigna b (Kc, Ki de design_pid) vs MPC lineal ==\n');
    fprintf('%-3s %-12s %-5s | %8s %8s | %8s %8s | %8s %8s | %9s\n', 'esc', 'Controlador', 'b', ...
        'IAE_l', 'IAE_p', 'os_l%', 'os_p%', 'tset_l', 'tset_p', 'J');
    RR = cell(2, numel(bs), 2);
    for e = 1:2
        [esc, ~] = definir_escenario(P, e, t0);
        for ip = 1:2
            if ip == 1, pid = W.pid_a; nom = 'PI desc.'; else, pid = W.pid_b; nom = 'PI+desac.'; end
            for ib = 1:numel(bs)
                R = lazo_pi(P, W, pid, bs(ib)*[1; 1], esc, Ts, Tsim);
                RR{e, ib, ip} = R;
                m = metricas(R, t0, tolx);
                fprintf('%-3d %-12s %-5.2f | %8.3f %8.3f | %8.1f %8.1f | %8.0f %8.0f | %9.0f\n', e, nom, bs(ib), ...
                    m.iae(1), m.iae(2), m.sobrepaso(1), m.sobrepaso(2), m.tset(1), m.tset(2), costoJ(R, t0));
            end
        end
        Rm = run_sim(P, cm, esc, Ts, Tsim);  m = metricas(Rm, t0, tolx);
        fprintf('%-3d %-12s %-5s | %8.3f %8.3f | %8.1f %8.1f | %8.0f %8.0f | %9.0f\n', e, 'MPC lineal', '-', ...
            m.iae(1), m.iae(2), m.sobrepaso(1), m.sobrepaso(2), m.tset(1), m.tset(2), costoJ(Rm, t0));
        RR{e, 1, 1}.mpc = Rm;
    end
    fprintf('\n(El caso b = 1 debe reproducir el PI original: esc 1 -> IAE_l 9.99 e IAE_p 1.813.)\n');

    % ---- figura: efecto de b y comparacion con el MPC -----------------------------------
    f = figure('Name', 'PI 2DOF vs MPC', 'Position', [100 100 1000 700], 'Color', 'w');
    try, theme(f, 'light'); catch, end
    col = {[0.85 0.33 0.10], [0.93 0.69 0.13], [0.49 0.18 0.56], [0.3 0.75 0.93], [0.64 0.08 0.18]};
    for e = 1:2
        subplot(2, 2, (e-1)*2 + 1); hold on; grid on;
        for ib = 1:numel(bs)
            R = RR{e, ib, 1};  plot(R.t, R.y(:, e)*(e == 1)*100 + R.y(:, e)*(e == 2), 'Color', col{ib}, 'LineWidth', 1.4);
        end
        Rm = RR{e, 1, 1}.mpc;  plot(Rm.t, Rm.y(:, e)*(e == 1)*100 + Rm.y(:, e)*(e == 2), 'g', 'LineWidth', 2);
        plot(Rm.t, Rm.r(:, e)*(e == 1)*100 + Rm.r(:, e)*(e == 2), 'k-.');
        if e == 1, ylabel('Nivel [cm]'); title('Escalon de nivel: PI con distintos b y MPC'); xlim([0 600]);
        else, ylabel('Presion [MPa]'); title('Escalon de presion'); xlim([0 400]); end
        xlabel('t [s]');
        if e == 1, legend('b=1', 'b=0.7', 'b=0.5', 'b=0.25', 'b=0', 'MPC', 'referencia', 'Location', 'southeast'); end
        subplot(2, 2, (e-1)*2 + 2); hold on; grid on;
        for ib = 1:numel(bs), R = RR{e, ib, 1}; plot(R.t, R.u(:, 2), 'Color', col{ib}, 'LineWidth', 1.2); end
        plot(Rm.t, Rm.u(:, 2), 'g', 'LineWidth', 2);
        ylabel('Calor Q [MW]'); xlabel('t [s]'); xlim([0 600]);
        if e == 1, title('Orden de calor'); end
    end
    drawnow;
    try, exportgraphics(f, fullfile(out, 'pi2dof_fig1.png'), 'Resolution', 130); catch, saveas(f, fullfile(out, 'pi2dof_fig1.png')); end
    save(fullfile(out, 'pi2dof.mat'), 'bs');
    diary off;
    try
        zip(fullfile(raiz, 'resultados_pi2dof.zip'), {fullfile(out, 'pi2dof.txt'), fullfile(out, 'pi2dof_fig1.png')});
        fprintf('=== LISTO. Envia: %s\n', fullfile(raiz, 'resultados_pi2dof.zip'));
    catch ME
        fprintf('No se pudo crear el zip (%s). Envia los archivos pi2dof.* de la carpeta resultados.\n', ME.message);
    end
end

function R = lazo_pi(P, W, pid, b, esc, Ts, T)
%  Lazo cerrado con PI 2DOF (misma logica que run_sim: limites y anti-windup condicional).
    [x0, u0] = boiler_equilibrium(P);  z = [x0; u0(2); u0(1)];  p0 = P.p0/1e6;
    N = round(T/Ts);  xi = [0; 0];  uprev = [0; 0];
    R.t = (0:N-1)'*Ts;  R.y = zeros(N,2);  R.r = zeros(N,2);  R.u = zeros(N,2);
    for k = 1:N
        tk = R.t(k);  qs = esc.qs(tk);  rk = esc.r(tk);  y = plant_output(z, P);
        ydv = [y(1); y(2) - p0];  rdv = [rk(1); rk(2) - p0];  dqs = qs - u0(3);
        e = rdv - ydv;
        v = pid.Kc*(b(:).*rdv - ydv) + pid.Ki*xi;
        u_sin = pid.D*v + pid.Fu*dqs;
        u = min(max(u_sin, uprev - W.lim.dumax), uprev + W.lim.dumax);
        u = min(max(u, W.lim.umin), W.lim.umax);
        if ~any(abs(u - u_sin) > 1e-9), xi = xi + Ts*e; end
        R.y(k, :) = y';  R.r(k, :) = [rk(1), rk(2)];  R.u(k, :) = [u0(1) + u(1), u0(2) + u(2)];
        uprev = u;
        z = plant_step(z, [u0(1) + u(1); u0(2) + u(2)], qs, Ts, P, 1.0);
    end
end

function J = costoJ(R, t0)
    idx = R.t >= t0;  E = R.r(idx, :) - R.y(idx, :);
    J = sum((E(:,1)/0.02).^2 + (E(:,2)/0.05).^2)*(R.t(2) - R.t(1));
end

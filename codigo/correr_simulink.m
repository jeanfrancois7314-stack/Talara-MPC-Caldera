function res = correr_simulink(esc_id, mdl)
%CORRER_SIMULINK  Prepara el workspace, simula el .slx con los 3 controladores
%                 y compara con la simulacion por codigo (run_sim.m).
%
%   >> res = correr_simulink(esc_id)       esc_id = 1..4 (como main_talara):
%        1 = escalon de nivel +0.05 m      2 = escalon de presion +0.10 MPa
%        3 = carga +10 %                   4 = caida de carga -30 %
%
%   Crea 'talara_sim.slx' si no existe (build_simulink_talara). Para ver el
%   diagrama:  >> open_system('talara_sim')   Para cambiar de controlador a
%   mano:      >> ctrl_sel = 3;  sim('talara_sim')     (1 = PID, 2 = PID+D, 3 = MPC)
%
%   Requiere Simulink. La comparacion debe dar diferencias de ~1e-3 o menos.

    if nargin < 1 || isempty(esc_id), esc_id = 2;          end
    if nargin < 2 || isempty(mdl),    mdl    = 'talara_sim'; end
    addpath(fileparts(mfilename('fullpath')));

    Ts = 5;  T_sim = 1500;  t_step = 60;  tolx = [0.02, 0.05];
    nombres = {'PID descentralizado', 'PID + desacoplador', 'MPC'};

    fprintf('Disenando controladores (Ts = %g s)...\n', Ts);
    W = preparar_diseno(Ts);
    P = W.P;  x0 = W.x0;  u0 = W.u0;

    % ---- escenario ---------------------------------------------------------
    rl_step = 0;  rp_step = 0;  qs_step = 0;
    switch esc_id
        case 1, rl_step = 0.05;  txt = 'Escalon de nivel +0.05 m';
        case 2, rp_step = 0.10;  txt = 'Escalon de presion +0.10 MPa';
        case 3, qs_step = 0.10;  txt = 'Carga +10 %';
        case 4, qs_step = -0.30; txt = 'Caida de carga -30 %';
        otherwise, error('esc_id debe ser 1, 2, 3 o 4');
    end

    % ---- variables que leen los bloques (workspace base) ---------------------
    v = struct('P', P, 'x0', x0, 'u0', u0, 'Ts', Ts, 'T_sim', T_sim, 't_step', t_step, ...
        'rl_step', rl_step, 'rp_step', rp_step, 'qs_step', qs_step, ...
        'Kc_a', W.pid_a.Kc, 'Ki_a', W.pid_a.Ki, 'D_a', W.pid_a.D, 'Fu_a', W.pid_a.Fu, ...
        'Kc_b', W.pid_b.Kc, 'Ki_b', W.pid_b.Ki, 'D_b', W.pid_b.D, 'Fu_b', W.pid_b.Fu, ...
        'lim_obj', W.lim, 'mpc_obj', W.mpc, 'mpc_ff', true);
    f = fieldnames(v);
    for i = 1:numel(f), assignin('base', f{i}, v.(f{i})); end
    evalin('base', 'clear functions');            % reinicia los persistent de *_blk

    if ~exist([mdl '.slx'], 'file') && ~exist([mdl '.mdl'], 'file')
        build_simulink_talara(mdl, size(W.mpc.Aa, 1));
    end
    load_system(mdl);

    % ---- referencia: simulacion por codigo ---------------------------------
    lim = W.lim;
    c1 = lim; c1.tipo = 'pid'; c1.pid = W.pid_a; c1.ff = true; c1.nxa = 1;
    c2 = lim; c2.tipo = 'pid'; c2.pid = W.pid_b; c2.ff = true; c2.nxa = 1;
    c3 = lim; c3.tipo = 'mpc'; c3.mpc = W.mpc;   c3.ff = true; c3.nxa = size(W.mpc.Aa, 1);
    ctrls = {c1, c2, c3};
    esc.r  = @(t) [rl_step*(t >= t_step); P.p0/1e6 + rp_step*(t >= t_step)];
    esc.qs = @(t) P.qs0*(1 + qs_step*(t >= t_step));

    fprintf('\n== %s ==\n', txt);
    fprintf('%-22s | %8s %8s %8s %8s | %10s\n', 'Controlador', 'IAE_l', 'IAE_p', 'os_l%', 'os_p%', 'max|dy| vs codigo');
    res = struct('t', {}, 'y', {}, 'u', {}, 'r', {}, 'nombre', {});
    for c = 1:3
        assignin('base', 'ctrl_sel', c);
        out = sim(mdl, 'StopTime', num2str(T_sim));
        try
            y = out.get('y_log');  u = out.get('u_log');  r = out.get('r_log');
        catch
            y = evalin('base', 'y_log');  u = evalin('base', 'u_log');  r = evalin('base', 'r_log');
        end
        N = round(T_sim/Ts);                               % 300 muestras (t = 0 ... T-Ts)
        R.t = (0:N-1)'*Ts;  R.y = y(1:N, :);  R.r = r(1:N, :);  R.u = u(1:N, :);
        M  = metricas(R, t_step, tolx);
        Rc = run_sim(P, ctrls{c}, esc, Ts, T_sim);
        d  = max(max(abs(R.y - Rc.y)));
        fprintf('%-22s | %8.3f %8.3f %8.1f %8.1f | %10.2e\n', nombres{c}, ...
            M.iae(1), M.iae(2), M.sobrepaso(1), M.sobrepaso(2), d);
        res(c).t = R.t;  res(c).y = R.y;  res(c).u = R.u;  res(c).r = R.r;  res(c).nombre = nombres{c};
    end

    % ---- graficas ------------------------------------------------------------
    col = {[0.85 0.33 0.10], [0.00 0.45 0.74], [0.20 0.60 0.20]};
    figure('Name', ['Simulink: ' txt]);
    ax1 = subplot(3,1,1); hold on; grid on; ylabel('Nivel (desv.) [cm]'); title(['Simulink - ' txt]);
    ax2 = subplot(3,1,2); hold on; grid on; ylabel('Presion [MPa]');
    ax3 = subplot(3,1,3); hold on; grid on; ylabel('Calor Q (desv.) [MW]'); xlabel('Tiempo [s]');
    for c = 1:3
        plot(ax1, res(c).t, res(c).y(:,1)*100, 'Color', col{c}, 'LineWidth', 1.4);
        plot(ax2, res(c).t, res(c).y(:,2),     'Color', col{c}, 'LineWidth', 1.4);
        plot(ax3, res(c).t, res(c).u(:,2),     'Color', col{c}, 'LineWidth', 1.4);
    end
    plot(ax1, res(1).t, res(1).r(:,1)*100, 'k--');
    plot(ax2, res(1).t, res(1).r(:,2),     'k--');
    legend(ax1, [nombres, {'referencia'}], 'Location', 'best');
end

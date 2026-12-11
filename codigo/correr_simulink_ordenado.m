function res = correr_simulink_ordenado(modo)
%CORRER_SIMULINK_ORDENADO  Construye y corre el Simulink ORDENADO (5 controladores).  *** SIN PROBAR ***
%
%   >> res = correr_simulink_ordenado            % todo: parte 1 (esc. 2 y 3) + parte 2 (adaptativo) + figuras
%   >> res = correr_simulink_ordenado('rapido')  % solo parte 1, escenario 3 (carga +10 %)
%
%   PARTE 1  Controladores 1 a 4 en el .slx contra la simulacion por codigo (run_sim.m).
%            Se imprime la maxima diferencia |y_slx - y_codigo|. Referencia del modelo ya
%            verificado (solo PI, PI+D, MPC lineal): ~1e-15 (esc. 1-2) y ~1e-3 (esc. 3).
%   PARTE 2  Controlador 5 (NMPC adaptativo) en el programa del estudio adaptativo:
%            nivel +0.05 m en t=60, calor -15 % en t=300, carga +10 % en t=500, presion +0.1 MPa en t=1000.
%            Se imprime el indice J y se compara con el log de MATLAB (resultados/adaptativo.txt: 3844 adaptativo).
%   Deja en resultados_simulink_ordenado/: un PNG por subsistema, las figuras y el texto de la consola.
%   Requiere Simulink y los archivos de la carpeta talara_matlab (misma carpeta que este archivo).
    if nargin < 1 || isempty(modo), modo = 'todo'; end
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);  cd(raiz);
    out = fullfile(raiz, 'resultados_simulink_ordenado');  if ~exist(out, 'dir'), mkdir(out); end
    diary(fullfile(out, 'consola.txt'));  cleanupObj = onCleanup(@() diary('off'));  %#ok<NASGU>
    warning('off', 'all');
    mdl = 'talara_sim_ord';  Ts = 5;  T_sim = 1500;  tolx = [0.02, 0.05];
    nombres = {'PI descentralizado', 'PI + desacoplador', 'MPC lineal', 'NMPC', 'NMPC adaptativo'};

    fprintf('Preparando variables y modelo (la primera vez disena los controladores)...\n');
    evalin('base', 'clear functions');
    build_simulink_ordenado(mdl);
    inicializar_talara;  inicializar_avanzado;
    W = preparar_diseno(Ts);  P = W.P;  lim = W.lim;  p0 = P.p0/1e6;
    nmo = evalin('base', 'nmpc_obj');

    % controladores por codigo (misma construccion que main_talara.m y estudio_nmpc.m)
    c1 = lim; c1.tipo = 'pid';  c1.pid = W.pid_a; c1.ff = true; c1.nxa = 1;
    c2 = lim; c2.tipo = 'pid';  c2.pid = W.pid_b; c2.ff = true; c2.nxa = 1;
    c3 = lim; c3.tipo = 'mpc';  c3.mpc = W.mpc;   c3.ff = true; c3.nxa = size(W.mpc.Aa, 1);
    c4 = lim; c4.tipo = 'nmpc'; c4.nm = nmo; c4.xa0 = nmo.xa0; c4.ff = true; c4.nxa = 8;
    ctrls = {c1, c2, c3, c4};

    % ---------------------------------------------------------------- PARTE 1
    if strcmp(modo, 'rapido'), escs = 3; else, escs = [2 3]; end
    res = struct();
    for e = escs
        switch e
            case 2, v = esc_vars(0, 0.10, 0, 1, 60);  txt = 'Escalon de presion +0.10 MPa';
            case 3, v = esc_vars(0, 0, 0.10, 1, 60);  txt = 'Carga +10 %';
        end
        poner(v);
        esc.r  = @(t) [v.rl_step*(t >= 60); p0 + v.rp_step*(t >= 60)];
        esc.qs = @(t) P.qs0*(1 + v.qs_step*(t >= 60));
        fprintf('\n== PARTE 1: %s ==\n', txt);
        fprintf('%-22s | %8s %8s %8s %8s | %12s\n', 'Controlador', 'IAE_l', 'IAE_p', 'os_l%', 'os_p%', 'max|dy| vs codigo');
        for c = 1:4
            assignin('base', 'ctrl_sel', c);
            R = simular(mdl, T_sim, Ts);
            M = metricas(R, 60, tolx);
            Rc = run_sim(P, ctrls{c}, esc, Ts, T_sim);
            d = max(max(abs(R.y - Rc.y)));
            aviso = '';  if d > 1e-2, aviso = '  <-- REVISAR'; end
            fprintf('%-22s | %8.3f %8.3f %8.1f %8.1f | %12.2e%s\n', nombres{c}, M.iae(1), M.iae(2), ...
                M.sobrepaso(1), M.sobrepaso(2), d, aviso);
            res.(sprintf('esc%d_c%d', e, c)) = R;
        end
    end

    % ---------------------------------------------------------------- PARTE 2
    if ~strcmp(modo, 'rapido')
        v = struct('rl_step', 0.05, 'rp_step', 0.10, 'qs_step', 0.10, 'eta_final', 0.85, ...
            't_rl', 60, 't_rp', 1000, 't_qs', 500, 't_eta', 300);
        poner(v);  assignin('base', 'ctrl_sel', 5);
        fprintf('\n== PARTE 2: NMPC adaptativo, calor -15 %% en t = 300 s ==\n');
        t0 = tic;  [R, eh] = simular(mdl, T_sim, Ts);  seg = toc(t0);
        ven = [60 300; 300 500; 500 1000; 1000 1500];  w = zeros(1, 4);
        for i = 1:4
            idx = R.t >= ven(i, 1) & R.t < ven(i, 2);  E = R.r(idx, :) - R.y(idx, :);
            w(i) = sum((E(:, 1)/0.02).^2 + (E(:, 2)/0.05).^2)*Ts;
        end
        fprintf('J total = %.0f   por ventanas (nivel, calor baja, carga, presion): %.0f %.0f %.0f %.0f\n', sum(w), w);
        fprintf('Referencia (log de MATLAB, adaptativo.txt, caso A): J = 3844  ->  430  2841  443  130\n');
        fprintf('eta estimado al final = %.3f (real 0.85)   tiempo de simulacion = %.1f s\n', eh(end), seg);
        res.adapt = R;  res.eta_est = eh;
        figure('Name', 'Simulink ordenado: adaptativo');
        subplot(3, 1, 1);  plot(R.t, R.y(:, 1)*100, R.t, R.r(:, 1)*100, 'k--');  grid on;  ylabel('Nivel [cm]');
        subplot(3, 1, 2);  plot(R.t, R.y(:, 2), R.t, R.r(:, 2), 'k--');  grid on;  ylabel('Presion [MPa]');
        subplot(3, 1, 3);  plot(R.t, eh(1:numel(R.t)));  hold on;  plot(R.t, 1 - 0.15*(R.t >= 300), 'k--');
        grid on;  ylabel('eta estimado');  xlabel('Tiempo [s]');  legend('estimado', 'real', 'Location', 'best');
        try, saveas(gcf, fullfile(out, 'adaptativo_simulink.png')); catch, end
    end

    % ------------------------------------------------- una imagen por subsistema
    load_system(mdl);
    sub = {'', 'Escenario', 'Controlador', 'Planta', 'Visualizacion', 'Controlador/Preproceso', ...
        'Controlador/PI_descentralizado', 'Controlador/MPC_lineal', 'Controlador/NMPC_adaptativo', ...
        'Planta/Actuadores', 'Planta/Caldera_no_lineal'};
    for i = 1:numel(sub)
        if isempty(sub{i}), s = mdl; nom = 'modelo'; else, s = [mdl '/' sub{i}]; nom = strrep(sub{i}, '/', '_'); end
        try
            print(['-s' s], '-dpng', '-r150', fullfile(out, ['bloques_' nom '.png']));
        catch err
            fprintf('(no se pudo exportar %s: %s)\n', s, err.message);
        end
    end
    fprintf('\nListo. Resultados en %s\n', out);
end

function v = esc_vars(rl, rp, qs, eta, t)
    v = struct('rl_step', rl, 'rp_step', rp, 'qs_step', qs, 'eta_final', eta, ...
        't_rl', t, 't_rp', t, 't_qs', t, 't_eta', t);
end

function poner(v)
    f = fieldnames(v);
    for i = 1:numel(f), assignin('base', f{i}, v.(f{i})); end
    evalin('base', 'clear functions');
end

function [R, eh] = simular(mdl, T_sim, Ts)
    out = sim(mdl, 'StopTime', num2str(T_sim));
    y = out.get('y_log');  u = out.get('u_log');  r = out.get('r_log');
    try, eh = out.get('etaest_log'); catch, eh = []; end
    N = round(T_sim/Ts);
    R.t = (0:N-1)'*Ts;  R.y = y(1:N, :);  R.r = r(1:N, :);  R.u = u(1:N, :);
    if ~isempty(eh), eh = eh(1:N, 1); end
end

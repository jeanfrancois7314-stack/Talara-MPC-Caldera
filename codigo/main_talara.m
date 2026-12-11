%% MAIN_TALARA  Modelo no lineal de caldera de domo tipo Refineria Talara
%  + PID descentralizado, PID con desacoplador y MPC multivariable.
%
%  Modelo: Astrom & Bell, "Drum-boiler dynamics", Automatica 36 (2000),
%          modelo de 4 estados [V_wt, p, alpha_r, V_sd] (Ec. 24-26).
%  Parametros: ESCALADOS de la planta P16-G16 a 150 t/h  (ver talara_params.m)
%
%  Ejecutar:  >> main_talara
%  Requiere solo MATLAB base (sin toolboxes). Tambien corre en GNU Octave.
clear; clc; close all;
addpath(fileparts(mfilename('fullpath')));

%% 1. Parametros y punto de operacion ------------------------------------
P   = talara_params();
S0  = steam_props(P.p0);
hcf = (S0.h_s - P.hf)/1e6;                 % MW por kg/s de vapor
[x0, u0] = boiler_equilibrium(P);
fprintf('\n== Caldera tipo Talara (escalada a %.0f t/h, %.1f MPa) ==\n', ...
        P.qs0*3.6, P.p0/1e6);
fprintf('Equilibrio: V_wt=%.2f m3  alpha_r=%.4f  V_sd=%.3f m3\n', x0(1), x0(3), x0(4));
fprintf('            qf=%.2f kg/s   Q=%.2f MW   qs=%.2f kg/s\n', u0(1), u0(2), u0(3));

%% 2. Linealizacion, polos y RGA ------------------------------------------
L4 = boiler_linearize(P, [], [], false);   % 4 estados (solo proceso)
L6 = boiler_linearize(P, [], [], true);    % 6 estados (con actuadores)
fprintf('\nPolos del proceso (4 estados) [1/s]:\n'); disp(L4.pol.');
fprintf('  -> un integrador puro (nivel), un polo casi-integrador (presion) apenas\n');
fprintf('     inestable (+%.1e 1/s, tau = %.0f s) y dos estables (-1/Td, circulacion).\n', ...
        max(real(L4.pol)), 1/max(real(L4.pol)));
fprintf('     El paper habla de doble polo en el origen; aqui el 2do se desplaza un\n');
fprintf('     poco porque h_s depende de p con qs fijo (efecto despreciable a Ts=5 s).\n');

R = analyze_rga(L4);
fprintf('\nRGA de la ganancia de velocidad K = lim s*G(s):\n'); disp(R.Lambda_K);
fprintf('lambda_11(jw): ');
for w = [0.001 0.01 0.03 0.1 0.3]
    [~, i] = min(abs(R.w - w));
    fprintf('w=%.3g: %.2f%+.2fi  ', R.w(i), real(R.lam11(i)), imag(R.lam11(i)));
end
fprintf('\n  -> par (qf->nivel, Q->presion) correcto; acoplamiento moderado.\n');

%% 3. Disenio de los controladores ----------------------------------------
Ts = 5;                                    % periodo de muestreo [s]
dq = 0.10*P.qs0;                           % escalon de carga de diseno

D_dec = design_decoupler(L4, 0.03);
fprintf('\nDesacoplador D = [1 %.3f; %.3f 1]\n', D_dec(1,2), D_dec(2,1));

fprintf('Sintonizando PI (descentralizado)...\n');
pid_a = design_pid(L6, Ts, eye(2), true, hcf, dq);
fprintf('Sintonizando PI (con desacoplador)...\n');
pid_b = design_pid(L6, Ts, D_dec,  true, hcf, dq);
fprintf('  PID desc.: Kc=[%.1f kg/s/m, %.1f MW/MPa]  Ti=[%.0f, %.0f] s  Ms=%.2f\n', ...
        pid_a.Kc(1,1), pid_a.Kc(2,2), pid_a.Ti, pid_a.Ms);
fprintf('  PID +D   : Kc=[%.1f kg/s/m, %.1f MW/MPa]  Ti=[%.0f, %.0f] s  Ms=%.2f\n', ...
        pid_b.Kc(1,1), pid_b.Kc(2,2), pid_b.Ti, pid_b.Ms);

% MPC
cfg.P = 40;  cfg.M = 8;                    % horizontes de prediccion / control
cfg.tol_l = 0.02;  cfg.tol_p = 0.05;       % escala de error [m, MPa]
cfg.du_ref = [2; 3];  cfg.lambda = 1;      % penalizacion de incrementos
cfg.umin  = [-0.5*P.qs0; -0.5*u0(2)];  cfg.umax = [0.5*P.qs0; 0.5*u0(2)];
cfg.dumax = [0.05*P.qs0; 0.02*u0(2)]*Ts/5; % velocidad max. por muestra
cfg.Qx = 1e-6*eye(6);  cfg.Qd = 1e-4*eye(2);  cfg.Rn = 1e-6*eye(2);
mpc = design_mpc(L6, Ts, cfg);
fprintf('  MPC: P=%d, M=%d, Ts=%d s, restricciones de rango y velocidad\n', cfg.P, cfg.M, Ts);

lim = struct('umin', cfg.umin, 'umax', cfg.umax, 'dumax', cfg.dumax);
c1 = lim;  c1.tipo = 'pid';  c1.pid = pid_a;  c1.ff = true;  c1.nxa = 1;
c2 = lim;  c2.tipo = 'pid';  c2.pid = pid_b;  c2.ff = true;  c2.nxa = 1;
c3 = lim;  c3.tipo = 'mpc';  c3.mpc = mpc;    c3.ff = true;  c3.nxa = size(mpc.Aa,1);
ctrls  = {c1, c2, c3};
nombre = {'PID descentralizado', 'PID + desacoplador', 'MPC'};

%% 4. Escenarios en la planta NO LINEAL ------------------------------------
T = 1500;  t0 = 60;
esc(1).nombre = 'Escalon de referencia de nivel +0.05 m';
esc(1).r  = @(t) [0.05*(t>=t0); P.p0/1e6];      esc(1).qs = @(t) P.qs0;
esc(2).nombre = 'Escalon de referencia de presion +0.10 MPa';
esc(2).r  = @(t) [0; P.p0/1e6 + 0.10*(t>=t0)];  esc(2).qs = @(t) P.qs0;
esc(3).nombre = 'Escalon de carga +10 % de vapor';
esc(3).r  = @(t) [0; P.p0/1e6];                 esc(3).qs = @(t) P.qs0*(1 + 0.10*(t>=t0));
esc(4).nombre = 'Caida de carga -30 % (fuerte no linealidad)';
esc(4).r  = @(t) [0; P.p0/1e6];                 esc(4).qs = @(t) P.qs0*(1 - 0.30*(t>=t0));

tolx = [0.02, 0.05];
res = cell(numel(esc), numel(ctrls));
met = cell(numel(esc), numel(ctrls));
for s = 1:numel(esc)
    for c = 1:numel(ctrls)
        res{s,c} = run_sim(P, ctrls{c}, esc(s), Ts, T);
        met{s,c} = metricas(res{s,c}, t0, tolx);
    end
end

%% 5. Tabla de resultados --------------------------------------------------
fprintf('\n================ RESULTADOS (planta no lineal) ================\n');
for s = 1:numel(esc)
    fprintf('\n-- %s --\n', esc(s).nombre);
    fprintf('%-22s | %8s %8s %9s %9s | %8s %8s %9s %9s\n', 'Controlador', ...
        'IAE_l','emax_l','tset_l','os_l%','IAE_p','emax_p','tset_p','os_p%');
    for c = 1:numel(ctrls)
        m = met{s,c};
        fprintf('%-22s | %8.2f %8.4f %9.0f %9.1f | %8.3f %8.4f %9.0f %9.1f\n', nombre{c}, ...
            m.iae(1), m.emax(1), m.tset(1), m.sobrepaso(1), ...
            m.iae(2), m.emax(2), m.tset(2), m.sobrepaso(2));
    end
end
fprintf('\n(l = nivel [m], p = presion [MPa]; IAE en m*s y MPa*s; tset en s con banda\n');
fprintf(' +-%.2f m y +-%.2f MPa; os = sobrepaso respecto al escalon de referencia)\n', tolx);

%% 6. Graficas -----------------------------------------------------------------
col = {[0.85 0.33 0.10], [0.00 0.45 0.74], [0.20 0.60 0.20]};
for s = 1:numel(esc)
    figure('Name', esc(s).nombre, 'Position', [100 100 900 700]);
    ax(1) = subplot(3,1,1); hold on; grid on;
    ax(2) = subplot(3,1,2); hold on; grid on;
    ax(3) = subplot(3,1,3); hold on; grid on;
    for c = 1:numel(ctrls)
        r = res{s,c};
        axes(ax(1)); plot(r.t, r.y(:,1)*100, 'Color', col{c}, 'LineWidth', 1.4);
        axes(ax(2)); plot(r.t, r.y(:,2),     'Color', col{c}, 'LineWidth', 1.4);
        axes(ax(3)); plot(r.t, r.u(:,2),     'Color', col{c}, 'LineWidth', 1.4);
    end
    r = res{s,1};
    axes(ax(1)); plot(r.t, r.r(:,1)*100, 'k--'); ylabel('Nivel (desv.) [cm]');
    title(esc(s).nombre); legend([nombre, {'referencia'}], 'Location', 'best');
    axes(ax(2)); plot(r.t, r.r(:,2), 'k--'); ylabel('Presion [MPa]');
    axes(ax(3)); ylabel('Calor Q [MW]'); xlabel('Tiempo [s]');
    try
        print(gcf, '-dpng', '-r110', sprintf('fig_escenario%d.png', s));
    catch
    end
end

save('resultados_talara.mat', 'P', 'res', 'met', 'esc', 'nombre', 'pid_a', 'pid_b', 'D_dec');
fprintf('\nResultados guardados en resultados_talara.mat\n');

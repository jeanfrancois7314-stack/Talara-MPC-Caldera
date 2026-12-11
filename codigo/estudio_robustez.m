function T = estudio_robustez(esc_id)
%ESTUDIO_ROBUSTEZ  Error de parametros: la PLANTA se perturba +-20 % (+-50 % en
%   actuadores) y los controladores se mantienen disenados con el modelo NOMINAL.
%   >> T = estudio_robustez(3)
%   Parametros: mt, Ad, Td, k, beta, tauQ, tauF.  (cada uno por separado)
    if nargin < 1, esc_id = 3; end
    addpath(fileparts(mfilename('fullpath')));
    Ts = 5; Tsim = 1500; t0 = 60; tolx = [0.02 0.05];
    W = preparar_diseno(Ts);  P0 = W.P;
    [esc, txt] = definir_escenario(P0, esc_id, t0);
    c1 = W.lim; c1.tipo = 'pid'; c1.pid = W.pid_a; c1.ff = true; c1.nxa = 1;
    c2 = W.lim; c2.tipo = 'pid'; c2.pid = W.pid_b; c2.ff = true; c2.nxa = 1;
    c3 = W.lim; c3.tipo = 'mpc'; c3.mpc = W.mpc;   c3.ff = true; c3.nxa = size(W.mpc.Aa, 1);
    cs = {c1, c2, c3};  nom = {'PID desc.', 'PID+desac.', 'MPC'};
    casos = {'mt', 0.8; 'mt', 1.2; 'Ad', 0.8; 'Ad', 1.2; 'Td', 0.8; 'Td', 1.2; ...
             'k', 0.8; 'k', 1.2; 'beta', 0.8; 'beta', 1.2; ...
             'tauQ', 0.5; 'tauQ', 1.5; 'tauF', 0.5; 'tauF', 1.5};
    fprintf('\n== Robustez ante error de parametros: %s ==\n', txt);
    fprintf('%-8s %5s | IAE_l (PID, PID+D, MPC)     | IAE_p (PID, PID+D, MPC)\n', 'param', 'x');
    T = nan(size(casos, 1) + 1, 8);
    for i = 0:size(casos, 1)
        Pp = P0;  etq = 'nominal';  fa = 1;
        if i > 0
            etq = casos{i, 1};  fa = casos{i, 2};
            Pp.(etq) = P0.(etq)*fa;
            Pp.md = Pp.mt - Pp.mr;            % consistencia del metal del domo
        end
        iael = nan(1, 3);  iaep = nan(1, 3);
        for k = 1:3
            try
                R = run_sim(Pp, cs{k}, esc, Ts, Tsim);
                m = metricas(R, t0, tolx);
                iael(k) = m.iae(1);  iaep(k) = m.iae(2);
            catch ME
                fprintf('  (%s x%.2f, %s fallo: %s)\n', etq, fa, nom{k}, ME.message);
            end
        end
        fprintf('%-8s %5.2f | %7.2f %7.2f %7.2f   | %7.2f %7.2f %7.2f\n', etq, fa, iael, iaep);
        T(i+1, :) = [i fa iael iaep]; %#ok<NASGU>
    end
    save(sprintf('estudio_robustez_esc%d.mat', esc_id), 'T');
end

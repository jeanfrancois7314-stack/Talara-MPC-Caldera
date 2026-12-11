function estudio_nmpc()
%ESTUDIO_NMPC  MPC no lineal frente a MPC lineal y PI, sobre la planta no lineal.
%   Controladores: PI, PI+desac., MPC lineal, NMPC-A (respuesta libre no lineal,
%   sensibilidad nominal) y NMPC-B (linealizacion sucesiva + EKF local).
%   Escenarios 1..6 (5: presion +0.5 MPa, 6: caida de carga -40 %).
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    Ts = 5; Tsim = 1500; t0 = 60; tolx = [0.02 0.05];
    W = preparar_diseno(Ts);  P = W.P;
    nmA = design_nmpc(W, false);   nmB = design_nmpc(W, true);
    c1 = W.lim; c1.tipo = 'pid'; c1.pid = W.pid_a; c1.ff = true; c1.nxa = 1;
    c2 = W.lim; c2.tipo = 'pid'; c2.pid = W.pid_b; c2.ff = true; c2.nxa = 1;
    c3 = W.lim; c3.tipo = 'mpc'; c3.mpc = W.mpc;   c3.ff = true; c3.nxa = size(W.mpc.Aa, 1);
    c4 = W.lim; c4.tipo = 'nmpc'; c4.nm = nmA; c4.xa0 = nmA.xa0; c4.ff = true; c4.nxa = 8;
    c5 = W.lim; c5.tipo = 'nmpc'; c5.nm = nmB; c5.xa0 = nmB.xa0; c5.ff = true; c5.nxa = 8;
    cs = {c1, c2, c3, c4, c5};
    nom = {'PI desc.', 'PI+desac.', 'MPC lineal', 'NMPC-A', 'NMPC-B (SL)'};
    esc_ids = 1:6;
    fprintf('\n== MPC no lineal vs lineal (planta no lineal) ==\n');
    fprintf('%-3s %-12s | %8s %8s %8s %8s | %8s %8s %8s | %8s\n', 'esc', 'Controlador', ...
        'IAE_l', 'IAE_p', 'ISE_l', 'ISE_p', 'os_l%', 'tset_l', 'tset_p', 'ms/ciclo');
    fprintf('   (J = suma ponderada (e_l/0.02)^2+(e_p/0.05)^2 *Ts; se imprime al final de cada linea)\n');
    RR = cell(numel(esc_ids), numel(cs));
    for ie = 1:numel(esc_ids)
        [esc, ~] = definir_escenario(P, esc_ids(ie), t0);
        for k = 1:numel(cs)
            try
                R = run_sim(P, cs{k}, esc, Ts, Tsim);
                RR{ie, k} = R;
                m = metricas(R, t0, tolx);
                fprintf('%-3d %-12s | %8.3f %8.3f %8.4f %8.4f | %8.1f %8.0f %8.0f | %8.1f   J=%.0f\n', ...
                    esc_ids(ie), nom{k}, m.iae(1), m.iae(2), m.ise(1), m.ise(2), ...
                    m.sobrepaso(1), m.tset(1), m.tset(2), 1e3*mean(R.tc), costoJ(R, t0));
            catch ME
                fprintf('%-3d %-12s | FALLO: %s\n', esc_ids(ie), nom{k}, ME.message);
            end
        end
    end
    save('estudio_nmpc.mat', 'RR', 'nom', 'esc_ids');
    % ---- limites de velocidad x5: separa el efecto del actuador del de la no linealidad ----
    fprintf('\n== Limites de velocidad x5 (MPC lineal, NMPC-A, NMPC-B) ==\n');
    cR = {c3, c4, c5};  nR = {'MPC lineal', 'NMPC-A', 'NMPC-B (SL)'};
    for k = 1:3
        cR{k}.dumax = 5*cR{k}.dumax;
        if isfield(cR{k}, 'mpc'), cR{k}.mpc.dumax = 5*cR{k}.mpc.dumax; end
        if isfield(cR{k}, 'nm'),  cR{k}.nm.mpc.dumax = 5*cR{k}.nm.mpc.dumax; end
    end
    for e = [4 6]
        [esc, ~] = definir_escenario(P, e, t0);
        for k = 1:3
            R = run_sim(P, cR{k}, esc, Ts, Tsim);
            m = metricas(R, t0, tolx);
            fprintf('esc %d %-12s | IAE_l=%8.3f IAE_p=%8.3f  tset=(%4.0f,%4.0f)  J=%.0f\n', ...
                e, nR{k}, m.iae(1), m.iae(2), m.tset(1), m.tset(2), costoJ(R, t0));
        end
    end
    % ---- figuras: escenarios 4 y 6 (no linealidad fuerte) ----------------------------
    col = {[0.85 0.33 0.10], [0 0.45 0.74], [0.47 0.67 0.19], [0.49 0.18 0.56], [0 0 0]};
    for ie = [4 6]
        if isempty(RR{ie, 1}), continue; end
        figure('Name', sprintf('NMPC escenario %d', esc_ids(ie)), 'Position', [100 100 900 700]);
        for v = 1:3
            subplot(3, 1, v); hold on; grid on;
            for k = 1:numel(cs)
                if isempty(RR{ie, k}), continue; end
                R = RR{ie, k};
                if v == 1, yy = R.y(:, 1)*100; yl = 'Nivel (desv.) [cm]';
                elseif v == 2, yy = R.y(:, 2); yl = 'Presion [MPa]';
                else, yy = R.u(:, 2); yl = 'Calor Q [MW]'; end
                plot(R.t, yy, 'Color', col{k}, 'LineWidth', 1.3);
            end
            ylabel(yl);
            if v == 1, title(sprintf('Escenario %d', esc_ids(ie))); legend(nom, 'Location', 'best'); end
            if v == 3, xlabel('t [s]'); end
        end
    end
end

function J = costoJ(R, t0)
    idx = R.t >= t0;  E = R.r(idx, :) - R.y(idx, :);
    J = sum((E(:,1)/0.02).^2 + (E(:,2)/0.05).^2)*(R.t(2) - R.t(1));
end

function estudio_mpc_plc()
%ESTUDIO_MPC_PLC  Compara MPC con QP (referencia) contra el MPC explicito (ley fija),
%   en double y en single (equivale a REAL de 32 bits del PLC). Exporta matrices y
%   algoritmo a resultados/mpc_plc.
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    outd = fullfile(raiz, 'resultados', 'mpc_plc');
    Ts = 5; Tsim = 1500; t0 = 60; tolx = [0.02 0.05];
    W = preparar_diseno(Ts);  P = W.P;
    exd = mpc_explicito(W.mpc, W.lim, 'double');
    exs = mpc_explicito(W.mpc, W.lim, 'single');
    c0 = W.lim; c0.tipo = 'mpc';     c0.mpc = W.mpc; c0.ff = true; c0.nxa = size(W.mpc.Aa, 1);
    c1 = W.lim; c1.tipo = 'mpc_exp'; c1.ex = exd;    c1.ff = true; c1.nxa = exd.n + 2;
    c2 = W.lim; c2.tipo = 'mpc_exp'; c2.ex = exs;    c2.ff = true; c2.nxa = exs.n + 2;
    cs = {c0, c1, c2};
    nom = {'MPC con QP (ref.)', 'Explicito double', 'Explicito single'};
    fprintf('\n== MPC explicito vs MPC con QP (planta no lineal) ==\n');
    fprintf('%-4s %-18s | %8s %8s %8s %8s %8s | %12s %12s\n', 'esc', 'Controlador', ...
        'IAE_l', 'IAE_p', 'ISE_l', 'os_l%', 'tset_l', 'max|dy|[m,MPa]', 'max|du|[kg/s,MW]');
    RR = cell(4, 3);
    for e = 1:4
        [esc, ~] = definir_escenario(P, e, t0);
        for k = 1:3
            RR{e, k} = run_sim(P, cs{k}, esc, Ts, Tsim);
            m = metricas(RR{e, k}, t0, tolx);
            dy = max(max(abs(RR{e, k}.y - RR{e, 1}.y)));
            du = max(max(abs(RR{e, k}.u - RR{e, 1}.u)));
            fprintf('%-4d %-18s | %8.3f %8.3f %8.4f %8.1f %8.0f | %12.2e %12.2e\n', e, nom{k}, ...
                m.iae(1), m.iae(2), m.ise(1), m.sobrepaso(1), m.tset(1), dy, du);
        end
    end
    % ---- tiempo de calculo por ciclo (en este PC, solo orientativo) ----------
    xa = zeros(exd.n + 2, 1);  y = [0.01; 0.02];  r = [0.05; 0.10];  up = [0; 0];  N = 2000;
    tic; for i = 1:N, mpc_move(W.mpc, xa, y, r, 0, up); end;                 t_qp = toc/N*1e6;
    tic; for i = 1:N, mpc_explicit_step(exd, xa, y, r, 0, up); end;          t_ex = toc/N*1e6;
    fprintf('\nTiempo por ciclo en MATLAB: QP = %.0f us ; explicito = %.1f us\n', t_qp, t_ex);
    fprintf('Constantes de la ley: Kr %dx%d, Kx %dx%d, Ku %dx%d, Kq %dx%d (+ observador %dx%d)\n', ...
        size(exd.Kr), size(exd.Kx), size(exd.Ku), size(exd.Kq), size(exd.Aa));
    fprintf('Ganancias:\n'); disp('Kr ='); disp(exd.Kr); disp('Ku ='); disp(exd.Ku); disp('Kq ='); disp(exd.Kq);
    % ---- figura: esc 1 y esc 4 -------------------------------------------------
    figure('Name', 'MPC explicito vs QP', 'Position', [100 100 1000 600]);
    es = [1 4];  est = {'-', '--', ':'};  col = {'b', 'r', 'k'};
    for a = 1:2
        e = es(a);
        subplot(2, 2, (a-1)*2 + 1); hold on; grid on;
        for k = 1:3, plot(RR{e, k}.t, RR{e, k}.y(:, 1)*100, [col{k} est{k}], 'LineWidth', 1.3); end
        ylabel(sprintf('Escenario %d: nivel [cm]', e)); if a == 1, legend(nom, 'Location', 'best'); end
        subplot(2, 2, (a-1)*2 + 2); hold on; grid on;
        for k = 1:3, plot(RR{e, k}.t, RR{e, k}.u(:, 2), [col{k} est{k}], 'LineWidth', 1.3); end
        ylabel('Q [MW]'); if a == 2, xlabel('t [s]'); end
    end
    exportar_mpc_plc(exd, W, outd);
end

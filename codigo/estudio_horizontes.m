function T = estudio_horizontes(esc_id)
%ESTUDIO_HORIZONTES  Efecto de los horizontes P (prediccion) y M (control) del MPC.
%   >> T = estudio_horizontes(1)     % escenario 1..4 (ver definir_escenario)
%   Imprime tabla: IAE, ISE, sobrepaso, tiempo de establecimiento, esfuerzo de
%   control (variacion total de Q) y tiempo de calculo por muestra.
    if nargin < 1, esc_id = 1; end
    addpath(fileparts(mfilename('fullpath')));
    Ts = 5; Tsim = 1500; t0 = 60; tolx = [0.02 0.05];
    W = preparar_diseno(Ts);  P = W.P;
    [esc, txt] = definir_escenario(P, esc_id, t0);
    Plist = [10 20 40 60];  Mlist = [2 4 8 12];
    fprintf('\n== Horizontes MPC: %s ==\n', txt);
    fprintf('%4s %4s | %8s %8s %9s %9s %8s %9s | %9s %9s\n', 'P','M', ...
        'IAE_l','IAE_p','ISE_l','ISE_p','os_l%','tset_l[s]','TV_Q[MW]','ms/muest');
    T = [];
    for ip = 1:numel(Plist)
        for im = 1:numel(Mlist)
            Pp = Plist(ip);  Mm = Mlist(im);
            if Mm > Pp, continue; end
            cfg = W.cfg;  cfg.P = Pp;  cfg.M = Mm;
            mpc = design_mpc(W.L6, Ts, cfg);
            c = W.lim;  c.tipo = 'mpc';  c.mpc = mpc;  c.ff = true;  c.nxa = size(mpc.Aa, 1);
            tic;  R = run_sim(P, c, esc, Ts, Tsim);  tc = toc/size(R.y, 1)*1e3;
            m  = metricas(R, t0, tolx);
            tv = sum(abs(diff(R.u(:, 2))));
            fprintf('%4d %4d | %8.3f %8.3f %9.4f %9.4f %8.1f %9.0f | %9.2f %9.1f\n', ...
                Pp, Mm, m.iae(1), m.iae(2), m.ise(1), m.ise(2), m.sobrepaso(1), m.tset(1), tv, tc);
            T = [T; Pp Mm m.iae m.ise m.sobrepaso(1) m.tset(1) tv tc]; %#ok<AGROW>
        end
    end
    save(sprintf('estudio_horizontes_esc%d.mat', esc_id), 'T');
end

function estudio_ruido(esc_id, nseed)
%ESTUDIO_RUIDO  Incertidumbre de los sensores: ruido de medicion, sesgo y deriva.
%   >> estudio_ruido(3, 3)     % escenario 3 (carga +10 %), 3 realizaciones de ruido
%
%   Parte 1 - Ruido gaussiano en nivel y presion (sigma base: 4 mm y 4 kPa [SUPUESTO,
%             transmisores tipicos]) con factores 0, 1, 2, 4. Mismas realizaciones para
%             todos los controladores. Se mide el IAE sobre la salida VERDADERA y el
%             esfuerzo de control (variacion total TV de qf y Q).
%             Se compara el MPC lineal y el NMPC-B con Rn del Kalman nominal (1e-6) y
%             reajustado a sigma^2.
%   Parte 2 - Sesgo y deriva del transmisor de nivel y de presion (carga constante).
    if nargin < 1, esc_id = 3; end
    if nargin < 2, nseed = 3;  end
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    Ts = 5; Tsim = 1500; t0 = 60; tolx = [0.02 0.05];
    W = preparar_diseno(Ts);  P = W.P;
    [esc, txt] = definir_escenario(P, esc_id, t0);
    N = round(Tsim/Ts);  tt = (0:N-1)'*Ts;
    sig0 = [0.004; 0.004];  fac = [0 1 2 4];
    nom = {'PI desc.', 'PI+desac.', 'MPC lineal', 'MPC lin (Rn=s^2)', 'NMPC-B', 'NMPC-B (Rn=s^2)'};
    nk = numel(nom);
    res = zeros(numel(fac), nk, nseed, 4);       % IAE_l, IAE_p, TV_Q, TV_qf
    Rfig = cell(1, nk);

    fprintf('\n== Ruido de medicion: %s ==\n', txt);
    for i = 1:numel(fac)
        sg = fac(i)*sig0;
        cs = armar_controladores(W, sg);
        for s = 1:nseed
            rng(100 + s);
            e2 = esc;  e2.ruido = randn(N, 2).*repmat(sg', N, 1);
            for k = 1:nk
                R = run_sim(P, cs{k}, e2, Ts, Tsim);
                m = metricas(R, t0, tolx);
                tv = sum(abs(diff(R.u, 1, 1)), 1);
                res(i, k, s, :) = [m.iae(1), m.iae(2), tv(2), tv(1)];
                if fac(i) == 2 && s == 1, Rfig{k} = R; end
            end
        end
        fprintf('  factor %g listo\n', fac(i));
    end
    fprintf('\n%-6s %-18s | %17s %17s | %9s %9s\n', 'x sig', 'Controlador', 'IAE_l (media+-std)', 'IAE_p (media+-std)', 'TV_Q[MW]', 'TV_qf');
    for i = 1:numel(fac)
        for k = 1:nk
            a = squeeze(res(i, k, :, :));  if nseed == 1, a = a(:)'; end
            fprintf('%-6.1f %-18s | %8.3f +-%6.3f %8.3f +-%6.3f | %9.2f %9.2f\n', fac(i), nom{k}, ...
                mean(a(:,1)), std(a(:,1)), mean(a(:,2)), std(a(:,2)), mean(a(:,3)), mean(a(:,4)));
        end
    end
    save(sprintf('estudio_ruido_esc%d.mat', esc_id), 'res', 'fac', 'nom');

    % ---- figura: respuesta en el tiempo con ruido (factor 2) --------------------------
    figure('Name', 'Respuesta con ruido de sensor (x2)', 'Position', [100 100 950 700]);
    col = {[0.85 0.33 0.10], [0 0.45 0.74], [0.47 0.67 0.19], [0.93 0.69 0.13], [0.49 0.18 0.56], [0 0 0]};
    for v = 1:3
        subplot(3, 1, v); hold on; grid on;
        for k = [1 3 5 6]
            if isempty(Rfig{k}), continue; end
            R = Rfig{k};
            if v == 1, yy = R.y(:,1)*100; yl = 'Nivel verdadero (desv.) [cm]';
            elseif v == 2, yy = R.y(:,2);   yl = 'Presion verdadera [MPa]';
            else, yy = R.u(:,2); yl = 'Calor Q [MW]'; end
            plot(R.t, yy, 'Color', col{k}, 'LineWidth', 1.1);
        end
        ylabel(yl);  if v == 1, title('Ruido de sensor x2 (8 mm, 8 kPa)'); legend(nom([1 3 5 6]), 'Location', 'best'); end
        if v == 3, xlabel('t [s]'); end
    end

    % ---- Parte 2: sesgo y deriva ------------------------------------------------------
    fprintf('\n== Sesgo y deriva de sensor (carga constante, referencia fija) ==\n');
    e0.r = @(t) [0; P.p0/1e6];  e0.qs = @(t) P.qs0;
    cs = armar_controladores(W, sig0);
    idx = [1 3 5];
    casos = {'sesgo nivel +2 cm (t>=300 s)',  [0.02*(tt >= 300), zeros(N,1)];
             'deriva nivel +2 cm/10 min',     [0.02*max(tt - 300, 0)/600, zeros(N,1)];
             'sesgo presion +0.05 MPa',       [zeros(N,1), 0.05*(tt >= 300)]};
    for c = 1:size(casos, 1)
        e0.ruido = casos{c, 2};
        for k = idx
            R = run_sim(P, cs{k}, e0, Ts, Tsim);
            fprintf('%-30s %-12s | error verdadero final: nivel %+7.4f m, presion %+7.4f MPa | max|nivel| %.4f m\n', ...
                casos{c, 1}, nom{k}, R.y(end,1), R.y(end,2) - P.p0/1e6, max(abs(R.y(:,1))));
        end
    end
end

function cs = armar_controladores(W, sg)
    Ts = W.Ts;
    c1 = W.lim; c1.tipo = 'pid'; c1.pid = W.pid_a; c1.ff = true; c1.nxa = 1;
    c2 = W.lim; c2.tipo = 'pid'; c2.pid = W.pid_b; c2.ff = true; c2.nxa = 1;
    c3 = W.lim; c3.tipo = 'mpc'; c3.mpc = W.mpc;   c3.ff = true; c3.nxa = size(W.mpc.Aa, 1);
    W2 = W;  W2.cfg.Rn = diag(max(sg, 1e-3).^2);
    W2.mpc = design_mpc(W.L6, Ts, W2.cfg);
    c4 = c3; c4.mpc = W2.mpc;
    nmB  = design_nmpc(W,  true);
    nmB2 = design_nmpc(W2, true);
    c5 = W.lim; c5.tipo = 'nmpc'; c5.nm = nmB;  c5.xa0 = nmB.xa0;  c5.ff = true; c5.nxa = 8;
    c6 = W.lim; c6.tipo = 'nmpc'; c6.nm = nmB2; c6.xa0 = nmB2.xa0; c6.ff = true; c6.nxa = 8;
    cs = {c1, c2, c3, c4, c5, c6};
end

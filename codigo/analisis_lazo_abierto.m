function analisis_lazo_abierto()
%ANALISIS_LAZO_ABIERTO  Bode 2x2, polos/ceros y escalones en lazo abierto
%   (no lineal vs linealizado). Cubre PT1/PT2 del plan de proyecto.
    P  = talara_params();
    L4 = boiler_linearize(P, [], [], false);
    L6 = boiler_linearize(P, [], [], true);
    [x0, u0] = boiler_equilibrium(P);

    fprintf('Polos del proceso (4 estados) [1/s]:\n'); disp(L4.pol.');
    n = 4;  E = blkdiag(eye(n), 0);
    nomc = {'G11 qf->nivel', 'G12 Q->nivel', 'G21 qf->presion', 'G22 Q->presion'};
    k = 0;
    for i = 1:2
        for j = 1:2
            k = k + 1;
            M = [L4.A, L4.B(:, j); -L4.C(i, :), 0];
            z = eig(M, E);  z = z(isfinite(z) & abs(z) < 1e3);
            fprintf('Ceros de %s: ', nomc{k}); fprintf('%.4g%+.4gi  ', [real(z) imag(z)].'); fprintf('\n');
        end
    end

    % ---- Bode 2x2 y canal de perturbacion qs -----------------------------
    w = logspace(-4, 0, 300);  I = eye(n);
    G = zeros(2, 2, numel(w));  Gd = zeros(2, numel(w));
    for i = 1:numel(w)
        G(:, :, i) = L4.C*((1i*w(i)*I - L4.A)\L4.B);
        Gd(:, i)   = L4.C*((1i*w(i)*I - L4.A)\L4.Bd);
    end
    figure('Name', 'Bode 2x2 del proceso', 'Position', [100 100 900 650]);
    nm = {'G11 qf->nivel', 'G12 Q->nivel', 'G21 qf->presion', 'G22 Q->presion'};
    for k = 1:4
        i = ceil(k/2);  j = mod(k-1, 2) + 1;      % G(i,j): salida i, entrada j
        g = squeeze(G(i, j, :)).';
        subplot(2, 4, k);     semilogx(w, 20*log10(abs(g)), 'LineWidth', 1.3); grid on;
        title(nm{k}); if k == 1, ylabel('Magnitud [dB]'); end
        subplot(2, 4, 4 + k); semilogx(w, unwrap(angle(g))*180/pi, 'LineWidth', 1.3); grid on;
        xlabel('w [rad/s]'); if k == 1, ylabel('Fase [deg]'); end
    end
    figure('Name', 'Perturbacion qs', 'Position', [100 100 700 400]);
    subplot(2,1,1); semilogx(w, 20*log10(abs(Gd(1,:))), w, 20*log10(abs(Gd(2,:))), 'LineWidth', 1.3); grid on;
    ylabel('Mag [dB]'); legend('qs->nivel', 'qs->presion'); title('Canal de la perturbacion qs');
    subplot(2,1,2); semilogx(w, unwrap(angle(Gd(1,:)))*180/pi, w, unwrap(angle(Gd(2,:)))*180/pi, 'LineWidth', 1.3); grid on;
    ylabel('Fase [deg]'); xlabel('w [rad/s]');

    % ---- escalones en lazo abierto: no lineal vs lineal -------------------
    Ts = 5;  N = 60;  t = (0:N)'*Ts;
    casos = {'Q +5 %', [0; 0.05*u0(2); 0]; 'qf +5 %', [0.05*u0(1); 0; 0]; 'qs +5 %', [0; 0; 0.05*u0(3)]};
    [Ad, Bx] = c2d_zoh(L6.A, [L6.B, L6.Bd], Ts);
    figure('Name', 'Escalones lazo abierto', 'Position', [100 100 1000 600]);
    for c = 1:3
        du = casos{c, 2};
        z = [x0; u0(2); u0(1)];  xl = zeros(6, 1);
        yn = zeros(N+1, 2);  yl = zeros(N+1, 2);
        y0 = plant_output(z, P);
        for kk = 1:N+1
            y = plant_output(z, P);   yn(kk, :) = [y(1), y(2) - y0(2)];
            yl(kk, :) = (L6.C*xl)';
            z  = plant_step(z, [u0(1) + du(1); u0(2) + du(2)], u0(3) + du(3), Ts, P, 1.0);
            xl = Ad*xl + Bx*du;
        end
        subplot(2, 3, c);     plot(t, yn(:,1)*100, 'b', t, yl(:,1)*100, 'r--', 'LineWidth', 1.3); grid on;
        title(casos{c, 1}); if c == 1, ylabel('Nivel (desv.) [cm]'); end
        if c == 1, legend('no lineal', 'lineal', 'Location', 'best'); end
        subplot(2, 3, 3 + c); plot(t, yn(:,2), 'b', t, yl(:,2), 'r--', 'LineWidth', 1.3); grid on;
        xlabel('t [s]'); if c == 1, ylabel('Presion (desv.) [MPa]'); end
    end
end

function validar_paper()
%VALIDAR_PAPER  Reproduce (cualitativamente) las Figs. 4-7 de Astrom & Bell (2000):
%   escalon de combustible de +10 MW y de vapor de +10 kg/s a carga media, con los
%   parametros de la planta sueca P16-G16 SIN escalar (Sec. 5.1 del paper).
%   Supuestos mios: qs0 = 48 kg/s (Q ~ 84 MW), p0 = 8.5 MPa, actuadores rapidos (1 s).
    P = talara_params();
    P.Vd = 40; P.Vr = 37; P.Vdc = 11; P.Ad = 20; P.mt = 3e5; P.mr = 1.6e5;
    P.md = P.mt - P.mr; P.Vt = P.Vd + P.Vr + P.Vdc;
    P.k = 25; P.beta = 0.3; P.Td = 12;
    P.qs0 = 48; P.p0 = 8.5e6; P.tauQ = 1; P.tauF = 1;
    S  = steam_props(P.p0);  hc = S.h_s - S.h_w;
    Q0 = P.qs0*(S.h_s - P.hf);
    ar = 0.05;  rs = S.rho_s;  rw = S.rho_w;
    av = rw/(rw-rs)*(1 - rs/((rw-rs)*ar)*log(1 + (rw-rs)/rs*ar));
    qdc = Q0/(ar*hc);
    P.Adc  = P.k*qdc^2/(2*rw*(rw-rs)*P.g*av*P.Vr);
    P.lref = P.Vd/(2*P.Ad);
    P.V0sd = 0.125*P.Vd + P.Td*(S.h_w - P.hf)/(rs*hc)*P.qs0;
    [x0, u0] = boiler_equilibrium(P);
    fprintf('Equilibrio P16-G16 (supuesto): Q = %.1f MW, qs = %.1f kg/s, alpha_r = %.4f, qdc = %.0f kg/s\n', ...
        u0(2), u0(3), x0(3), qdc);

    casos = {'Combustible +10 MW', [0; 10; 0]; 'Vapor +10 kg/s', [0; 0; 10]};
    Ts = 1;  N = 200;  t = (0:N)'*Ts;
    figure('Name', 'Validacion contra el paper', 'Position', [100 100 1100 600]);
    for c = 1:2
        du = casos{c, 2};
        z = [x0; u0(2); u0(1)];  Y = zeros(N+1, 4);
        for k = 1:N+1
            y = plant_output(z, P);
            Y(k, :) = [y(1)*100, y(2), z(3), z(4)];
            z = plant_step(z, [u0(1) + du(1); u0(2) + du(2)], u0(3) + du(3), Ts, P, 0.5);
        end
        [lmax, imax] = max(Y(1:61, 1));  [lmin, imin] = min(Y(imax:81, 1));
        fprintf('%s: nivel max %.2f cm (t=%d s), luego min %.2f cm (t=%d s), nivel a 200 s = %.2f cm\n', ...
            casos{c, 1}, lmax, imax-1, lmin, imax+imin-2, Y(end, 1));
        et = {'Nivel (desv.) [cm]', 'Presion [MPa]', '\alpha_r (calidad)', 'V_{sd} [m^3]'};
        for m = 1:4
            subplot(2, 4, (c-1)*4 + m); plot(t, Y(:, m), 'LineWidth', 1.3); grid on;
            title(et{m}); if m == 1, ylabel(casos{c, 1}); end
            if c == 2, xlabel('t [s]'); end
        end
    end
end

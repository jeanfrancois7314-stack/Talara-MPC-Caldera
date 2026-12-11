function [Ad, Bu, Bq, Cy] = nmpc_linealizar(P, z, ucmd, qs, Ts)
%NMPC_LINEALIZAR  Linealiza la planta (6 estados) en un punto ARBITRARIO (z, u, qs)
%   y discretiza con retenedor de orden cero. Coordenadas escaladas como en
%   boiler_linearize: [V_wt; p(MPa); 100*alpha_r; V_sd; Qa; qfa].
    T  = diag([1, 1e-6, 100, 1, 1, 1]);
    A  = jac(@(zz) plant_ode(zz, ucmd, qs, P), z);
    B  = jac(@(uu) plant_ode(z, uu, qs, P), ucmd);
    Bd = jac(@(dd) plant_ode(z, ucmd, dd, P), qs);
    C  = jac(@(zz) plant_output(zz, P), z);
    As = T*A/T;  Bs = T*B;  Bds = T*Bd;  Cy = C/T;
    [Ad, Bx] = c2d_zoh(As, [Bs, Bds], Ts);
    Bu = Bx(:, 1:2);  Bq = Bx(:, 3);
end

function J = jac(fun, z0)
    f0 = fun(z0);
    J  = zeros(numel(f0), numel(z0));
    for i = 1:numel(z0)
        d  = 1e-6*max(abs(z0(i)), 1);
        zp = z0;  zp(i) = zp(i) + d;
        zm = z0;  zm(i) = zm(i) - d;
        J(:, i) = (fun(zp) - fun(zm))/(2*d);
    end
end

function L = boiler_linearize(P, qs, p, con_actuadores)
%BOILER_LINEARIZE  Linealiza la caldera alrededor de un punto de equilibrio.
%
%   L = boiler_linearize(P, qs, p, con_actuadores)
%
%   Variables en unidades de ingenieria:
%     entradas  u = [qf (kg/s); Q (MW)]       perturbacion  d = qs (kg/s)
%     salidas   y = [nivel l (m); presion p (MPa)]
%     estados   (escalados) [V_wt; p(MPa); 100*alpha_r; V_sd; Qa(MW); qfa]
%
%   con_actuadores = false -> 4 estados (proceso puro del paper)
%                  = true  -> 6 estados (incluye retardos de actuadores)
%
%   Devuelve L.A, L.B, L.Bd, L.C, L.x0, L.u0 y L.pol (polos).

    if nargin < 2 || isempty(qs), qs = P.qs0; end
    if nargin < 3 || isempty(p),  p  = P.p0;  end
    if nargin < 4, con_actuadores = false; end

    [x0, u0] = boiler_equilibrium(P, qs, p);

    if con_actuadores
        z0 = [x0; u0(2); u0(1)];
        f  = @(z, u, d) plant_ode(z, u, d, P);
        T  = diag([1, 1e-6, 100, 1, 1, 1]);          % escalado de estados
    else
        z0 = x0;
        f  = @(z, u, d) boiler_core(z, u(1), u(2)*1e6, d, P);
        T  = diag([1, 1e-6, 100, 1]);
    end
    n = numel(z0);
    h = @(z) outputs(z, con_actuadores, P);

    uu0 = u0(1:2);  d0 = u0(3);
    A  = jac(@(z) f(z, uu0, d0), z0);
    B  = jac(@(u) f(z0, u, d0),  uu0);
    Bd = jac(@(d) f(z0, uu0, d), d0);
    C  = jac(@(z) h(z) - h(z0),  z0);

    % cambio de coordenadas (estados escalados)
    L.A  = T*A/T;     L.B = T*B;     L.Bd = T*Bd;     L.C = C/T;
    L.T  = T;         L.x0 = x0;     L.u0 = u0;       L.n = n;
    L.pol = eig(L.A);
end

% ------------------------------------------------------------------------
function y = outputs(z, con_act, P)
    if con_act
        [~, a] = boiler_core(z(1:4), z(6), z(5)*1e6, 0, P);
        y = [a.l; z(2)/1e6];
    else
        [~, a] = boiler_core(z, 0, 0, 0, P);
        y = [a.l; z(2)/1e6];
    end
end

function J = jac(fun, z0)
%  Jacobiano por diferencias centrales con paso relativo.
    f0 = fun(z0);
    J  = zeros(numel(f0), numel(z0));
    for i = 1:numel(z0)
        d  = 1e-6*max(abs(z0(i)), 1);
        zp = z0;  zp(i) = zp(i) + d;
        zm = z0;  zm(i) = zm(i) - d;
        J(:, i) = (fun(zp) - fun(zm))/(2*d);
    end
end

function pid = design_pid(L, Ts, D, ff, hcf, dq)
%DESIGN_PID  Sintonia de dos PI (nivel y presion) minimizando IAE.
%
%   pid = design_pid(L, Ts, D, ff, hcf, dq)
%     L    modelo lineal de 6 estados (boiler_linearize con actuadores)
%     Ts   periodo de muestreo [s]
%     D    matriz de desacoplamiento 2x2 (eye(2) = PID descentralizado)
%     ff   true -> anticipacion de la carga  qf += dqs,  Q += hcf*dqs
%     hcf  (h_s - h_f) en MW por kg/s
%     dq   escalon de carga de diseno [kg/s] (p.ej. 10 % de qs nominal)
%
%   Lazo discreto:  e = r - y;  v = Kc*e + Ki*xi;  xi+ = xi + Ts*e;
%                   u = D*v + Fu*dqs
%   Se parte de una asignacion de polos y se refina con fminsearch para
%   minimizar la suma ponderada de IAE en tres pruebas (escalon de nivel,
%   escalon de presion, escalon de carga) con restricciones de robustez
%   max|S| <= 1.8, max|T| <= 1.5 y accion integral minima (Ti <= 300 s nivel,
%   150 s presion) para garantizar rechazo de errores de modelo.

    n = size(L.A, 1);
    [Ad, Bx] = c2d_zoh(L.A, [L.B, L.Bd], Ts);
    Bu = Bx(:, 1:2);  Bq = Bx(:, 3);  C = L.C;
    Fu = [1; hcf];  if ~ff, Fu = [0; 0]; end

    % --- punto de partida: asignacion de polos (planta ~ integrador) -----
    w0 = 1e-3;  I = eye(n);
    G0 = L.C*((1i*w0*I - L.A)\L.B);
    Kl = abs(G0(1,1))*w0;                 % [m/s por kg/s]
    Kp = abs(G0(2,2))*w0;                 % [MPa/s por MW]
    zeta = 0.9;  wl = 0.01;  wp = 0.03;
    th0 = log([2*zeta*wl/Kl, wl^2/Kl, 2*zeta*wp/Kp, wp^2/Kp]);

    cfg.Ts = Ts; cfg.Ad = Ad; cfg.Bu = Bu; cfg.Bq = Bq; cfg.C = C;
    cfg.D = D; cfg.Fu = Fu; cfg.T = 1200; cfg.dq = dq;

    opts = optimset('TolX', 1e-3, 'TolFun', 1e-3, 'MaxIter', 400, ...
                    'MaxFunEvals', 800, 'Display', 'off');
    best = []; fbest = inf;
    for s0 = [0, log(2), log(0.5)]
        th = fminsearch(@(t) costo(t, cfg), th0 + s0, opts);
        f  = costo(th, cfg);
        if f < fbest, fbest = f; best = th; end
    end

    g = exp(best);
    pid.Kc = diag([g(1), g(3)]);          % ganancias proporcionales
    pid.Ki = diag([g(2), g(4)]);          % ganancias integrales (1/s incl.)
    pid.D  = D;   pid.Fu = Fu;   pid.Ts = Ts;
    pid.J  = fbest;
    [pid.Ms, pid.Mt] = picos(best, cfg);
    pid.Ti = [g(1)/g(2), g(3)/g(4)];      % tiempos integrales [s]
end

% =========================================================================
function J = costo(th, c)
    [Acl, Br, Bd] = lazo(th, c);
    if max(abs(eig(Acl))) >= 0.9995, J = 1e6; return; end   % inestable
    [Ms, Mt] = picos(th, c);
    tol_l = 0.02;  tol_p = 0.05;                % tolerancias de error [m, MPa]
    N  = round(c.T/c.Ts);
    C2 = [c.C, zeros(2,2)];
    J  = 0;
    for s = 1:3
        x = zeros(size(Acl,1), 1);
        switch s
            case 1, ref = [0.05; 0];  dist = 0;       % escalon de nivel
            case 2, ref = [0; 0.1];   dist = 0;       % escalon de presion
            case 3, ref = [0; 0];     dist = c.dq;    % escalon de carga
        end
        iae = [0; 0];
        for k = 1:N
            y   = C2*x;
            iae = iae + c.Ts*abs(ref - y);
            x   = Acl*x + Br*ref + Bd*dist;
        end
        J = J + iae(1)/tol_l + iae(2)/tol_p;
    end
    % robustez + accion integral minima (Ti nivel <= 300 s, Ti presion <= 150 s)
    g  = exp(th);
    Ti = [g(1)/g(2), g(3)/g(4)];
    J = J/100 + 1e3*max(0, Ms-1.8) + 1e3*max(0, Mt-1.5) ...
          + 1e3*max(0, Ti(1)/300 - 1) + 1e3*max(0, Ti(2)/150 - 1);
end

function [Acl, Br, Bd] = lazo(th, c)
    g  = exp(th);
    Kc = diag([g(1), g(3)]);  Ki = diag([g(2), g(4)]);
    n  = size(c.Ad, 1);
    BD = c.Bu*c.D;
    Acl = [c.Ad - BD*Kc*c.C,  BD*Ki,  ;
           -c.Ts*c.C,          eye(2)];
    Br  = [BD*Kc; c.Ts*eye(2)];
    Bd  = [c.Bu*c.Fu + c.Bq; zeros(2,1)];
end

function [Ms, Mt] = picos(th, c)
    g  = exp(th);
    Kc = diag([g(1), g(3)]);  Ki = diag([g(2), g(4)]);
    n  = size(c.Ad, 1);  I = eye(n);
    Ms = 0;  Mt = 0;
    for w = logspace(-3.2, log10(0.9*pi/c.Ts), 70)
        z   = exp(1i*w*c.Ts);
        Gz  = c.C*((z*I - c.Ad)\c.Bu);
        Cpi = Kc + Ki*c.Ts/(z - 1);
        L   = Gz*c.D*Cpi;
        S   = inv(eye(2) + L);
        Ms  = max(Ms, max(svd(S)));
        Mt  = max(Mt, max(svd(eye(2) - S)));
    end
end

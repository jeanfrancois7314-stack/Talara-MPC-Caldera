function R = run_sim(P, ctrl, esc, Ts, T)
%RUN_SIM  Simula el lazo cerrado sobre la planta NO LINEAL de la caldera.
%
%   R = run_sim(P, ctrl, esc, Ts, T)
%
%   ctrl.tipo = 'pid'  -> ctrl.pid (design_pid), ctrl.hcf, ctrl.ff
%   ctrl.tipo = 'mpc'  -> ctrl.mpc (design_mpc), ctrl.ff
%   ctrl.umin, ctrl.umax, ctrl.dumax: limites de actuadores (desviaciones,
%   [kg/s; MW]) - los mismos para todos los controladores.
%
%   esc.r(t)  -> [nivel_ref (m, desviacion); presion_ref (MPa)]
%   esc.qs(t) -> flujo de vapor (kg/s)
%
%   R.t, R.y (N x 2: nivel desv. [m], presion [MPa]), R.r, R.u (N x 2:
%   qf [kg/s], Q [MW] absolutos), R.qs

    [x0, u0] = boiler_equilibrium(P);
    z    = [x0; u0(2); u0(1)];
    N    = round(T/Ts);
    t    = (0:N-1)'*Ts;
    p0   = P.p0/1e6;

    R.t = t;  R.y = zeros(N,2);  R.r = zeros(N,2);
    R.u = zeros(N,2);  R.qs = zeros(N,1);  R.tc = zeros(N,1);

    uprev = [0; 0];                       % desviacion respecto a u0(1:2)
    xi    = [0; 0];                       % integrales del PID
    xa    = zeros(ctrl.nxa, 1);           % estado estimado del MPC
    if isfield(ctrl, 'xa0'), xa = ctrl.xa0(:); end   % NMPC: estado inicial fisico
    qs_ant = u0(3);

    for k = 1:N
        tk  = t(k);
        qs  = esc.qs(tk);
        rk  = esc.r(tk);
        y   = plant_output(z, P);
        ym  = y;                          % medicion (con ruido opcional)
        if isfield(esc, 'ruido'), ym = y + esc.ruido(k, :)'; end
        ydv = [ym(1); ym(2) - p0];        % desviaciones medidas
        rdv = [rk(1); rk(2) - p0];
        dqs = qs - u0(3);                 % carga medida (desviacion)

        tcc = tic;
        switch ctrl.tipo
            case 'pid'
                e   = rdv - ydv;
                v   = ctrl.pid.Kc*e + ctrl.pid.Ki*xi;
                uff = ctrl.pid.Fu*dqs;
                u_sin = ctrl.pid.D*v + uff;
                u   = limitar(u_sin, uprev, ctrl);
                if any(abs(u - u_sin) > 1e-9)      % anti-windup (integracion condicional)
                    % no integra mientras se satura
                else
                    xi = xi + Ts*e;
                end
            case 'mpc'
                [u, xa] = mpc_move(ctrl.mpc, xa, ydv, rdv, dqs*double(ctrl.ff), uprev);
                u = limitar(u, uprev, ctrl);
            case 'mpc_exp'                    % MPC explicito (ley fija, listo para PLC)
                [u, xa] = mpc_explicit_step(ctrl.ex, xa, ydv, rdv, dqs*double(ctrl.ff), uprev);
            case 'nmpc'                       % MPC no lineal (linealizacion sucesiva)
                [u, xa] = nmpc_step(ctrl.nm, xa, ydv, rdv, dqs*double(ctrl.ff), uprev);
        end
        R.tc(k) = toc(tcc);

        R.y(k,:)  = y';          R.r(k,:) = [rk(1), rk(2)];
        R.u(k,:)  = [u0(1)+u(1), u0(2)+u(2)];   R.qs(k) = qs;
        uprev = u;
        z = plant_step(z, [u0(1)+u(1); u0(2)+u(2)], qs, Ts, P, 1.0);
        qs_ant = qs; %#ok<NASGU>
    end
end

function u = limitar(u, uprev, c)
%  limites de rango y de velocidad de los actuadores
    u = min(max(u, uprev - c.dumax), uprev + c.dumax);
    u = min(max(u, c.umin), c.umax);
end

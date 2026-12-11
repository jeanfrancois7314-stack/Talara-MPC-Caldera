function W = preparar_diseno(Ts)
%PREPARAR_DISENO  Parametros, linealizacion y diseno de PID/MPC (igual que main_talara).
%   W = preparar_diseno(Ts)   (Ts por defecto = 5 s)
%   Devuelve W.P, W.x0, W.u0, W.hcf, W.pid_a, W.pid_b, W.D_dec, W.mpc, W.lim, W.cfg
    if nargin < 1, Ts = 5; end
    P   = talara_params();
    S0  = steam_props(P.p0);
    hcf = (S0.h_s - P.hf)/1e6;
    [x0, u0] = boiler_equilibrium(P);
    L4 = boiler_linearize(P, [], [], false);
    L6 = boiler_linearize(P, [], [], true);
    dq = 0.10*P.qs0;

    D_dec = design_decoupler(L4, 0.03);
    pid_a = design_pid(L6, Ts, eye(2), true, hcf, dq);
    pid_b = design_pid(L6, Ts, D_dec,  true, hcf, dq);

    cfg.P = 40;  cfg.M = 8;
    cfg.tol_l = 0.02;  cfg.tol_p = 0.05;
    cfg.du_ref = [2; 3];  cfg.lambda = 1;
    cfg.umin  = [-0.5*P.qs0; -0.5*u0(2)];  cfg.umax = [0.5*P.qs0; 0.5*u0(2)];
    cfg.dumax = [0.05*P.qs0; 0.02*u0(2)]*Ts/5;
    cfg.Qx = 1e-6*eye(6);  cfg.Qd = 1e-4*eye(2);  cfg.Rn = 1e-6*eye(2);
    mpc = design_mpc(L6, Ts, cfg);

    W = struct('P', P, 'x0', x0, 'u0', u0, 'hcf', hcf, 'L4', L4, 'L6', L6, ...
               'D_dec', D_dec, 'pid_a', pid_a, 'pid_b', pid_b, 'mpc', mpc, ...
               'cfg', cfg, 'Ts', Ts);
    W.lim = struct('umin', cfg.umin, 'umax', cfg.umax, 'dumax', cfg.dumax);
end

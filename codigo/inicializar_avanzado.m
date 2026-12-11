function inicializar_avanzado()
%INICIALIZAR_AVANZADO  Variables extra para el Simulink ordenado: objetos del MPC no lineal y del
%   adaptativo, y tiempos/valores de los escalones (solo crea las que FALTAN en el workspace base).
    raiz = fileparts(mfilename('fullpath'));  addpath(raiz);
    cache = fullfile(raiz, 'talara_datos.mat');
    W = [];
    if exist(cache, 'file')
        try, s = load(cache); W = s.W; catch, W = []; end
    end
    if isempty(W), W = preparar_diseno(5); end
    P = W.P;  mm = W.mpc;  cfg = W.cfg;  [~, u0] = boiler_equilibrium(P);
    nm = design_nmpc(W, true);
    M = struct('P', mm.P, 'M', mm.M, 'Ts', 5, 'Qbar', mm.Qbar, 'Ac', mm.Ac, 'umin', mm.umin, ...
        'umax', mm.umax, 'dumax', mm.dumax, 'P0', P, 'u0', u0, 'p0', P.p0/1e6);
    M.Rbar = kron(eye(mm.M), cfg.lambda*diag(1./cfg.du_ref.^2));
    AO.M = M;  AO.mask = [0 0 0 1];  AO.qth = [1e-3 1e-3 1e-3 1e-3];  AO.Rn = 1e-6;  AO.h = 2.5;
    AO.ff = 1;  AO.adapt = true;
    Pk0 = diag([1e-6*ones(1, 6), 1e-4*ones(1, 2), 0.04*ones(1, 4)]);
    AO.s0 = [nm.xa0(1:6); 0; 0; 1; 1; 1; 1; Pk0(:)];
    v = struct('nmpc_obj', nm, 'anmpc_obj', AO, 'nmpc_ff', true, ...
        't_rl', 60, 't_rp', 60, 't_qs', 60, 't_eta', 60, 'eta_final', 1, 'rl_step', 0, 'rp_step', 0.10, 'qs_step', 0);
    f = fieldnames(v);
    for i = 1:numel(f)
        if ~evalin('base', sprintf('exist(''%s'', ''var'')', f{i}))
            assignin('base', f{i}, v.(f{i}));
        end
    end
end

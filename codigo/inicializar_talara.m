function inicializar_talara()
%INICIALIZAR_TALARA  Crea en el workspace base las variables que leen los bloques
%   de Simulink (solo las que FALTAN, para no pisar un escenario ya elegido).
%   Guarda una cache (talara_datos.mat) para no redisenar los controladores cada vez.
%   Se llama sola desde build_simulink_talara, diagnostico_simulink y los
%   callbacks PreLoadFcn/InitFcn del modelo.
    raiz = fileparts(mfilename('fullpath'));
    addpath(raiz);
    cache = fullfile(raiz, 'talara_datos.mat');
    W = [];
    if exist(cache, 'file')
        try, s = load(cache); W = s.W; catch, W = []; end
    end
    if isempty(W)
        fprintf('inicializar_talara: disenando controladores (una sola vez)...\n');
        W = preparar_diseno(5);
        try, save(cache, 'W'); catch, end
    end
    v = struct('P', W.P, 'x0', W.x0, 'u0', W.u0, 'Ts', 5, 'T_sim', 1500, 't_step', 60, ...
        'rl_step', 0, 'rp_step', 0.10, 'qs_step', 0, 'ctrl_sel', 3, ...
        'Kc_a', W.pid_a.Kc, 'Ki_a', W.pid_a.Ki, 'D_a', W.pid_a.D, 'Fu_a', W.pid_a.Fu, ...
        'Kc_b', W.pid_b.Kc, 'Ki_b', W.pid_b.Ki, 'D_b', W.pid_b.D, 'Fu_b', W.pid_b.Fu, ...
        'lim_obj', W.lim, 'mpc_obj', W.mpc, 'mpc_ff', true);
    f = fieldnames(v);
    for i = 1:numel(f)
        if ~evalin('base', sprintf('exist(''%s'', ''var'')', f{i}))
            assignin('base', f{i}, v.(f{i}));
        end
    end
end

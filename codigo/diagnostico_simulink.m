function diagnostico_simulink(mdl)
%DIAGNOSTICO_SIMULINK  Imprime el mensaje EXACTO de cada bloque en rojo.
%   >> diagnostico_simulink            (modelo 'talara_sim')
    if nargin < 1, mdl = 'talara_sim'; end
    addpath(fileparts(mfilename('fullpath')));
    inicializar_talara;
    if ~exist([mdl '.slx'], 'file') && ~exist([mdl '.mdl'], 'file')
        fprintf('El modelo no existe: se construye (build_simulink_talara)...\n');
        build_simulink_talara(mdl, 8);
    end
    load_system(mdl);
    vars = {'P','x0','u0','Ts','T_sim','ctrl_sel','t_step','rl_step','rp_step','qs_step', ...
            'Kc_a','Ki_a','D_a','Fu_a','Kc_b','Ki_b','D_b','Fu_b','lim_obj','mpc_obj','mpc_ff'};
    fprintf('--- Variables en el workspace base ---\n');
    for i = 1:numel(vars)
        ok = evalin('base', sprintf('exist(''%s'',''var'')', vars{i}));
        if ~ok, fprintf('  FALTA: %s\n', vars{i}); end
    end
    fprintf('--- Parametros de bloques que usan esas variables ---\n');
    bl = find_system(mdl, 'Type', 'Block');
    pat = ['\<(' strjoin(vars, '|') ')\>'];
    for i = 1:numel(bl)
        dp = get_param(bl{i}, 'DialogParameters');
        if ~isstruct(dp), continue; end
        fn = fieldnames(dp);
        for j = 1:numel(fn)
            v = get_param(bl{i}, fn{j});
            if ischar(v) && ~isempty(regexp(v, pat, 'once'))
                try
                    evalin('base', [v ';']);
                catch ME
                    fprintf('  %s | %s = ''%s''\n     -> %s\n', bl{i}, fn{j}, v, ME.message);
                end
            end
        end
    end
    fprintf('--- Actualizar diagrama (mensaje completo) ---\n');
    try
        set_param(mdl, 'SimulationCommand', 'update');
        fprintf('  OK: sin errores de compilacion.\n');
    catch ME
        fprintf('%s\n', ME.message);
        for c = 1:numel(ME.cause), fprintf('  causa: %s\n', ME.cause{c}.message); end
    end
end

function build_simulink_talara(mdl, nxa)
%BUILD_SIMULINK_TALARA  Construye el diagrama de bloques de Simulink (.slx).
%
%   >> build_simulink_talara                 % crea 'talara_sim.slx'
%   >> build_simulink_talara('mi_modelo', 8) % nombre y dimension del estimador MPC
%
%   Estructura:
%     Ref_nivel, Ref_presion --(Mux)--> [Controlador] --u--> [Planta] --y--+
%     Carga_qs ------------------------>[Controlador]  [Planta]            |
%                                            ^-------------------------------+
%
%   [Planta]       actuadores (Transfer Fcn, tauF y tauQ) + modelo NO LINEAL de
%                  Astrom-Bell: Integrator (4 estados) + Interpreted MATLAB Function
%   [Controlador]  tres controladores en paralelo + Multiport Switch (ctrl_sel):
%                  1 = PID descentralizado, 2 = PID + desacoplador, 3 = MPC
%                  (el estado del PID/MPC lo guardan Discrete-Time Integrator y
%                   Unit Delay; el calculo del MPC es una Interpreted MATLAB Function)
%
%   Variables que necesita el workspace (las crea correr_simulink.m):
%     P, x0, u0, Ts, T_sim, ctrl_sel, t_step, rl_step, rp_step, qs_step,
%     Kc_a Ki_a D_a Fu_a, Kc_b Ki_b D_b Fu_b, lim_obj, mpc_obj, mpc_ff
%
%   NOTA: la logica de los bloques se verifico en Octave (verifica_bloques.m);
%   la creacion del .slx NO se pudo probar dentro de Simulink. Si algo falla,
%   el mensaje de error nombra el bloque.

    if nargin < 1 || isempty(mdl), mdl = 'talara_sim'; end
    if nargin < 2 || isempty(nxa), nxa = 8;            end
    inicializar_talara;                       % variables del workspace (T_sim, P, ...)
    if bdIsLoaded(mdl), close_system(mdl, 0); end
    new_system(mdl);
    open_system(mdl);
    set_param(mdl, 'Solver', 'ode4', 'FixedStep', '1', 'StopTime', 'T_sim');
    set_param(mdl, 'PreLoadFcn', 'inicializar_talara;', 'InitFcn', 'inicializar_talara;');
    set_param(mdl, 'Description', ['Caldera tipo Talara (Astrom & Bell 2000). ' ...
        'ctrl_sel: 1 = PID descentralizado, 2 = PID + desacoplador, 3 = MPC. ' ...
        'Planta: entradas qf (kg/s) y Q (MW) como desviacion; salidas nivel (m) y p (MPa).']);

    % ------------------------------------------------------------- fuentes
    ab(mdl, 'Sources/Step', 'Ref_nivel', 1, 1, 'Time', 't_step', 'Before', '0', ...
        'After', 'rl_step', 'SampleTime', '0');
    ab(mdl, 'Sources/Step', 'Ref_presion', 1, 2, 'Time', 't_step', ...
        'Before', 'P.p0/1e6', 'After', 'P.p0/1e6 + rp_step', 'SampleTime', '0');
    ab(mdl, 'Signal Routing/Mux', 'Mux_ref', 2, 1.5, 'Inputs', '2');
    ab(mdl, 'Sources/Step', 'Carga_qs', 1, 4, 'Time', 't_step', ...
        'Before', 'P.qs0', 'After', 'P.qs0*(1 + qs_step)', 'SampleTime', '0');
    add_line(mdl, 'Ref_nivel/1',   'Mux_ref/1');
    add_line(mdl, 'Ref_presion/1', 'Mux_ref/2');

    % --------------------------------------------------------- subsistemas
    add_block('built-in/Subsystem', [mdl '/Controlador'], 'Position', pos(4, 2));
    add_block('built-in/Subsystem', [mdl '/Planta'],      'Position', pos(6, 2));
    Simulink.SubSystem.deleteContents([mdl '/Controlador']);
    Simulink.SubSystem.deleteContents([mdl '/Planta']);
    construir_planta([mdl '/Planta']);
    construir_controlador([mdl '/Controlador'], nxa);

    add_line(mdl, 'Planta/1',       'Controlador/1');   % y  (realimentacion)
    add_line(mdl, 'Mux_ref/1',      'Controlador/2');   % r
    add_line(mdl, 'Carga_qs/1',     'Controlador/3');   % qs medido (anticipacion)
    add_line(mdl, 'Controlador/1',  'Planta/1');        % u
    add_line(mdl, 'Carga_qs/1',     'Planta/2');        % qs real

    % ----------------------------------------------------------- registros
    ab(mdl, 'Sinks/To Workspace', 'Log_y', 8, 1, 'VariableName', 'y_log', ...
        'SaveFormat', 'Array', 'SampleTime', 'Ts');
    ab(mdl, 'Sinks/To Workspace', 'Log_u', 8, 2, 'VariableName', 'u_log', ...
        'SaveFormat', 'Array', 'SampleTime', 'Ts');
    ab(mdl, 'Sinks/To Workspace', 'Log_r', 8, 3, 'VariableName', 'r_log', ...
        'SaveFormat', 'Array', 'SampleTime', 'Ts');
    add_line(mdl, 'Planta/1',      'Log_y/1');
    add_line(mdl, 'Controlador/1', 'Log_u/1');
    add_line(mdl, 'Mux_ref/1',     'Log_r/1');

    % ------------------------------------------------------------- scopes
    ab(mdl, 'Signal Routing/Demux', 'Demux_y', 8, 4, 'Outputs', '2');
    ab(mdl, 'Signal Routing/Demux', 'Demux_r', 8, 5, 'Outputs', '2');
    ab(mdl, 'Sinks/Scope', 'Scope_nivel',   10, 4, 'NumInputPorts', '2');
    ab(mdl, 'Sinks/Scope', 'Scope_presion', 10, 5, 'NumInputPorts', '2');
    ab(mdl, 'Sinks/Scope', 'Scope_u',       10, 2);
    add_line(mdl, 'Planta/1',      'Demux_y/1');
    add_line(mdl, 'Mux_ref/1',     'Demux_r/1');
    add_line(mdl, 'Demux_y/1',     'Scope_nivel/1');
    add_line(mdl, 'Demux_r/1',     'Scope_nivel/2');
    add_line(mdl, 'Demux_y/2',     'Scope_presion/1');
    add_line(mdl, 'Demux_r/2',     'Scope_presion/2');
    add_line(mdl, 'Controlador/1', 'Scope_u/1');

    try, Simulink.BlockDiagram.arrangeSystem(mdl); catch, end
    save_system(mdl);
    fprintf('Modelo %s.slx creado.\n', mdl);
end

% =========================================================================
function construir_planta(s)
%  Inport 1: orden [qf; Q] (desviacion)   Inport 2: qs (kg/s)   Outport 1: y
    add_block('built-in/Inport',  [s '/u_cmd'], 'Position', pos(0, 1));
    add_block('built-in/Inport',  [s '/qs'],    'Position', pos(0, 4));
    add_block('built-in/Outport', [s '/y'],     'Position', pos(9, 2));

    % actuadores: retardos de primer orden
    ab(s, 'Signal Routing/Demux',  'Dmx_u',  1, 1, 'Outputs', '2');
    ab(s, 'Continuous/Transfer Fcn', 'Act_qf', 2, 0.6, 'Numerator', '1', 'Denominator', '[P.tauF 1]');
    ab(s, 'Continuous/Transfer Fcn', 'Act_Q',  2, 1.4, 'Numerator', '1', 'Denominator', '[P.tauQ 1]');
    ab(s, 'Signal Routing/Mux',    'Mx_ua',  3, 1, 'Inputs', '2');
    ab(s, 'Sources/Constant',      'u0_nom', 3, 2, 'Value', 'u0(1:2)');
    ab(s, 'Math Operations/Sum',   'Sum_u0', 4, 1, 'Inputs', '++');

    % modelo no lineal (4 estados)
    ab(s, 'Signal Routing/Mux', 'Mx_in', 5, 2, 'Inputs', '3');
    ab(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Caldera_dx', 6, 2, ...
        'MATLABFcn', 'boiler_deriv_blk', 'OutputDimensions', '4', 'OutputSignalType', 'real');
    ab(s, 'Continuous/Integrator', 'Estados_x', 7, 2, 'InitialCondition', 'x0');
    ab(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Salidas_y', 8, 2, ...
        'MATLABFcn', 'boiler_out_blk', 'OutputDimensions', '2', 'OutputSignalType', 'real');

    add_line(s, 'u_cmd/1',      'Dmx_u/1');
    add_line(s, 'Dmx_u/1',      'Act_qf/1');
    add_line(s, 'Dmx_u/2',      'Act_Q/1');
    add_line(s, 'Act_qf/1',     'Mx_ua/1');
    add_line(s, 'Act_Q/1',      'Mx_ua/2');
    add_line(s, 'Mx_ua/1',      'Sum_u0/1');
    add_line(s, 'u0_nom/1',     'Sum_u0/2');
    add_line(s, 'Estados_x/1',  'Mx_in/1');      % x realimentado
    add_line(s, 'Sum_u0/1',     'Mx_in/2');      % [qf; Q] absolutos
    add_line(s, 'qs/1',         'Mx_in/3');
    add_line(s, 'Mx_in/1',      'Caldera_dx/1');
    add_line(s, 'Caldera_dx/1', 'Estados_x/1');
    add_line(s, 'Estados_x/1',  'Salidas_y/1');
    add_line(s, 'Salidas_y/1',  'y/1');
end

% =========================================================================
function construir_controlador(s, nxa)
%  Inport 1: y [nivel; p(MPa)]   2: r [nivel_ref; p_ref(MPa)]   3: qs (kg/s)
%  Outport 1: orden u = [qf; Q] como DESVIACION respecto al equilibrio
    add_block('built-in/Inport',  [s '/y'],  'Position', pos(0, 1));
    add_block('built-in/Inport',  [s '/r'],  'Position', pos(0, 2));
    add_block('built-in/Inport',  [s '/qs'], 'Position', pos(0, 3));
    add_block('built-in/Outport', [s '/u'],  'Position', pos(13, 3));

    % --- muestreo, desviaciones y error
    ab(s, 'Discrete/Zero-Order Hold', 'ZOH_y',  1, 1, 'SampleTime', 'Ts');
    ab(s, 'Discrete/Zero-Order Hold', 'ZOH_r',  1, 2, 'SampleTime', 'Ts');
    ab(s, 'Discrete/Zero-Order Hold', 'ZOH_qs', 1, 3, 'SampleTime', 'Ts');
    ab(s, 'Sources/Constant', 'p_nom',  2, 0, 'Value', '[0; P.p0/1e6]');
    ab(s, 'Sources/Constant', 'qs_nom', 2, 4, 'Value', 'P.qs0');
    ab(s, 'Math Operations/Sum', 'ydv', 3, 1, 'Inputs', '+-');
    ab(s, 'Math Operations/Sum', 'rdv', 3, 2, 'Inputs', '+-');
    ab(s, 'Math Operations/Sum', 'dqs', 3, 3, 'Inputs', '+-');
    ab(s, 'Math Operations/Sum', 'err', 4, 1.5, 'Inputs', '+-');   % e = rdv - ydv
    add_line(s, 'y/1',      'ZOH_y/1');
    add_line(s, 'r/1',      'ZOH_r/1');
    add_line(s, 'qs/1',     'ZOH_qs/1');
    add_line(s, 'ZOH_y/1',  'ydv/1');   add_line(s, 'p_nom/1',  'ydv/2');
    add_line(s, 'ZOH_r/1',  'rdv/1');   add_line(s, 'p_nom/1',  'rdv/2');
    add_line(s, 'ZOH_qs/1', 'dqs/1');   add_line(s, 'qs_nom/1', 'dqs/2');
    add_line(s, 'rdv/1',    'err/1');
    add_line(s, 'ydv/1',    'err/2');

    % --- selector de controlador
    ab(s, 'Sources/Constant', 'Sel', 11, 0, 'Value', 'ctrl_sel');
    ab(s, 'Signal Routing/Multiport Switch', 'MPS', 12, 2, 'Inputs', '3', ...
        'DataPortOrder', 'One-based contiguous');
    add_line(s, 'Sel/1', 'MPS/1');
    add_line(s, 'MPS/1', 'u/1');

    % --- dos PI: a = descentralizado, b = con desacoplador
    fila = 5;
    sufijos = 'ab';
    for iq = 1:2
        q = sufijos(iq);
        ab(s, 'Math Operations/Gain', ['Kc_' q], 5, fila,   'Gain', ['Kc_' q], 'Multiplication', 'Matrix(K*u)');
        ab(s, 'Discrete/Discrete-Time Integrator', ['Int_' q], 5, fila+1, ...
            'SampleTime', 'Ts', 'InitialCondition', '[0;0]');
        ab(s, 'Math Operations/Gain', ['Ki_' q], 6, fila+1, 'Gain', ['Ki_' q], 'Multiplication', 'Matrix(K*u)');
        ab(s, 'Math Operations/Sum',  ['Sv_' q], 7, fila,   'Inputs', '++');
        ab(s, 'Math Operations/Gain', ['D_'  q], 8, fila,   'Gain', ['D_'  q], 'Multiplication', 'Matrix(K*u)');
        ab(s, 'Math Operations/Gain', ['Fu_' q], 8, fila+1, 'Gain', ['Fu_' q], 'Multiplication', 'Matrix(K*u)');
        ab(s, 'Math Operations/Sum',  ['Su_' q], 9, fila,   'Inputs', '++');
        ab(s, 'Signal Routing/Mux',   ['Mx_lim_' q], 10, fila, 'Inputs', '2');
        ab(s, 'User-Defined Functions/Interpreted MATLAB Function', ['Lim_' q], 11, fila, ...
            'MATLABFcn', 'limitar_blk', 'OutputDimensions', '3', 'OutputSignalType', 'real');
        ab(s, 'Signal Routing/Demux', ['Dmx_lim_' q], 12, fila, 'Outputs', '[2 1]');
        ab(s, 'Discrete/Unit Delay',  ['z_u_' q], 10, fila+1, 'SampleTime', 'Ts', 'InitialCondition', '[0;0]');
        % integracion condicional (anti-windup): e*(1 - saturado)
        ab(s, 'Sources/Constant',     ['Uno_' q], 3, fila+1, 'Value', '1');
        ab(s, 'Math Operations/Sum',  ['Uno_menos_' q], 4, fila+1, 'Inputs', '+-');
        ab(s, 'Math Operations/Product', ['Gate_' q], 4, fila, 'Inputs', '**');

        add_line(s, 'err/1',               ['Kc_' q '/1']);
        add_line(s, 'err/1',               ['Gate_' q '/1']);
        add_line(s, ['Uno_' q '/1'],       ['Uno_menos_' q '/1']);
        add_line(s, ['Dmx_lim_' q '/2'],   ['Uno_menos_' q '/2']);
        add_line(s, ['Uno_menos_' q '/1'], ['Gate_' q '/2']);
        add_line(s, ['Gate_' q '/1'],      ['Int_' q '/1']);
        add_line(s, ['Int_' q '/1'],       ['Ki_' q '/1']);
        add_line(s, ['Kc_' q '/1'],        ['Sv_' q '/1']);
        add_line(s, ['Ki_' q '/1'],        ['Sv_' q '/2']);
        add_line(s, ['Sv_' q '/1'],        ['D_' q '/1']);
        add_line(s, 'dqs/1',               ['Fu_' q '/1']);
        add_line(s, ['D_' q '/1'],         ['Su_' q '/1']);
        add_line(s, ['Fu_' q '/1'],        ['Su_' q '/2']);
        add_line(s, ['Su_' q '/1'],        ['Mx_lim_' q '/1']);
        add_line(s, ['z_u_' q '/1'],       ['Mx_lim_' q '/2']);
        add_line(s, ['Mx_lim_' q '/1'],    ['Lim_' q '/1']);
        add_line(s, ['Lim_' q '/1'],       ['Dmx_lim_' q '/1']);
        add_line(s, ['Dmx_lim_' q '/1'],   ['z_u_' q '/1']);
        if strcmp(q, 'a'), add_line(s, 'Dmx_lim_a/1', 'MPS/2');
        else,              add_line(s, 'Dmx_lim_b/1', 'MPS/3'); end
        fila = fila + 2;
    end

    % --- MPC
    ab(s, 'Discrete/Unit Delay', 'z_xa', 5, fila+1, 'SampleTime', 'Ts', ...
        'InitialCondition', sprintf('zeros(%d,1)', nxa));
    ab(s, 'Discrete/Unit Delay', 'z_um', 5, fila+2, 'SampleTime', 'Ts', ...
        'InitialCondition', '[0;0]');
    ab(s, 'Signal Routing/Mux', 'Mx_mpc', 7, fila, 'Inputs', '5');
    ab(s, 'User-Defined Functions/Interpreted MATLAB Function', 'MPC_paso', 9, fila, ...
        'MATLABFcn', 'mpc_blk', 'OutputDimensions', sprintf('%d', nxa + 2), ...
        'OutputSignalType', 'real');
    ab(s, 'Signal Routing/Demux', 'Dmx_mpc', 11, fila, 'Outputs', sprintf('[2 %d]', nxa));
    add_line(s, 'z_xa/1',     'Mx_mpc/1');     % xa (estimado previo)
    add_line(s, 'z_um/1',     'Mx_mpc/2');     % u previo
    add_line(s, 'ydv/1',      'Mx_mpc/3');
    add_line(s, 'rdv/1',      'Mx_mpc/4');
    add_line(s, 'dqs/1',      'Mx_mpc/5');
    add_line(s, 'Mx_mpc/1',   'MPC_paso/1');
    add_line(s, 'MPC_paso/1', 'Dmx_mpc/1');
    add_line(s, 'Dmx_mpc/1',  'z_um/1');       % u -> retardo
    add_line(s, 'Dmx_mpc/2',  'z_xa/1');       % xa siguiente -> retardo
    add_line(s, 'Dmx_mpc/1',  'MPS/4');
end

% =========================================================================
function h = ab(sys, tipo, nombre, c, r, varargin)
%AB  Anade un bloque de la libreria 'simulink/' en la posicion de rejilla (c, r).
    add_block(['simulink/' tipo], [sys '/' nombre], 'Position', pos(c, r), varargin{:});
    h = [sys '/' nombre];
end

function p = pos(c, r)
%POS  Posicion de rejilla [izq arriba der abajo] (arrangeSystem lo reordena luego).
    x = 40 + 120*c;  y = 30 + 70*r;
    p = [x, y, x + 70, y + 40];
end

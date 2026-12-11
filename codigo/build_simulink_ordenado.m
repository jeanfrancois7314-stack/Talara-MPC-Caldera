function build_simulink_ordenado(mdl)
%BUILD_SIMULINK_ORDENADO  Simulink ORDENADO de la caldera Talara con 5 controladores.  *** SIN PROBAR ***
%
%   >> build_simulink_ordenado                    % crea 'talara_sim_ord.slx'
%
%   Diagrama (izquierda -> derecha), 4 bloques de primer nivel con color:
%     [Escenario] -r,qs,eta-> [Controlador] -u-> [Planta] -y-> [Visualizacion]
%                                  ^----------------y---------------+
%   [Escenario]      amarillo   referencias, demanda de vapor y rendimiento del calor
%   [Controlador]    azul       Preproceso + 5 controladores en bloques propios + selector ctrl_sel:
%                               1 PI descentralizado | 2 PI con desacoplador | 3 MPC lineal | 4 MPC no lineal | 5 MPC no lineal adaptativo
%   [Planta]         naranja    Actuadores (retardos + rendimiento del calor) + Caldera no lineal (Astrom-Bell)
%   [Visualizacion]  verde      Scopes y registros (y_log, u_log, r_log, eta_log, etaest_log)
    if nargin < 1 || isempty(mdl), mdl = 'talara_sim_ord'; end
    inicializar_talara;  inicializar_avanzado;
    mo = evalin('base', 'mpc_obj');  nxa = size(mo.Aa, 1);
    if bdIsLoaded(mdl), close_system(mdl, 0); end
    new_system(mdl);
    open_system(mdl);
    set_param(mdl, 'Solver', 'ode4', 'FixedStep', '1', 'StopTime', 'T_sim');
    set_param(mdl, 'PreLoadFcn', 'inicializar_talara; inicializar_avanzado;', ...
        'InitFcn', 'inicializar_talara; inicializar_avanzado;');
    set_param(mdl, 'Description', ['Caldera tipo Talara (Astrom & Bell 2000). ctrl_sel: 1 = PI descentralizado, ' ...
        '2 = PI con desacoplador, 3 = MPC lineal, 4 = MPC no lineal, 5 = MPC no lineal adaptativo.']);

    sub(mdl, 'Escenario',     r_(60, 120, 170, 130), 'yellow');     construir_escenario([mdl '/Escenario']);
    sub(mdl, 'Controlador',   r_(360, 120, 190, 130), 'lightBlue'); construir_controlador([mdl '/Controlador'], nxa);
    sub(mdl, 'Planta',        r_(690, 120, 170, 130), 'orange');    construir_planta([mdl '/Planta']);
    sub(mdl, 'Visualizacion', r_(1020, 90, 190, 200), 'green');     construir_visualizacion([mdl '/Visualizacion']);

    lin(mdl, 'Escenario/1',   'Controlador/2');      % r
    lin(mdl, 'Escenario/2',   'Controlador/3');      % qs medido (anticipacion)
    lin(mdl, 'Escenario/2',   'Planta/2');           % qs real
    lin(mdl, 'Escenario/3',   'Planta/3');           % rendimiento del calor
    lin(mdl, 'Controlador/1', 'Planta/1');           % orden u
    lin(mdl, 'Planta/1',      'Controlador/1');      % y (realimentacion)
    lin(mdl, 'Planta/1',      'Visualizacion/1');
    lin(mdl, 'Escenario/1',   'Visualizacion/2');
    lin(mdl, 'Controlador/1', 'Visualizacion/3');
    lin(mdl, 'Escenario/3',   'Visualizacion/4');
    lin(mdl, 'Controlador/2', 'Visualizacion/5');

    nota(mdl, '1. ESCENARIO: referencias, carga y rendimiento del calor', 40, 60);
    nota(mdl, '2. CONTROLADOR: selector ctrl_sel (1 a 5)', 350, 60);
    nota(mdl, '3. PLANTA: actuadores + caldera no lineal', 690, 60);
    nota(mdl, '4. VISUALIZACION Y REGISTRO', 1020, 40);
    nota(mdl, 'ctrl_sel: 1 PI | 2 PI + desacoplador | 3 MPC lineal | 4 MPC no lineal | 5 MPC no lineal adaptativo', 40, 330);
    save_system(mdl);
    fprintf('Modelo %s.slx creado.\n', mdl);
    revisar_puertos(mdl);
end

% ============================================================== ESCENARIO
function construir_escenario(s)
%  Salidas: 1 r = [nivel_ref; p_ref(MPa)]   2 qs (kg/s)   3 eta (rendimiento del calor)
    blk(s, 'Sources/Step', 'Ref_nivel', r_(40, 30, 60, 30), 'Time', 't_rl', 'Before', '0', 'After', 'rl_step', 'SampleTime', '0');
    blk(s, 'Sources/Step', 'Ref_presion', r_(40, 90, 60, 30), 'Time', 't_rp', 'Before', 'P.p0/1e6', 'After', 'P.p0/1e6 + rp_step', 'SampleTime', '0');
    blk(s, 'Signal Routing/Mux', 'Mux_ref', r_(150, 50, 6, 80), 'Inputs', '2');
    blk(s, 'Sources/Step', 'Carga_qs', r_(40, 170, 60, 30), 'Time', 't_qs', 'Before', 'P.qs0', 'After', 'P.qs0*(1 + qs_step)', 'SampleTime', '0');
    blk(s, 'Sources/Step', 'Rendimiento_calor', r_(40, 250, 60, 30), 'Time', 't_eta', 'Before', '1', 'After', 'eta_final', 'SampleTime', '0');
    outp(s, 'r', 260, 80);
    outp(s, 'qs', 260, 185);
    outp(s, 'eta', 260, 265);
    lin(s, 'Ref_nivel/1', 'Mux_ref/1');
    lin(s, 'Ref_presion/1', 'Mux_ref/2');
    lin(s, 'Mux_ref/1', 'r/1');
    lin(s, 'Carga_qs/1', 'qs/1');
    lin(s, 'Rendimiento_calor/1', 'eta/1');
end

% ============================================================ CONTROLADOR
function construir_controlador(s, nxa)
%  Entradas: 1 y [nivel; p(MPa)]   2 r   3 qs (kg/s)     Salidas: 1 u = [qf; Q] (desviacion)   2 eta estimado
    inp(s, 'y', 60);
    inp(s, 'r', 140);
    inp(s, 'qs', 220);
    sub(s, 'Preproceso', r_(120, 40, 160, 200), 'gray');                          construir_preproceso([s '/Preproceso']);
    sub(s, 'PI_descentralizado', r_(400, 30, 200, 70), 'lightBlue');             construir_pi([s '/PI_descentralizado'], 'Kc_a', 'Ki_a', 'D_a', 'Fu_a');
    sub(s, 'PI_con_desacoplador', r_(400, 130, 200, 70), 'lightBlue');           construir_pi([s '/PI_con_desacoplador'], 'Kc_b', 'Ki_b', 'D_b', 'Fu_b');
    sub(s, 'MPC_lineal', r_(400, 230, 200, 70), 'cyan');                          construir_pred([s '/MPC_lineal'], 'mpc_blk', nxa, sprintf('zeros(%d,1)', nxa));
    sub(s, 'NMPC', r_(400, 330, 200, 70), 'cyan');                                construir_pred([s '/NMPC'], 'nmpc_blk', 8, 'nmpc_obj.xa0');
    sub(s, 'NMPC_adaptativo', r_(400, 430, 200, 70), 'green');                    construir_adaptativo([s '/NMPC_adaptativo']);
    blk(s, 'Sources/Constant', 'Sel', r_(690, 30, 60, 30), 'Value', 'ctrl_sel');
    blk(s, 'Signal Routing/Multiport Switch', 'MPS', r_(720, 110, 40, 260), 'Inputs', '5', 'DataPortOrder', 'One-based contiguous');
    outp(s, 'u', 860, 230);
    outp(s, 'eta_est', 860, 460);
    lin(s, 'y/1', 'Preproceso/1');
    lin(s, 'r/1', 'Preproceso/2');
    lin(s, 'qs/1', 'Preproceso/3');
    lin(s, 'Preproceso/1', 'PI_descentralizado/1');
    lin(s, 'Preproceso/1', 'PI_con_desacoplador/1');
    lin(s, 'Preproceso/1', 'MPC_lineal/1');
    lin(s, 'Preproceso/1', 'NMPC/1');
    lin(s, 'Preproceso/1', 'NMPC_adaptativo/1');
    lin(s, 'Sel/1', 'MPS/1');
    lin(s, 'PI_descentralizado/1', 'MPS/2');
    lin(s, 'PI_con_desacoplador/1', 'MPS/3');
    lin(s, 'MPC_lineal/1', 'MPS/4');
    lin(s, 'NMPC/1', 'MPS/5');
    lin(s, 'NMPC_adaptativo/1', 'MPS/6');
    lin(s, 'MPS/1', 'u/1');
    lin(s, 'NMPC_adaptativo/2', 'eta_est/1');
end

function construir_preproceso(s)
%  Muestrea y pasa a desviaciones. Salida: ent = [ydv (2); rdv (2); dqs (1)]
    inp(s, 'y', 40);
    inp(s, 'r', 120);
    inp(s, 'qs', 200);
    blk(s, 'Discrete/Zero-Order Hold', 'ZOH_y', r_(100, 30, 50, 30), 'SampleTime', 'Ts');
    blk(s, 'Discrete/Zero-Order Hold', 'ZOH_r', r_(100, 110, 50, 30), 'SampleTime', 'Ts');
    blk(s, 'Discrete/Zero-Order Hold', 'ZOH_qs', r_(100, 190, 50, 30), 'SampleTime', 'Ts');
    blk(s, 'Sources/Constant', 'p_nom', r_(180, 0, 60, 24), 'Value', '[0; P.p0/1e6]');
    blk(s, 'Sources/Constant', 'qs_nom', r_(180, 240, 60, 24), 'Value', 'P.qs0');
    blk(s, 'Math Operations/Sum', 'ydv', r_(280, 30, 30, 30), 'Inputs', '+-');
    blk(s, 'Math Operations/Sum', 'rdv', r_(280, 110, 30, 30), 'Inputs', '+-');
    blk(s, 'Math Operations/Sum', 'dqs', r_(280, 190, 30, 30), 'Inputs', '+-');
    blk(s, 'Signal Routing/Mux', 'Mx_ent', r_(380, 40, 6, 180), 'Inputs', '3');
    outp(s, 'ent', 460, 125);
    lin(s, 'y/1', 'ZOH_y/1');
    lin(s, 'r/1', 'ZOH_r/1');
    lin(s, 'qs/1', 'ZOH_qs/1');
    lin(s, 'ZOH_y/1', 'ydv/1');
    lin(s, 'p_nom/1', 'ydv/2');
    lin(s, 'ZOH_r/1', 'rdv/1');
    lin(s, 'p_nom/1', 'rdv/2');
    lin(s, 'ZOH_qs/1', 'dqs/1');
    lin(s, 'qs_nom/1', 'dqs/2');
    lin(s, 'ydv/1', 'Mx_ent/1');
    lin(s, 'rdv/1', 'Mx_ent/2');
    lin(s, 'dqs/1', 'Mx_ent/3');
    lin(s, 'Mx_ent/1', 'ent/1');
end

function construir_pi(s, kc, ki, dd, fu)
%  PI discreto con limites y anti-windup condicional (igual que run_sim.m). Entrada ent, salida u.
    inp(s, 'ent', 120);
    blk(s, 'Signal Routing/Demux', 'Dmx_ent', r_(80, 60, 6, 130), 'Outputs', '[2 2 1]');
    blk(s, 'Math Operations/Sum', 'err', r_(150, 70, 30, 30), 'Inputs', '+-');
    blk(s, 'Math Operations/Gain', 'Kc', r_(250, 40, 50, 30), 'Gain', kc, 'Multiplication', 'Matrix(K*u)');
    blk(s, 'Math Operations/Product', 'Gate', r_(220, 120, 40, 40), 'Inputs', '**');
    blk(s, 'Discrete/Discrete-Time Integrator', 'Int', r_(300, 120, 50, 40), 'SampleTime', 'Ts', 'InitialCondition', '[0;0]');
    blk(s, 'Math Operations/Gain', 'Ki', r_(380, 125, 50, 30), 'Gain', ki, 'Multiplication', 'Matrix(K*u)');
    blk(s, 'Math Operations/Sum', 'Sv', r_(470, 70, 30, 40), 'Inputs', '++');
    blk(s, 'Math Operations/Gain', 'Dd', r_(540, 75, 50, 30), 'Gain', dd, 'Multiplication', 'Matrix(K*u)');
    blk(s, 'Math Operations/Gain', 'Fu', r_(540, 200, 50, 30), 'Gain', fu, 'Multiplication', 'Matrix(K*u)');
    blk(s, 'Math Operations/Sum', 'Su', r_(640, 100, 30, 40), 'Inputs', '++');
    blk(s, 'Signal Routing/Mux', 'Mx_lim', r_(710, 90, 6, 60), 'Inputs', '2');
    blk(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Lim', r_(770, 100, 90, 40), 'MATLABFcn', 'limitar_blk', 'OutputDimensions', '3', 'OutputSignalType', 'real');
    blk(s, 'Signal Routing/Demux', 'Dmx_lim', r_(900, 90, 6, 60), 'Outputs', '[2 1]');
    blk(s, 'Discrete/Unit Delay', 'z_u', r_(770, 220, 50, 30), 'SampleTime', 'Ts', 'InitialCondition', '[0;0]');
    blk(s, 'Sources/Constant', 'Uno', r_(120, 250, 40, 24), 'Value', '1');
    blk(s, 'Math Operations/Sum', 'Uno_menos', r_(200, 245, 30, 30), 'Inputs', '+-');
    outp(s, 'u', 980, 100);
    lin(s, 'ent/1', 'Dmx_ent/1');
    lin(s, 'Dmx_ent/1', 'err/2');
    lin(s, 'Dmx_ent/2', 'err/1');
    lin(s, 'Dmx_ent/3', 'Fu/1');
    lin(s, 'err/1', 'Kc/1');
    lin(s, 'err/1', 'Gate/1');
    lin(s, 'Uno/1', 'Uno_menos/1');
    lin(s, 'Dmx_lim/2', 'Uno_menos/2');
    lin(s, 'Uno_menos/1', 'Gate/2');
    lin(s, 'Gate/1', 'Int/1');
    lin(s, 'Int/1', 'Ki/1');
    lin(s, 'Kc/1', 'Sv/1');
    lin(s, 'Ki/1', 'Sv/2');
    lin(s, 'Sv/1', 'Dd/1');
    lin(s, 'Dd/1', 'Su/1');
    lin(s, 'Fu/1', 'Su/2');
    lin(s, 'Su/1', 'Mx_lim/1');
    lin(s, 'z_u/1', 'Mx_lim/2');
    lin(s, 'Mx_lim/1', 'Lim/1');
    lin(s, 'Lim/1', 'Dmx_lim/1');
    lin(s, 'Dmx_lim/1', 'z_u/1');
    lin(s, 'Dmx_lim/1', 'u/1');
end

function construir_pred(s, fcn, nest, ic)
%  Controlador predictivo con estado externo (Unit Delay). Entrada ent, salida u.
%  fcn recibe [xa; u_previo; ydv; rdv; dqs] y devuelve [u; xa_siguiente].
    inp(s, 'ent', 150);
    blk(s, 'Signal Routing/Demux', 'Dmx_ent', r_(80, 90, 6, 130), 'Outputs', '[2 2 1]');
    blk(s, 'Discrete/Unit Delay', 'z_xa', r_(200, 260, 60, 30), 'SampleTime', 'Ts', 'InitialCondition', ic);
    blk(s, 'Discrete/Unit Delay', 'z_um', r_(200, 320, 60, 30), 'SampleTime', 'Ts', 'InitialCondition', '[0;0]');
    blk(s, 'Signal Routing/Mux', 'Mx', r_(330, 80, 6, 200), 'Inputs', '5');
    blk(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Paso', r_(420, 150, 110, 50), 'MATLABFcn', fcn, 'OutputDimensions', sprintf('%d', nest + 2), 'OutputSignalType', 'real');
    blk(s, 'Signal Routing/Demux', 'Dmx_out', r_(580, 130, 6, 90), 'Outputs', sprintf('[2 %d]', nest));
    outp(s, 'u', 680, 160);
    lin(s, 'ent/1', 'Dmx_ent/1');
    lin(s, 'z_xa/1', 'Mx/1');
    lin(s, 'z_um/1', 'Mx/2');
    lin(s, 'Dmx_ent/1', 'Mx/3');
    lin(s, 'Dmx_ent/2', 'Mx/4');
    lin(s, 'Dmx_ent/3', 'Mx/5');
    lin(s, 'Mx/1', 'Paso/1');
    lin(s, 'Paso/1', 'Dmx_out/1');
    lin(s, 'Dmx_out/1', 'z_um/1');
    lin(s, 'Dmx_out/2', 'z_xa/1');
    lin(s, 'Dmx_out/1', 'u/1');
end

function construir_adaptativo(s)
%  NMPC adaptativo: estado s de 156 elementos (z, d_y, theta, covarianza). Salidas: 1 u   2 eta estimado
    inp(s, 'ent', 150);
    blk(s, 'Signal Routing/Demux', 'Dmx_ent', r_(80, 90, 6, 130), 'Outputs', '[2 2 1]');
    blk(s, 'Discrete/Unit Delay', 'z_s', r_(200, 260, 60, 30), 'SampleTime', 'Ts', 'InitialCondition', 'anmpc_obj.s0');
    blk(s, 'Discrete/Unit Delay', 'z_um', r_(200, 320, 60, 30), 'SampleTime', 'Ts', 'InitialCondition', '[0;0]');
    blk(s, 'Signal Routing/Mux', 'Mx', r_(330, 80, 6, 200), 'Inputs', '5');
    blk(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Paso', r_(420, 150, 110, 50), 'MATLABFcn', 'anmpc_blk', 'OutputDimensions', '159', 'OutputSignalType', 'real');
    blk(s, 'Signal Routing/Demux', 'Dmx_out', r_(580, 120, 6, 110), 'Outputs', '[2 156 1]');
    outp(s, 'u', 680, 140);
    outp(s, 'eta_est', 680, 200);
    lin(s, 'ent/1', 'Dmx_ent/1');
    lin(s, 'z_s/1', 'Mx/1');
    lin(s, 'z_um/1', 'Mx/2');
    lin(s, 'Dmx_ent/1', 'Mx/3');
    lin(s, 'Dmx_ent/2', 'Mx/4');
    lin(s, 'Dmx_ent/3', 'Mx/5');
    lin(s, 'Mx/1', 'Paso/1');
    lin(s, 'Paso/1', 'Dmx_out/1');
    lin(s, 'Dmx_out/1', 'z_um/1');
    lin(s, 'Dmx_out/2', 'z_s/1');
    lin(s, 'Dmx_out/1', 'u/1');
    lin(s, 'Dmx_out/3', 'eta_est/1');
end

% ================================================================== PLANTA
function construir_planta(s)
%  Entradas: 1 u_cmd = [qf; Q] (desviacion)   2 qs (kg/s)   3 eta (rendimiento del calor)   Salida: y
    inp(s, 'u_cmd', 40);
    inp(s, 'qs', 140);
    inp(s, 'eta', 220);
    sub(s, 'Actuadores', r_(160, 20, 190, 90), 'orange');                      construir_actuadores([s '/Actuadores']);
    sub(s, 'Caldera_no_lineal', r_(460, 20, 190, 90), 'orange');               construir_caldera([s '/Caldera_no_lineal']);
    outp(s, 'y', 760, 60);
    lin(s, 'u_cmd/1', 'Actuadores/1');
    lin(s, 'eta/1', 'Actuadores/2');
    lin(s, 'Actuadores/1', 'Caldera_no_lineal/1');
    lin(s, 'qs/1', 'Caldera_no_lineal/2');
    lin(s, 'Caldera_no_lineal/1', 'y/1');
end

function construir_actuadores(s)
%  Retardos de primer orden (tauF, tauQ), suma del equilibrio y rendimiento del calor.  Salida u_abs = [qf; eta*Q]
    inp(s, 'u_cmd', 60);
    inp(s, 'eta', 260);
    blk(s, 'Signal Routing/Demux', 'Dmx_u', r_(80, 40, 6, 60), 'Outputs', '2');
    blk(s, 'Continuous/Transfer Fcn', 'Act_qf', r_(150, 20, 70, 30), 'Numerator', '1', 'Denominator', '[P.tauF 1]');
    blk(s, 'Continuous/Transfer Fcn', 'Act_Q', r_(150, 90, 70, 30), 'Numerator', '1', 'Denominator', '[P.tauQ 1]');
    blk(s, 'Signal Routing/Mux', 'Mx_ua', r_(260, 40, 6, 60), 'Inputs', '2');
    blk(s, 'Sources/Constant', 'u0_nom', r_(260, 130, 60, 24), 'Value', 'u0(1:2)');
    blk(s, 'Math Operations/Sum', 'Sum_u0', r_(340, 60, 30, 40), 'Inputs', '++');
    blk(s, 'Signal Routing/Demux', 'Dmx_abs', r_(410, 60, 6, 40), 'Outputs', '2');
    blk(s, 'Math Operations/Product', 'Q_eff', r_(480, 100, 40, 40), 'Inputs', '**');
    blk(s, 'Signal Routing/Mux', 'Mx_out', r_(580, 60, 6, 60), 'Inputs', '2');
    outp(s, 'u_abs', 670, 90);
    lin(s, 'u_cmd/1', 'Dmx_u/1');
    lin(s, 'Dmx_u/1', 'Act_qf/1');
    lin(s, 'Dmx_u/2', 'Act_Q/1');
    lin(s, 'Act_qf/1', 'Mx_ua/1');
    lin(s, 'Act_Q/1', 'Mx_ua/2');
    lin(s, 'Mx_ua/1', 'Sum_u0/1');
    lin(s, 'u0_nom/1', 'Sum_u0/2');
    lin(s, 'Sum_u0/1', 'Dmx_abs/1');
    lin(s, 'Dmx_abs/1', 'Mx_out/1');
    lin(s, 'Dmx_abs/2', 'Q_eff/1');
    lin(s, 'eta/1', 'Q_eff/2');
    lin(s, 'Q_eff/1', 'Mx_out/2');
    lin(s, 'Mx_out/1', 'u_abs/1');
end

function construir_caldera(s)
%  Modelo no lineal de 4 estados (Astrom-Bell): Integrator + funciones MATLAB.  Salida y = [nivel; p(MPa)]
    inp(s, 'u_abs', 60);
    inp(s, 'qs', 140);
    blk(s, 'Signal Routing/Mux', 'Mx_in', r_(210, 40, 6, 120), 'Inputs', '3');
    blk(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Caldera_dx', r_(290, 70, 110, 40), 'MATLABFcn', 'boiler_deriv_blk', 'OutputDimensions', '4', 'OutputSignalType', 'real');
    blk(s, 'Continuous/Integrator', 'Estados_x', r_(450, 70, 50, 40), 'InitialCondition', 'x0');
    blk(s, 'User-Defined Functions/Interpreted MATLAB Function', 'Salidas_y', r_(550, 70, 110, 40), 'MATLABFcn', 'boiler_out_blk', 'OutputDimensions', '2', 'OutputSignalType', 'real');
    outp(s, 'y', 740, 80);
    lin(s, 'Estados_x/1', 'Mx_in/1');
    lin(s, 'u_abs/1', 'Mx_in/2');
    lin(s, 'qs/1', 'Mx_in/3');
    lin(s, 'Mx_in/1', 'Caldera_dx/1');
    lin(s, 'Caldera_dx/1', 'Estados_x/1');
    lin(s, 'Estados_x/1', 'Salidas_y/1');
    lin(s, 'Salidas_y/1', 'y/1');
end

% ======================================================== VISUALIZACION
function construir_visualizacion(s)
%  Entradas: 1 y   2 r   3 u   4 eta real   5 eta estimado
    inp(s, 'y', 40);
    inp(s, 'r', 100);
    inp(s, 'u', 180);
    inp(s, 'eta', 250);
    inp(s, 'eta_est', 310);
    blk(s, 'Signal Routing/Demux', 'Dmx_y', r_(120, 30, 6, 50), 'Outputs', '2');
    blk(s, 'Signal Routing/Demux', 'Dmx_r', r_(120, 100, 6, 50), 'Outputs', '2');
    blk(s, 'Sinks/Scope', 'Scope_nivel', r_(240, 20, 50, 50), 'NumInputPorts', '2');
    blk(s, 'Sinks/Scope', 'Scope_presion', r_(240, 90, 50, 50), 'NumInputPorts', '2');
    blk(s, 'Sinks/Scope', 'Scope_ordenes', r_(240, 170, 50, 40));
    blk(s, 'Sinks/Scope', 'Scope_eta', r_(240, 240, 50, 50), 'NumInputPorts', '2');
    blk(s, 'Sinks/To Workspace', 'Log_y', r_(380, 20, 70, 24), 'VariableName', 'y_log', 'SaveFormat', 'Array', 'SampleTime', 'Ts');
    blk(s, 'Sinks/To Workspace', 'Log_r', r_(380, 70, 70, 24), 'VariableName', 'r_log', 'SaveFormat', 'Array', 'SampleTime', 'Ts');
    blk(s, 'Sinks/To Workspace', 'Log_u', r_(380, 120, 70, 24), 'VariableName', 'u_log', 'SaveFormat', 'Array', 'SampleTime', 'Ts');
    blk(s, 'Sinks/To Workspace', 'Log_eta', r_(380, 170, 70, 24), 'VariableName', 'eta_log', 'SaveFormat', 'Array', 'SampleTime', 'Ts');
    blk(s, 'Sinks/To Workspace', 'Log_etaest', r_(380, 220, 70, 24), 'VariableName', 'etaest_log', 'SaveFormat', 'Array', 'SampleTime', 'Ts');
    lin(s, 'y/1', 'Dmx_y/1');
    lin(s, 'r/1', 'Dmx_r/1');
    lin(s, 'Dmx_y/1', 'Scope_nivel/1');
    lin(s, 'Dmx_r/1', 'Scope_nivel/2');
    lin(s, 'Dmx_y/2', 'Scope_presion/1');
    lin(s, 'Dmx_r/2', 'Scope_presion/2');
    lin(s, 'u/1', 'Scope_ordenes/1');
    lin(s, 'eta/1', 'Scope_eta/1');
    lin(s, 'eta_est/1', 'Scope_eta/2');
    lin(s, 'y/1', 'Log_y/1');
    lin(s, 'r/1', 'Log_r/1');
    lin(s, 'u/1', 'Log_u/1');
    lin(s, 'eta/1', 'Log_eta/1');
    lin(s, 'eta_est/1', 'Log_etaest/1');
end

% ================================================================ UTILES
function p = r_(x, y, w, h)
    p = [x, y, x + w, y + h];
end

function blk(s, tipo, nombre, pos, varargin)
    add_block(['simulink/' tipo], [s '/' nombre], 'Position', pos, varargin{:});
end

function inp(s, nombre, y)
    add_block('built-in/Inport', [s '/' nombre], 'Position', [20, y, 50, y + 14]);
end

function outp(s, nombre, x, y)
    add_block('built-in/Outport', [s '/' nombre], 'Position', [x, y, x + 30, y + 14]);
end

function sub(s, nombre, pos, color)
    add_block('built-in/Subsystem', [s '/' nombre], 'Position', pos);
    Simulink.SubSystem.deleteContents([s '/' nombre]);
    try, set_param([s '/' nombre], 'BackgroundColor', color); catch, end
end

function lin(s, a, b)
    try
        add_line(s, a, b, 'autorouting', 'smart');
    catch
        add_line(s, a, b);
    end
end

function nota(s, texto, x, y)
    try
        an = Simulink.Annotation(s, texto);
        an.Position = [x, y];
        an.FontSize = 12;
    catch
    end
end

function revisar_puertos(mdl)
%  Avisa de puertos de entrada/salida sin conectar en todo el modelo.
    bl = find_system(mdl, 'Type', 'Block');
    sueltos = 0;
    for i = 1:numel(bl)
        try
            ph = get_param(bl{i}, 'PortHandles');
        catch
            continue
        end
        for k = 1:numel(ph.Inport)
            if get_param(ph.Inport(k), 'Line') < 0
                fprintf('  PUERTO DE ENTRADA SIN CONECTAR: %s (entrada %d)\n', bl{i}, k);  sueltos = sueltos + 1;
            end
        end
        for k = 1:numel(ph.Outport)
            if get_param(ph.Outport(k), 'Line') < 0
                fprintf('  puerto de salida sin usar: %s (salida %d)\n', bl{i}, k);  sueltos = sueltos + 1;
            end
        end
    end
    fprintf('Revision del cableado: %d bloques, %d puertos sueltos.\n', numel(bl), sueltos);
end

function correr_final(modo)
%CORRER_FINAL  Corre TODO el proyecto de una vez y deja un solo zip para enviar.
%   >> bdclose all; clear all; clear functions; correr_final
%   >> correr_final('reanudar')   % si se corto: salta los pasos que ya terminaron
%
%   - Figuras en fondo CLARO (no negras).
%   - Los avisos de "fuera de rango" de las tablas de vapor se silencian (llenaban los logs).
%   - Cada paso va en try/catch: si uno falla, el error queda escrito y sigue con el siguiente.
%   - Al final crea RESULTADOS_FINAL.zip en esta carpeta: ESE es el unico archivo que hay que enviar.
%   Requiere en esta carpeta los archivos de v7 + demo_didactica.m + estudio_pi2dof.m.
    reanudar = nargin > 0 && ischar(modo) && strcmpi(modo, 'reanudar');
    raiz = fileparts(mfilename('fullpath'));  cd(raiz);  addpath(raiz);
    out  = fullfile(raiz, 'resultados');
    if ~reanudar && exist(out, 'dir')
        movefile(out, [out '_anterior_' datestr(now, 'yyyymmdd_HHMMSS')]);
    end
    if ~exist(out, 'dir'), mkdir(out); end
    try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end
    ws = warning('off', 'all');

    pasos = {
      '00_info',               'disp(version); ver; P = talara_params(); disp(P); disp(datestr(now))'
      '01_lazo_abierto',       'analisis_lazo_abierto'
      '02_validacion_paper',   'validar_paper'
      '03_didactica',          'demo_didactica'
      '04_mpc_explicito_plc',  'estudio_mpc_plc'
      '05_pi_2dof',            'estudio_pi2dof'
      '06_main_talara',        'main_talara'
      '07_verifica_bloques',   'verifica_bloques'
      '08_simulink_esc1',      'correr_simulink(1)'
      '08_simulink_esc2',      'correr_simulink(2)'
      '08_simulink_esc3',      'correr_simulink(3)'
      '08_simulink_esc4',      'correr_simulink(4)'
      '09_horizontes_esc1',    'estudio_horizontes(1)'
      '09_horizontes_esc3',    'estudio_horizontes(3)'
      '10_robustez_esc3',      'estudio_robustez(3)'
      '10_robustez_esc1',      'estudio_robustez(1)'
      '11_nmpc',               'estudio_nmpc'
      '12_ruido_esc3',         'estudio_ruido(3,3)'
      '13_adaptativo',         'estudio_adaptativo' };
    n = size(pasos, 1);  tglobal = tic;
    fprintf('\n##### CORRER_FINAL: %d pasos. Cada linea [k/%d] indica el avance. #####\n', n, n);
    for k = 1:n
        nombre = pasos{k, 1};  cmd = pasos{k, 2};
        logf = fullfile(out, [nombre '.txt']);
        if reanudar && exist(logf, 'file') && contains(fileread(logf), '<<<')
            fprintf('[%d/%d] %s: ya estaba terminado, se salta.\n', k, n, nombre);  continue
        end
        fprintf('[%d/%d] %s ... (transcurrido %.1f min)\n', k, n, nombre, toc(tglobal)/60);
        paso(out, nombre, cmd);
    end

    % ---- recoger archivos generados y el codigo usado ------------------------------------
    cd(raiz);
    pat = {'estudio_*.mat', 'resultados_talara.mat', 'fig_escenario*.png', 'talara_sim.slx', 'talara_datos.mat'};
    for i = 1:numel(pat)
        d = dir(fullfile(raiz, pat{i}));
        for j = 1:numel(d), try, copyfile(fullfile(raiz, d(j).name), out); catch, end, end
    end
    cod = fullfile(out, 'codigo_actual');  if ~exist(cod, 'dir'), mkdir(cod); end
    d = dir(fullfile(raiz, '*.m'));
    for j = 1:numel(d), try, copyfile(fullfile(raiz, d(j).name), cod); catch, end, end
    warning(ws);
    fprintf('\n##### TODOS LOS PASOS TERMINADOS en %.1f min #####\n', toc(tglobal)/60);
    try
        zip(fullfile(raiz, 'RESULTADOS_FINAL.zip'), out);
        fprintf('=== LISTO. Envia este unico archivo: %s\n', fullfile(raiz, 'RESULTADOS_FINAL.zip'));
    catch ME
        fprintf('No se pudo crear el zip (%s). Comprime a mano la carpeta: %s\n', ME.message, out);
    end
end

function paso(out, nombre, cmd)
    logf = fullfile(out, [nombre '.txt']);
    if exist(logf, 'file'), delete(logf); end
    diary(logf);  t0 = tic;
    fprintf('>>> %s\n', nombre);
    try
        evalin('base', cmd);
    catch ME
        fprintf('*** ERROR en %s ***\n%s\n', nombre, ME.message);
        for s = 1:numel(ME.stack)
            fprintf('   en %s (linea %d)\n', ME.stack(s).name, ME.stack(s).line);
        end
    end
    fprintf('<<< %s terminado en %.1f s\n', nombre, toc(t0));
    diary off;
    fh = findall(0, 'Type', 'figure');
    for i = 1:numel(fh)
        try, theme(fh(i), 'light'); catch, end
        try, set(fh(i), 'Color', 'w'); catch, end
        drawnow;
        arch = fullfile(out, sprintf('%s_fig%d.png', nombre, i));
        try
            exportgraphics(fh(i), arch, 'Resolution', 110);
        catch
            try, print(fh(i), '-dpng', '-r100', arch); catch, end
        end
    end
    close all force;
end

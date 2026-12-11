function exportar_mpc_plc(ex, W, carpeta)
%EXPORTAR_MPC_PLC  Escribe las matrices (texto plano) y el algoritmo por ciclo.
    if ~exist(carpeta, 'dir'), mkdir(carpeta); end
    fid = fopen(fullfile(carpeta, 'MPC_PLC_matrices.txt'), 'w');
    fprintf(fid, '%% Matrices del MPC explicito. Ts = %g s. Una fila por linea. n = %d estados (+2 de disturbio).\n', ex.Ts, ex.n);
    nom = {'Kr','Kx','Ku','Kq','Lc','Ca','Aa','Bau','Baq','umin','umax','dumax'};
    nelem = 0;
    for i = 1:numel(nom)
        A = double(ex.(nom{i}));  nelem = nelem + numel(A);
        fprintf(fid, '\n%s  [%d x %d]\n', nom{i}, size(A, 1), size(A, 2));
        for r = 1:size(A, 1), fprintf(fid, '%.15g ', A(r, :)); fprintf(fid, '\n'); end
    end
    fprintf(fid, '\n%% Equilibrio (valores ABSOLUTOS para reconstruir las ordenes)\n');
    fprintf(fid, 'qf0 [kg/s] = %.10g\nQ0  [MW]   = %.10g\nqs_nom [kg/s] = %.10g\np0  [MPa]  = %.10g\n', ...
        W.u0(1), W.u0(2), W.u0(3), W.P.p0/1e6);
    fclose(fid);
    save(fullfile(carpeta, 'mpc_plc.mat'), 'ex');

    n2 = ex.n + 2;
    mac = 2*n2 + n2*2 + 2*2 + 2*ex.n + 2*2 + 2 + n2*n2 + n2*2 + n2;
    fid = fopen(fullfile(carpeta, 'MPC_PLC_algoritmo.md'), 'w');
    fprintf(fid, '# MPC multivariable explicito - algoritmo por ciclo\n\n');
    fprintf(fid, 'Modelo: Astrom-Bell (2000), Ec. 24-26, linealizado en el punto nominal (caldera Talara, parametros supuestos).\n');
    fprintf(fid, 'Periodo de ciclo: Ts = %g s.  P = %d, M = %d.\n\n', ex.Ts, ex.P, ex.M);
    fprintf(fid, '## Variables (todas en DESVIACION respecto al equilibrio)\n');
    fprintf(fid, '- y  = [nivel - nivel_nom (m) ; presion (MPa) - p0]\n- r  = [ref_nivel (m) ; ref_presion (MPa) - p0]\n');
    fprintf(fid, '- d  = qs - qs_nom (kg/s)   (vapor medido; anticipacion)\n');
    fprintf(fid, '- uprev = [qf - qf0 ; Q - Q0] aplicado en el ciclo anterior (kg/s ; MW)\n');
    fprintf(fid, '- xa = estado del observador, vector de %d (inicia en 0)\n\n', n2);
    fprintf(fid, '## Cada ciclo (en este orden)\n```\n');
    fprintf(fid, '1) xa  = xa + Lc*(y - Ca*xa)\n');
    fprintf(fid, '2) x = xa(1..%d);  dy = xa(%d..%d)\n', ex.n, ex.n+1, n2);
    fprintf(fid, '3) du = Kr*(r - dy) - Kx*x - Ku*uprev - Kq*d\n');
    fprintf(fid, '4) u  = uprev + du\n   u  = MIN(MAX(u, uprev - dumax), uprev + dumax)     (velocidad)\n   u  = MIN(MAX(u, umin), umax)                         (rango)\n');
    fprintf(fid, '5) xa  = Aa*xa + Bau*u + Baq*d          (usa la u APLICADA: anti-windup)\n');
    fprintf(fid, '6) qf_cmd = qf0 + u(1) ;  Q_cmd = Q0 + u(2) ;  uprev = u\n```\n\n');
    fprintf(fid, '## Costo y memoria\n- ~%d multiplicaciones-acumulaciones por ciclo; %d constantes REAL.\n', mac, nelem);
    fprintf(fid, '- Sin inversion de matrices ni optimizador en linea. Usar LREAL (o REAL, validado en single).\n\n');
    fprintf(fid, '## Arranque / manual-automatico\n- Al pasar a automatico: uprev = (orden actual - u0); xa = 0 (el observador converge en pocos ciclos).\n');
    fprintf(fid, '- Si falla un sensor o se pasa a manual: congelar xa, mantener uprev = orden real.\n');
    fclose(fid);
    fprintf('Exportado en: %s\n', carpeta);
end

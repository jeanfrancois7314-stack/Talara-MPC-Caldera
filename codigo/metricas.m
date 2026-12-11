function M = metricas(R, t0, tolx)
%METRICAS  Indices de desempeno de una simulacion con perturbacion en t0.
%
%   M = metricas(R, t0, tolx)   tolx = [tol_nivel (m), tol_presion (MPa)]
%
%   Para cada salida i (1 = nivel, 2 = presion):
%     sobrepaso  [%]  maximo exceso sobre la referencia final, respecto al
%                     tamano del escalon de referencia (NaN si no hay escalon)
%     emax            maximo |error| tras t0               [m | MPa]
%     iae, ise        integrales del error                [m*s, m^2*s | ...]
%     tset      [s]   tiempo (desde t0) tras el cual |error| <= tolx(i)
%                     de forma permanente (Inf si no se alcanza)

    idx = R.t >= t0;
    t   = R.t(idx);  dt = R.t(2) - R.t(1);
    E   = R.r(idx,:) - R.y(idx,:);
    M.emax = max(abs(E), [], 1);
    M.iae  = sum(abs(E), 1)*dt;
    M.ise  = sum(E.^2, 1)*dt;
    M.tset = zeros(1,2);  M.sobrepaso = nan(1,2);
    for i = 1:2
        fuera = find(abs(E(:,i)) > tolx(i), 1, 'last');
        if isempty(fuera),            M.tset(i) = 0;
        elseif fuera == numel(t),     M.tset(i) = Inf;
        else                          M.tset(i) = t(fuera+1) - t0;
        end
        r0 = R.r(find(~idx, 1, 'last'), i);   r1 = R.r(end, i);
        paso = r1 - r0;
        if abs(paso) > 1e-9
            M.sobrepaso(i) = max(0, max((R.y(idx,i) - r1)*sign(paso)))/abs(paso)*100;
        end
    end
end

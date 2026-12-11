function y = boiler_out_blk(x)
%BOILER_OUT_BLK  Salidas medidas  y = [nivel desviacion (m); presion (MPa)]
%   x = [V_wt; p; alpha_r; V_sd]
    persistent P
    if isempty(P), P = evalin('base', 'P'); end
    [~, a] = boiler_core(x(1:4), 0, 0, 0, P);
    y = [a.l; x(2)/1e6];
end

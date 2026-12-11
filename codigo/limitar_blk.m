function out = limitar_blk(u)
%LIMITAR_BLK  Limites de rango y velocidad de los actuadores (para los PID).
%   u = [u_sin_limitar (2); u_previo (2)]   ->   out = [u (2); saturado (1)]
%   'saturado' = 1 si el limite modifico la orden (se usa para la integracion
%   condicional anti-windup, igual que run_sim.m).
    persistent lim
    if isempty(lim), lim = evalin('base', 'lim_obj'); end
    us = u(1:2);  up = u(3:4);
    uu = min(max(us, up - lim.dumax(:)), up + lim.dumax(:));
    uu = min(max(uu, lim.umin(:)), lim.umax(:));
    out = [uu; double(any(abs(uu - us) > 1e-9))];
end

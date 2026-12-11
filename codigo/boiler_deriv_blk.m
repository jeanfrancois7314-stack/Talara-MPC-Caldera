function dx = boiler_deriv_blk(u)
%BOILER_DERIV_BLK  Derivadas de estado para el bloque "Interpreted MATLAB Function".
%   u = [x(1:4); qf (kg/s); Q (MW); qs (kg/s)]   ->   dx (4x1)
%   P se lee una vez del workspace base. Si cambias P: >> clear functions
    persistent P
    if isempty(P), P = evalin('base', 'P'); end
    dx = boiler_core(u(1:4), u(5), u(6)*1e6, u(7), P);
end

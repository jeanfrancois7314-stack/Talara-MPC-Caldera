function [u, xa_next] = mpc_explicit_step(ex, xa_prior, y, r, d, uprev)
%MPC_EXPLICIT_STEP  Un ciclo del MPC explicito. Es EXACTAMENTE lo que ejecutaria el PLC.
%   y, r : [nivel (m); presion (MPa)] en desviacion       d : qs - qs_nom [kg/s]
%   uprev: [qf; Q] aplicado en el ciclo anterior, en desviacion [kg/s; MW]
%   u    : orden aplicada (limitada), double;  xa_next en la clase de ex (double/single)
    cl = ex.clase;
    y = cast(y, cl);  r = cast(r, cl);  d = cast(d, cl);
    uprev = cast(uprev, cl);  xa_prior = cast(xa_prior, cl);
    n = ex.n;
    % 1) correccion del observador con la medicion
    xa = xa_prior + ex.Lc*(y - ex.Ca*xa_prior);
    x  = xa(1:n);  dy = xa(n+1:end);
    % 2) ley de control
    du = ex.Kr*(r - dy) - ex.Kx*x - ex.Ku*uprev - ex.Kq*d;
    uc = uprev + du;
    % 3) limites de velocidad y de rango
    uc = min(max(uc, uprev - ex.dumax), uprev + ex.dumax);
    uc = min(max(uc, ex.umin), ex.umax);
    % 4) prediccion del observador con la accion aplicada
    xa_next = ex.Aa*xa + ex.Bau*uc + ex.Baq*d;
    u = double(uc);
end

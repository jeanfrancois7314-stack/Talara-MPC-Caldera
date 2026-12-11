function dz = plant_ode(z, ucmd, qs, P)
%PLANT_ODE  Caldera (4 estados) + dinamica de actuadores = 6 estados.
%
%   z    = [V_wt; p; alpha_r; V_sd; Qa; qfa]    (Qa en MW, qfa en kg/s)
%   ucmd = [qf_cmd (kg/s); Q_cmd (MW)]          ordenes de los actuadores
%   qs   = flujo de vapor (perturbacion de carga, kg/s)
%
%   Actuadores (no estan en el paper): primer orden
%       dQa/dt  = (Q_cmd  - Qa )/tauQ   (combustible -> calor a risers)
%       dqfa/dt = (qf_cmd - qfa)/tauF   (valvula de agua de alimentacion)

    dx    = boiler_core(z(1:4), z(6), z(5)*1e6, qs, P);
    dQa   = (ucmd(2) - z(5))/P.tauQ;
    dqfa  = (ucmd(1) - z(6))/P.tauF;
    dz    = [dx; dQa; dqfa];
end

function [x0, u0] = boiler_equilibrium(P, qs, p)
%BOILER_EQUILIBRIUM  Estado estacionario para un flujo de vapor qs y presion p.
%   (Sec. 4.8 del paper)  Se especifican qs y p; entonces
%       qf = qs,   Q = qs*hs - qf*hf,   Q = alpha_r*hc*qdc(alpha_r),
%       V_sd = V0 - Td*(hw-hf)*qf/(rho_s*hc)
%   y V_wt se elige para que el nivel sea el de referencia (l = 0).
%
%   x0 = [V_wt; p; alpha_r; V_sd]      (SI)
%   u0 = [qf (kg/s); Q (MW); qs (kg/s)]

    if nargin < 2, qs = P.qs0; end
    if nargin < 3, p  = P.p0;  end

    S  = steam_props(p);
    hc = S.h_s - S.h_w;
    qf = qs;
    Q  = qs*S.h_s - qf*P.hf;                         % [W]

    % calidad de vapor de equilibrio
    fun = @(a) Q - a*hc*sqrt(2*S.rho_w*P.Adc*(S.rho_w-S.rho_s)*P.g ...
                             *abar_eq(a, S)*P.Vr/P.k);
    ar  = fzero(fun, [1e-4, 0.6]);
    av  = abar_eq(ar, S);

    Vsd = P.V0sd - P.Td*(S.h_w - P.hf)/(S.rho_s*hc)*qf;
    Vwt = P.Ad*P.lref - Vsd + P.Vdc + (1-av)*P.Vr;   % l = 0

    x0 = [Vwt; p; ar; Vsd];
    u0 = [qf; Q/1e6; qs];
end

function av = abar_eq(ar, S)
    rs = S.rho_s;  rw = S.rho_w;
    av = rw/(rw-rs)*(1 - rs/((rw-rs)*ar)*log(1 + (rw-rs)/rs*ar));
end

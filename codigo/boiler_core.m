function [dx, aux] = boiler_core(x, qf, Q, qs, P)
%BOILER_CORE  Modelo no lineal de 4 estados de Astrom & Bell (2000), Ec. (24).
%
%   Estados  x = [V_wt; p; alpha_r; V_sd]
%       V_wt     volumen total de agua en el sistema          [m3]
%       p        presion del domo                             [Pa]
%       alpha_r  calidad (fraccion masica) de vapor, salida risers [-]
%       V_sd     volumen de vapor bajo el nivel en el domo    [m3]
%   Entradas  qf (agua de alimentacion, kg/s), Q (calor a risers, W),
%             qs (flujo de vapor, kg/s)
%
%   El sistema es  E(x) * dx = g(x,u)  con E triangular inferior (Ec. 24-25).
%   aux: variables algebraicas utiles (nivel, flujos, etc.).

    Vwt = x(1);  p = x(2);  ar = x(3);  Vsd = x(4);

    S  = steam_props(p);
    rs = S.rho_s;  rw = S.rho_w;  hs = S.h_s;  hw = S.h_w;
    hc = hs - hw;                         % entalpia de condensacion
    [av, dav_dp, dav_dar] = abar_derivs(ar, S);

    Vr = P.Vr;  Vt = P.Vt;  b = P.beta;
    Vst = Vt - Vwt;                       % Ec. (4)
    Vwd = Vwt - P.Vdc - (1-av)*Vr;        % Ec. (19)

    % ---- coeficientes e_ij  (Ec. 25) -------------------------------------
    e11 = rw - rs;
    e12 = Vwt*S.drho_w + Vst*S.drho_s;
    e21 = rw*hw - rs*hs;
    e22 = Vwt*(hw*S.drho_w + rw*S.dh_w) + Vst*(hs*S.drho_s + rs*S.dh_s) ...
          - Vt + P.mt*P.Cp*S.dt_s;

    e32 = ( (rw*S.dh_w - ar*hc*S.drho_w)*(1-av) ...
          + ((1-ar)*hc*S.drho_s + rs*S.dh_s)*av )*Vr ...
          + (rs + (rw-rs)*ar)*hc*Vr*dav_dp - Vr + P.mr*P.Cp*S.dt_s;
    e33 = ((1-ar)*rs + ar*rw)*hc*Vr*dav_dar;

    e42 = Vsd*S.drho_s ...
          + (rs*Vsd*S.dh_s + rw*Vwd*S.dh_w - Vsd - Vwd + P.md*P.Cp*S.dt_s)/hc ...
          + ar*(1+b)*Vr*(av*S.drho_s + (1-av)*S.drho_w + (rs-rw)*dav_dp);
    e43 = ar*(1+b)*(rs-rw)*Vr*dav_dar;
    e44 = rs;

    E = [e11 e12 0   0;
         e21 e22 0   0;
         0   e32 e33 0;
         0   e42 e43 e44];

    % ---- lado derecho  (Ec. 24, 15) --------------------------------------
    qdc = sqrt(2*rw*P.Adc*(rw-rs)*P.g*av*Vr/P.k);      % Ec. (15)
    g = [ qf - qs;
          Q + qf*P.hf - qs*hs;
          Q - ar*hc*qdc;
          rs/P.Td*(P.V0sd - Vsd) + (P.hf - hw)/hc*qf ];

    dx = E \ g;

    if nargout > 1
        % flujo de salida de risers, Ec. (22)
        qr = qdc - Vr*( (av*S.drho_s + (1-av)*S.drho_w + (rs-rw)*dav_dp)*dx(2) ...
                        + (rs-rw)*dav_dar*dx(3) );
        aux.qdc = qdc;   aux.qr = qr;   aux.av = av;
        aux.Vwd = Vwd;   aux.hc = hc;
        aux.lw  = Vwd/P.Ad;                 % contribucion del agua al nivel
        aux.ls  = Vsd/P.Ad;                 % contribucion del vapor al nivel
        aux.l   = (Vwd + Vsd)/P.Ad - P.lref;% desviacion de nivel (Ec. 20)
    end
end

% =========================================================================
function [av, dav_dp, dav_dar] = abar_derivs(ar, S)
%  Fraccion volumetrica media de vapor en risers (Ec. 12) y sus derivadas
%  respecto a alpha_r y a p (analiticas; equivalentes a la Ec. 26 del paper).
%    av = a*(1 - b*log(1+eta)),  a = rw/D,  b = rs/(D*ar),  eta = ar*D/rs,
%    D  = rw - rs
    rs = S.rho_s;  rw = S.rho_w;  D = rw - rs;
    Dp = S.drho_w - S.drho_s;
    a  = rw/D;           b = rs/(D*ar);       eta = ar*D/rs;
    lg = log(1 + eta);
    av = a*(1 - b*lg);

    dav_dar = (a/ar)*(b*lg - 1/(1+eta));

    ap   = (-S.drho_w*rs + rw*S.drho_s)/D^2;
    bp   = (S.drho_s*D - rs*Dp)/(D^2*ar);
    etap = ar*(Dp*rs - D*S.drho_s)/rs^2;
    dav_dp = ap*(1 - b*lg) - a*(bp*lg + b*etap/(1+eta));
end

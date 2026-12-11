function S = steam_props(p)
%STEAM_PROPS  Propiedades del vapor saturado como funciones cuadraticas de p.
%   S = steam_props(p)   con p en Pa (rango de ajuste 6 - 10.5 MPa)
%
%   El paper (Astrom & Bell, 2000) aproxima las tablas de vapor con
%   funciones cuadraticas. Los coeficientes de abajo se ajustaron contra
%   IAPWS-IF97 (CoolProp), error maximo < 0.11 % en 6 - 10.5 MPa.
%
%   Campos de salida (SI):
%     rho_s, rho_w   densidad de vapor / agua saturados   [kg/m3]
%     h_s,   h_w     entalpia de vapor / agua saturados   [J/kg]
%     t_s            temperatura de saturacion            [K]
%     d*             derivada respecto a p                [unidad/Pa]

    pm = p/1e6;                       % MPa
    if pm < 5.5 || pm > 11
        warning('steam_props:rango', ...
            'p = %.2f MPa fuera del rango ajustado (6 - 10.5 MPa).', pm);
    end

    %        a2             a1              a0       (polinomio en p [MPa])
    c_rs = [ 0.16421250955, 3.52636856745,  3.77984829515];
    c_rw = [ 0.22699784626, -20.9843829106, 875.566331428];
    c_hs = [-896.349791344, -460.445299977, 2819727.16379];
    c_hw = [-1479.91528335, 72055.0847285,  835505.103927];
    c_ts = [-0.407345445551, 15.3351899841, 471.529382148];

    S.rho_s = polyval(c_rs, pm);   S.drho_s = polyval(polyder(c_rs), pm)/1e6;
    S.rho_w = polyval(c_rw, pm);   S.drho_w = polyval(polyder(c_rw), pm)/1e6;
    S.h_s   = polyval(c_hs, pm);   S.dh_s   = polyval(polyder(c_hs), pm)/1e6;
    S.h_w   = polyval(c_hw, pm);   S.dh_w   = polyval(polyder(c_hw), pm)/1e6;
    S.t_s   = polyval(c_ts, pm);   S.dt_s   = polyval(polyder(c_ts), pm)/1e6;
end

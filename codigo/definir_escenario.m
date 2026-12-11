function [esc, txt] = definir_escenario(P, esc_id, t0)
%DEFINIR_ESCENARIO  Mismos 4 escenarios de main_talara.m
%   1 = nivel +0.05 m, 2 = presion +0.10 MPa, 3 = carga +10 %, 4 = carga -30 %
    rl = 0; rp = 0; dq = 0;
    switch esc_id
        case 1, rl = 0.05;  txt = 'Escalon de nivel +0.05 m';
        case 2, rp = 0.10;  txt = 'Escalon de presion +0.10 MPa';
        case 3, dq = 0.10;  txt = 'Carga +10 %';
        case 4, dq = -0.30; txt = 'Caida de carga -30 %';
        case 5, rp = 0.50;  txt = 'Escalon de presion +0.50 MPa';
        case 6, dq = -0.40; txt = 'Caida de carga -40 %';
        otherwise, error('esc_id debe ser 1..6');
    end
    esc.r  = @(t) [rl*(t >= t0); P.p0/1e6 + rp*(t >= t0)];
    esc.qs = @(t) P.qs0*(1 + dq*(t >= t0));
end

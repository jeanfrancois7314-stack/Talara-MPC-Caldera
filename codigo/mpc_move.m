function [u, xa_next, info] = mpc_move(mpc, xa_prior, y, r, qs_dev, u_prev)
%MPC_MOVE  Un paso del MPC: estima, optimiza y devuelve la orden de control.
%
%   Todas las variables son DESVIACIONES respecto al punto de equilibrio
%   inicial:   y, r  -> [nivel (m); presion (MPa)]
%              qs_dev -> flujo de vapor medido - nominal [kg/s]
%              u_prev, u -> [qf (kg/s); Q (MW)] (desviacion)
%
%   xa_prior : estimado a priori [x; disturbio_de_salida] (n+2)
%   xa_next  : a priori del paso siguiente

    n = mpc.n;  P = mpc.P;  M = mpc.M;  nu = 2;

    % 1) correccion con la medicion actual
    xa = xa_prior + mpc.Lc*(y - mpc.Ca*xa_prior);
    x  = xa(1:n);  dy = xa(n+1:end);

    % 2) respuesta libre (u constante = u_prev, qs constante) y referencia
    yfree = mpc.Phi*x + mpc.PsiBu*u_prev + mpc.PsiBq*qs_dev + repmat(dy, P, 1);
    rr    = repmat(r, P, 1);
    f     = 2*mpc.Theta'*mpc.Qbar*(yfree - rr);

    % 3) restricciones   Ac*dU <= b
    umin = mpc.umin;  umax = mpc.umax;  dumax = mpc.dumax;
    b = [ repmat(umax - u_prev, M, 1);
          repmat(u_prev - umin, M, 1);
          repmat(dumax, M, 1);
          repmat(dumax, M, 1) ];

    [dU, info] = qp_hildreth(mpc.H, f, mpc.Ac, b, mpc.Hinv);
    du = dU(1:nu);
    u  = u_prev + du;

    % 4) prediccion del estado para el siguiente instante
    xa_next = mpc.Aa*xa + mpc.Bau*u + mpc.Baq*qs_dev;
end

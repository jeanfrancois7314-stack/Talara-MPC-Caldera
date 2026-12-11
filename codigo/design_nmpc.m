function nm = design_nmpc(W, lin_each, nric)
%DESIGN_NMPC  MPC NO LINEAL (prediccion con el modelo no lineal de Astrom-Bell).
%   nm = design_nmpc(W, lin_each, nric)      W = preparar_diseno(Ts)
%
%   En cada muestra:
%     1) observador: correccion con la medicion sobre el estado fisico estimado;
%     2) respuesta libre: se SIMULA la planta no lineal P muestras con la orden
%        anterior y la carga medida constantes;
%     3) sensibilidad Theta: del modelo linealizado
%          lin_each = true  -> en el estado actual (linealizacion sucesiva, y
%                              ganancia de Kalman recalculada con ese modelo: EKF local)
%          lin_each = false -> en el equilibrio nominal (Theta, H y L fijos)
%     4) QP con las mismas restricciones y pesos que el MPC lineal; se aplica du(0).
    if nargin < 2, lin_each = true; end
    if nargin < 3, nric = 40; end
    cfg = W.cfg;  mpc = W.mpc;  P = W.P;
    nm.mpc = mpc;  nm.Pp = P;  nm.Ts = mpc.Ts;  nm.P = mpc.P;  nm.M = mpc.M;
    nm.p0 = P.p0/1e6;  nm.u0 = W.u0;
    nm.lin_each = lin_each;  nm.nric = nric;  nm.h = 2.5;     % paso RK4 de prediccion [s]
    R = cfg.lambda*diag(1./cfg.du_ref.^2);
    nm.Qbar = mpc.Qbar;  nm.Rbar = kron(eye(mpc.M), R);
    nm.Qn = blkdiag(cfg.Qx, cfg.Qd);  nm.Rn = cfg.Rn;
    % covarianza estacionaria nominal (arranque del Riccati local)
    Aa = mpc.Aa;  Ca = mpc.Ca;  Pk = eye(size(Aa, 1));
    for it = 1:5000
        K  = Aa*Pk*Ca'/(Ca*Pk*Ca' + nm.Rn);
        Pn = Aa*Pk*Aa' - K*Ca*Pk*Aa' + nm.Qn;
        if max(abs(Pn(:) - Pk(:))) < 1e-12*max(1, max(abs(Pn(:)))), Pk = Pn; break; end
        Pk = Pn;
    end
    nm.Pk0 = Pk;
    [x0, u0] = boiler_equilibrium(P);
    nm.xa0 = [x0; u0(2); u0(1); 0; 0];             % estado fisico inicial + disturbio
end

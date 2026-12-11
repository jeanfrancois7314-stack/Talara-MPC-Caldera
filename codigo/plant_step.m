function z = plant_step(z, ucmd, qs, Ts, P, h)
%PLANT_STEP  Integra la planta no lineal durante Ts con ordenes constantes
%            (retenedor de orden cero) usando Runge-Kutta 4 con paso h.
    if nargin < 6, h = 0.5; end
    n = max(1, round(Ts/h));
    h = Ts/n;
    for i = 1:n
        k1 = plant_ode(z,           ucmd, qs, P);
        k2 = plant_ode(z + h/2*k1,  ucmd, qs, P);
        k3 = plant_ode(z + h/2*k2,  ucmd, qs, P);
        k4 = plant_ode(z + h  *k3,  ucmd, qs, P);
        z  = z + h/6*(k1 + 2*k2 + 2*k3 + k4);
    end
end

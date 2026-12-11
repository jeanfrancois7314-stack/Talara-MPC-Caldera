%% VERIFICA_BLOQUES  Prueba (sin Simulink) que la logica de los bloques del
%  diagrama reproduce run_sim.m. Emula el lazo bloque por bloque usando
%  boiler_deriv_blk, boiler_out_blk, limitar_blk y mpc_blk.
%  Diferencias esperadas ~1e-6 (solo redondeo).
clear; clc;
addpath(fileparts(mfilename('fullpath')));
Ts = 5;  T = 900;  t0 = 60;
W = preparar_diseno(Ts);
P = W.P;  x0 = W.x0;  u0 = W.u0;  lim_obj = W.lim;  mpc_obj = W.mpc;  mpc_ff = true; %#ok<NASGU>
clear functions                       % fuerza a las funciones *_blk a releer el workspace

lim = W.lim;
c1 = lim; c1.tipo = 'pid'; c1.pid = W.pid_a; c1.ff = true; c1.nxa = 1;
c2 = lim; c2.tipo = 'pid'; c2.pid = W.pid_b; c2.ff = true; c2.nxa = 1;
c3 = lim; c3.tipo = 'mpc'; c3.mpc = W.mpc;   c3.ff = true; c3.nxa = size(W.mpc.Aa,1);
ctrl = {c1, c2, c3};  nom = {'PID desc.', 'PID+desac.', 'MPC'};

esc(1).r = @(t) [0; P.p0/1e6 + 0.10*(t>=t0)];  esc(1).qs = @(t) P.qs0;
esc(2).r = @(t) [0; P.p0/1e6];                 esc(2).qs = @(t) P.qs0*(1 + 0.10*(t>=t0));
nesc = {'escalon de presion', 'escalon de carga'};

tau = [P.tauF; P.tauQ];
f = @(s, uc, qs) [boiler_deriv_blk([s(1:4); u0(1:2) + s(5:6); qs]); (uc - s(5:6))./tau];

for e = 1:numel(esc)
  for c = 1:3
    Rref = run_sim(P, ctrl{c}, esc(e), Ts, T);
    % ---- emulacion por bloques ----
    N = round(T/Ts);  s = [x0; 0; 0];  xi = [0;0];  uprev = [0;0];
    xa = zeros(ctrl{c}.nxa, 1);  Y = zeros(N, 2);
    for k = 1:N
        tk = (k-1)*Ts;  qs = esc(e).qs(tk);  rk = esc(e).r(tk);
        y  = boiler_out_blk(s(1:4));  Y(k,:) = y';
        ydv = [y(1); y(2) - P.p0/1e6];  rdv = [rk(1); rk(2) - P.p0/1e6];  dqs = qs - u0(3);
        if c <= 2
            pid = ctrl{c}.pid;
            ev  = rdv - ydv;
            v   = pid.Kc*ev + pid.Ki*xi;
            usn = pid.D*v + pid.Fu*dqs;
            o   = limitar_blk([usn; uprev]);   u = o(1:2);
            xi  = xi + Ts*ev*(1 - o(3));
        else
            n = numel(xa);
            o = mpc_blk([xa; uprev; ydv; rdv; dqs]);   u = o(1:2);  xa = o(3:end);
        end
        uprev = u;
        h = 1.0;                                % RK4, h = 1 s, orden constante (ZOH)
        for i = 1:round(Ts/h)
            k1 = f(s, u, qs);  k2 = f(s + h/2*k1, u, qs);
            k3 = f(s + h/2*k2, u, qs);  k4 = f(s + h*k3, u, qs);
            s = s + h/6*(k1 + 2*k2 + 2*k3 + k4);
        end
    end
    d = max(max(abs(Y - Rref.y)));
    fprintf('%-18s %-10s  max|y_bloques - y_run_sim| = %.2e\n', nesc{e}, nom{c}, d);
  end
end

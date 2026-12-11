from adapt2 import *
import t_b2 as B
P=B.P;m=B.m;esc=B.esc
ramp=lambda t:1.0 if t<300 else (0.85 if t>=900 else 1.0-0.15*(t-300)/600)
rep=B.rep
rep('[rampa eta] MPC lineal (salida)',run_lin_var(m,esc,P,ramp))
rep('[rampa eta] MPC lineal (ENTRADA)',B.run_idist(P,ramp))
R=run_a(m,esc,P,adapt=True,mask=(0,0,0,1),qth=(1e-3,)*4,eta_t=ramp);rep('[rampa eta] ADAPTATIVO',R)
print('eta_hat en t=300,600,900,1200:',[round(R['th'][t//5,3],3) for t in (300,600,900,1200)],' eta real:',[round(ramp(t),3) for t in (300,600,900,1200)])
rep('[rampa eta] Oraculo',run_a(m,esc,P,adapt=False,eta_t=ramp,th0_oracle=lambda t:(1,1,1,ramp(t))))

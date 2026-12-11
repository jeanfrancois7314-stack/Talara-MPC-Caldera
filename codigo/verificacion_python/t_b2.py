from adapt2 import *
P=params();m=design(P);esc=prog(P);eta=lambda t:1.0 if t<300 else 0.85
n=6
# --- MPC lineal con estimador de perturbacion de ENTRADA (diseno estandar offset-free)
Aa=np.block([[m['Ad'],m['Bu']],[np.zeros((2,6)),np.eye(2)]]);Ca=np.hstack([m['C'],np.zeros((2,2))])
Qn=np.block([[1e-6*np.eye(6),np.zeros((6,2))],[np.zeros((2,6)),1e-4*np.eye(2)]]);Rn=1e-6*np.eye(2);Pk=np.eye(8)
for it in range(8000):
    K=Aa@Pk@Ca.T@np.linalg.inv(Ca@Pk@Ca.T+Rn);Pn=Aa@Pk@Aa.T-K@Ca@Pk@Aa.T+Qn
    if np.max(abs(Pn-Pk))<1e-12*max(1,np.max(abs(Pn))): Pk=Pn;break
    Pk=Pn
Lc2=Pk@Ca.T@np.linalg.inv(Ca@Pk@Ca.T+Rn)
def run_idist(Pplant,eta_t,T=1500,Ts=5):
    x0,u0=equilibrium(Pplant);z=np.concatenate([x0,[u0[1],u0[0]]]);N=round(T/Ts);p0=m['p0'];Np=m['P'];M=m['M']
    Y=np.zeros((N,2));Rr=np.zeros((N,2));U=np.zeros((N,2));uprev=np.zeros(2);xa=np.zeros(8)
    for k in range(N):
        t=k*Ts;qs=esc['qs'](t);rk=esc['r'](t);Pt=dict(Pplant);Pt['etaQ']=eta_t(t);y=output(z,Pt)
        ydv=np.array([y[0],y[1]-p0]);rdv=np.array([rk[0],rk[1]-p0]);d=qs-u0[2]
        xa=xa+Lc2@(ydv-Ca@xa);x=xa[:6];du=xa[6:]
        yfree=m['Phi']@x+m['PsiBu']@(uprev+du)+m['PsiBq'][:,0]*d
        f=2*m['Theta'].T@m['Qbar']@(yfree-np.tile(rdv,Np));dU=hildreth(m['H'],f,m['Ac'],bounds(m,uprev,M),m['Hinv']);u=uprev+dU[:2]
        xa=Aa@xa+np.concatenate([m['Bu']@u,[0,0]])+np.concatenate([m['Bq'][:,0]*d,[0,0]])
        Y[k]=y;Rr[k]=rk;U[k]=u0[:2]+u;uprev=u;z=step(z,u0[:2]+u,qs,Ts,Pt,1.0)
    return dict(t=np.arange(N)*Ts,y=Y,r=Rr,u=U)
def rep(nm,R):
    w=[win(R,a,b)[0] for a,b in [(60,300),(300,500),(500,1000),(1000,1500)]]
    print(f"{nm:38s} J={sum(w):8.0f} [niv {w[0]:6.0f} | calor-baja {w[1]:6.0f} | carga {w[2]:6.0f} | pres {w[3]:6.0f}]",flush=True)
rep('MPC lineal (perturb. de salida)',run_lin_var(m,esc,P,eta))
rep('MPC lineal (perturb. de ENTRADA)',run_idist(P,eta))
rep('ADAPTATIVO eta (q=1e-3)',run_a(m,esc,P,adapt=True,mask=(0,0,0,1),qth=(1e-3,)*4,eta_t=eta))
rep('Oraculo',run_a(m,esc,P,adapt=False,eta_t=eta,th0_oracle=lambda t:(1,1,1,eta(t))))
print('-- sin cambio de eta (eta=1 siempre):')
one=lambda t:1.0
rep('MPC lineal (perturb. de salida)',run_lin_var(m,esc,P,one))
rep('MPC lineal (perturb. de ENTRADA)',run_idist(P,one))
rep('ADAPTATIVO eta (q=1e-3)',run_a(m,esc,P,adapt=True,mask=(0,0,0,1),qth=(1e-3,)*4,eta_t=one))

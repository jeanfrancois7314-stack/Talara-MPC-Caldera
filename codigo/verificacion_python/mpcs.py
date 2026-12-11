import numpy as np
from boiler import *
def theta_blocks(Ad,Bu,C,Np,M):
    n=Ad.shape[0];ny=C.shape[0];nu=Bu.shape[1];Psi=[];S=np.zeros((n,n));Ap=np.eye(n)
    for j in range(Np):
        S=S+Ap;Ap=Ap@Ad;Psi.append(C@S)
    T=np.zeros((ny*Np,nu*M))
    for j in range(Np):
        for k in range(min(j+1,M)): T[j*ny:(j+1)*ny,k*nu:(k+1)*nu]=Psi[j-k]@Bu
    return T
def design(P,Ts=5,cfg=None):
    x0,u0=equilibrium(P);z0=np.concatenate([x0,[u0[1],u0[0]]]);Ad,Bu,Bq,C,*_=linearize_at(P,z0,u0[:2],u0[2],Ts);cfg=cfg or {}
    Np=cfg.get('P',40);M=cfg.get('M',8);ny=nu=2;n=6;tol_l,tol_p=0.02,0.05;du_ref=np.array([2.,3.]);lam=1.0
    umin=np.array([-0.5*P['qs0'],-0.5*u0[1]]);umax=-umin;dumax=np.array([0.05*P['qs0'],0.02*u0[1]])*Ts/5
    Qx=1e-6*np.eye(6);Qd=1e-4*np.eye(2);Rn=cfg.get('Rn',1e-6*np.eye(2))
    Psi=[];S=np.zeros((n,n));Ap=np.eye(n);Phi=np.zeros((ny*Np,n))
    for j in range(Np):
        S=S+Ap;Ap=Ap@Ad;Psi.append(C@S);Phi[j*ny:(j+1)*ny]=C@Ap
    Theta=theta_blocks(Ad,Bu,C,Np,M);PsiBu=np.vstack([Psi[j]@Bu for j in range(Np)]);PsiBq=np.vstack([Psi[j]@Bq for j in range(Np)])
    Qy=np.diag([1/tol_l**2,1/tol_p**2]);R=lam*np.diag(1/du_ref**2);Qbar=np.kron(np.eye(Np),Qy);Rbar=np.kron(np.eye(M),R)
    H=2*(Theta.T@Qbar@Theta+Rbar);H=(H+H.T)/2;Acum=np.kron(np.tril(np.ones((M,M))),np.eye(nu));Ac=np.vstack([Acum,-Acum,np.eye(nu*M),-np.eye(nu*M)])
    Aa=np.block([[Ad,np.zeros((n,ny))],[np.zeros((ny,n)),np.eye(ny)]]);Ca=np.hstack([C,np.eye(ny)]);Qn=np.block([[Qx,np.zeros((n,ny))],[np.zeros((ny,n)),Qd]])
    Pk=np.eye(n+ny)
    for it in range(5000):
        K=Aa@Pk@Ca.T@np.linalg.inv(Ca@Pk@Ca.T+Rn);Pn=Aa@Pk@Aa.T-K@Ca@Pk@Aa.T+Qn
        if np.max(abs(Pn-Pk))<1e-12*max(1,np.max(abs(Pn))): Pk=Pn;break
        Pk=Pn
    Lc=Pk@Ca.T@np.linalg.inv(Ca@Pk@Ca.T+Rn)
    return dict(P=Np,M=M,n=n,Ts=Ts,Ad=Ad,Bu=Bu,Bq=Bq,C=C,Phi=Phi,Theta=Theta,PsiBu=PsiBu,PsiBq=PsiBq,Qbar=Qbar,Rbar=Rbar,H=H,Hinv=np.linalg.inv(H),Ac=Ac,
        umin=umin,umax=umax,dumax=dumax,Aa=Aa,Ca=Ca,Lc=Lc,Pk0=Pk,Qn=Qn,Rn=Rn,Bau=np.vstack([Bu,np.zeros((ny,nu))]),Baq=np.vstack([Bq,np.zeros((ny,1))]),P0=P,u0=u0,z0=z0,p0=P['p0']/1e6)
def hildreth(H,f,A,b,Hinv):
    x=-Hinv@f
    if np.all(A@x<=b+1e-9): return x
    Pm=A@Hinv@A.T;d=b+A@Hinv@f;m=len(b);lam=np.zeros(m);pd=np.diag(Pm)
    for it in range(2000):
        lo=lam.copy()
        for i in range(m):
            if pd[i]>1e-12: w=Pm[i]@lam-pd[i]*lam[i];lam[i]=max(0,-(d[i]+w)/pd[i])
        if np.max(abs(lam-lo))<1e-8: break
    return -Hinv@(f+A.T@lam)
def bounds(m,uprev,M):
    return np.concatenate([np.tile(m['umax']-uprev,M),np.tile(uprev-m['umin'],M),np.tile(m['dumax'],M),np.tile(m['dumax'],M)])
def mpc_move(m,xa,y,r,qs_dev,uprev):
    n=m['n'];Np=m['P'];M=m['M'];xa=xa+m['Lc']@(y-m['Ca']@xa);x=xa[:n];dy=xa[n:]
    yfree=m['Phi']@x+m['PsiBu']@uprev+m['PsiBq'][:,0]*qs_dev+np.tile(dy,Np);f=2*m['Theta'].T@m['Qbar']@(yfree-np.tile(r,Np))
    dU=hildreth(m['H'],f,m['Ac'],bounds(m,uprev,M),m['Hinv']);u=uprev+dU[:2];return u,m['Aa']@xa+m['Bau']@u+m['Baq'][:,0]*qs_dev
def run(m,esc,kind,Ts=5,T=1500,noise=None,Pplant=None):
    P=Pplant or m['P0'];x0,u0=equilibrium(P);z=np.concatenate([x0,[u0[1],u0[0]]]);N=round(T/Ts);p0=P['p0']/1e6
    Y=np.zeros((N,2));Rr=np.zeros((N,2));U=np.zeros((N,2));uprev=np.zeros(2);xa=np.zeros(8)
    for k in range(N):
        t=k*Ts;qs=esc['qs'](t);rk=esc['r'](t);y=output(z,P);ym=y if noise is None else y+noise[k]
        u,xa=mpc_move(m,xa,np.array([ym[0],ym[1]-p0]),np.array([rk[0],rk[1]-p0]),qs-u0[2],uprev)
        Y[k]=y;Rr[k]=rk;U[k]=u0[:2]+u;uprev=u;z=step(z,u0[:2]+u,qs,Ts,P,1.0)
    return dict(t=np.arange(N)*Ts,y=Y,r=Rr,u=U)
def metrics(R,t0,tol=(0.02,0.05)):
    idx=R['t']>=t0;t=R['t'][idx];dt=R['t'][1]-R['t'][0];E=R['r'][idx]-R['y'][idx];iae=np.abs(E).sum(0)*dt;emax=np.abs(E).max(0);ts=[];os_=[]
    for i in range(2):
        out=np.where(np.abs(E[:,i])>tol[i])[0];ts.append(0 if len(out)==0 else (np.inf if out[-1]==len(t)-1 else t[out[-1]+1]-t0))
        r0=R['r'][np.where(~idx)[0][-1],i];r1=R['r'][-1,i];st=r1-r0
        os_.append(max(0,np.max((R['y'][idx,i]-r1)*np.sign(st)))/abs(st)*100 if abs(st)>1e-9 else np.nan)
    return iae,emax,ts,os_
def scen(P,eid,t0=60):
    rl=rp=dq=0
    if eid==1: rl=0.05
    if eid==2: rp=0.10
    if eid==3: dq=0.10
    if eid==4: dq=-0.30
    return dict(r=lambda t:np.array([rl*(t>=t0),P['p0']/1e6+rp*(t>=t0)]),qs=lambda t:P['qs0']*(1+dq*(t>=t0)))
def wcost(R,t0):
    idx=R['t']>=t0;E=R['r'][idx]-R['y'][idx];return ((E[:,0]/0.02)**2+(E[:,1]/0.05)**2).sum()*(R['t'][1]-R['t'][0])

import warnings; warnings.filterwarnings('ignore')
import numpy as np, time, sys
from mpcs import *
NTH=4
def Pof(P0,th):   # th = factores de [Td, Ad, tauQ]
    P=dict(P0);P['Td']=P0['Td']*th[0];P['Ad']=P0['Ad']*th[1];P['tauQ']=P0['tauQ']*th[2];P['etaQ']=th[3];return P
def dth(P0,z,uab,qs,th,d=1e-3):
    G=np.zeros((6,NTH));H=np.zeros((2,NTH))
    for i in range(NTH):
        tp=np.array(th,float);tm=tp.copy();tp[i]+=d;tm[i]-=d
        G[:,i]=(ode(z,uab,qs,Pof(P0,tp))-ode(z,uab,qs,Pof(P0,tm)))/(2*d)*TZ
        H[:,i]=(output(z,Pof(P0,tp))-output(z,Pof(P0,tm)))/(2*d)
    return G,H
def astep(m,st,ydv,rdv,dqs,uprev,adapt=True,mask=(1,1,1,1),qth=(1e-6,1e-6,1e-6,1e-6),Rn=1e-6,h=2.5):
    P0=m['P0'];Ts=m['Ts'];Np=m['P'];M=m['M'];u0=m['u0'];p0=m['p0']
    y=np.array([ydv[0],ydv[1]+p0]);r=np.array([rdv[0],rdv[1]+p0]);qs=dqs+u0[2];uab=u0[:2]+uprev
    z=st['z'].copy();dy=st['dy'].copy();th=st['th'].copy();Pk=st['Pk'];P=Pof(P0,th)
    Ad,Bu,_,Cy,As,Bs,Bds=linearize_at(P,z,uab,qs,Ts);G,Hth=dth(P0,z,uab,qs,th)
    A=np.zeros((12,12));A[:6,:6]=As;A[:6,8:]=G;B=np.zeros((12,3));B[:6,:2]=Bs;B[:6,2:3]=Bds
    Ad11,_=c2d(A,B,Ts);C=np.hstack([Cy,np.eye(2),Hth])
    Qn=np.zeros((12,12));Qn[:6,:6]=1e-6*np.eye(6);Qn[6:8,6:8]=1e-4*np.eye(2);Qn[8:,8:]=np.diag(qth) if adapt else 0
    e=y-(output(z,P)+dy);K=Pk@C.T@np.linalg.inv(C@Pk@C.T+Rn*np.eye(2))
    K[8:,:]=K[8:,:]*(np.array(mask)[:,None]*(1.0 if adapt else 0.0))
    d=K@e;z=z+d[:6]/TZ;dy=dy+d[6:8];th=np.clip(th+d[8:],0.4,2.5);Pk=(np.eye(12)-K@C)@Pk;P=Pof(P0,th)
    zz=z.copy();Yf=np.zeros(2*Np)
    for j in range(Np): zz=step(zz,uab,qs,Ts,P,h);Yf[2*j:2*j+2]=output(zz,P)+dy
    Th=theta_blocks(Ad,Bu,Cy,Np,M);H=2*(Th.T@m['Qbar']@Th+m['Rbar']);H=(H+H.T)/2
    f=2*Th.T@m['Qbar']@(Yf-np.tile(r,Np));dU=hildreth(H,f,m['Ac'],bounds(m,uprev,M),np.linalg.inv(H))
    u=uprev+dU[:2];u=np.minimum(np.maximum(u,uprev-m['dumax']),uprev+m['dumax']);u=np.minimum(np.maximum(u,m['umin']),m['umax'])
    zn=step(z,u0[:2]+u,qs,Ts,P,h);Pk=Ad11@Pk@Ad11.T+Qn
    return u,dict(z=zn,dy=dy,th=th,Pk=Pk)
def run_a(m,esc,Pplant,th0=(1,1,1,1),adapt=True,eta_t=None,T=1500,Ts=5,p0var=0.04,th0_oracle=None,**kw):
    x0,u0=equilibrium(Pplant);z=np.concatenate([x0,[u0[1],u0[0]]]);N=round(T/Ts);p0=m['p0']
    xm,um=equilibrium(Pof(m['P0'],th0));Pk=np.diag([1e-6]*6+[1e-4]*2+[p0var]*4)
    st=dict(z=np.concatenate([xm,[um[1],um[0]]]),dy=np.zeros(2),th=np.array(th0,float),Pk=Pk)
    Y=np.zeros((N,2));Rr=np.zeros((N,2));U=np.zeros((N,2));TH=np.zeros((N,4));uprev=np.zeros(2)
    for k in range(N):
        t=k*Ts;qs=esc['qs'](t);rk=esc['r'](t);Pt=dict(Pplant);Pt['etaQ']=(1.0 if eta_t is None else eta_t(t));y=output(z,Pt)
        if th0_oracle is not None: st['th']=np.array(th0_oracle(t),float)
        u,st=astep(m,st,np.array([y[0],y[1]-p0]),np.array([rk[0],rk[1]-p0]),qs-u0[2],uprev,adapt=adapt,**kw)
        Y[k]=y;Rr[k]=rk;U[k]=u0[:2]+u;TH[k]=st['th'];uprev=u;z=step(z,u0[:2]+u,qs,Ts,Pt,1.0)
    return dict(t=np.arange(N)*Ts,y=Y,r=Rr,u=U,th=TH)
def prog(P):
    p0=P['p0']/1e6
    return dict(r=lambda t:np.array([0.05*(t>=60),p0+0.1*(t>=1000)]),qs=lambda t:P['qs0']*(1+0.10*(t>=500)))
def win(R,a,b):
    i=(R['t']>=a)&(R['t']<b);E=R['r'][i]-R['y'][i];return (((E[:,0]/0.02)**2+(E[:,1]/0.05)**2).sum()*5, np.abs(E).sum(0)*5)
def run_lin_var(m,esc,Pplant,eta_t,T=1500,Ts=5):
    x0,u0=equilibrium(Pplant);z=np.concatenate([x0,[u0[1],u0[0]]]);N=round(T/Ts);p0=m['p0']
    Y=np.zeros((N,2));Rr=np.zeros((N,2));U=np.zeros((N,2));uprev=np.zeros(2);xa=np.zeros(8)
    for k in range(N):
        t=k*Ts;qs=esc['qs'](t);rk=esc['r'](t);Pt=dict(Pplant);Pt['etaQ']=eta_t(t);y=output(z,Pt)
        u,xa=mpc_move(m,xa,np.array([y[0],y[1]-p0]),np.array([rk[0],rk[1]-p0]),qs-u0[2],uprev)
        Y[k]=y;Rr[k]=rk;U[k]=u0[:2]+u;uprev=u;z=step(z,u0[:2]+u,qs,Ts,Pt,1.0)
    return dict(t=np.arange(N)*Ts,y=Y,r=Rr,u=U)

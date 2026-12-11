import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
C_RS=[0.16421250955,3.52636856745,3.77984829515];C_RW=[0.22699784626,-20.9843829106,875.566331428]
C_HS=[-896.349791344,-460.445299977,2819727.16379];C_HW=[-1479.91528335,72055.0847285,835505.103927]
C_TS=[-0.407345445551,15.3351899841,471.529382148]
_D={k:np.polyder(v) for k,v in dict(rs=C_RS,rw=C_RW,hs=C_HS,hw=C_HW,ts=C_TS).items()}
def steam(p):
    pm=p/1e6;pv=np.polyval
    return dict(rs=pv(C_RS,pm),drs=pv(_D['rs'],pm)/1e6,rw=pv(C_RW,pm),drw=pv(_D['rw'],pm)/1e6,hs=pv(C_HS,pm),dhs=pv(_D['hs'],pm)/1e6,
                hw=pv(C_HW,pm),dhw=pv(_D['hw'],pm)/1e6,ts=pv(C_TS,pm),dts=pv(_D['ts'],pm)/1e6)
def abar_eq(ar,S):
    rs,rw=S['rs'],S['rw'];return rw/(rw-rs)*(1-rs/((rw-rs)*ar)*np.log(1+(rw-rs)/rs*ar))
def params():
    P=dict(g=9.81);ref=dict(Vd=40,Vr=37,Vdc=11,Ad=20,mt=3e5,mr=1.6e5,k=25,beta=0.3,Td=12,qs=110)
    P['qs0']=150e3/3600;P['p0']=8.0e6;P['hf']=991.25e3;P['Cp']=500;s=P['qs0']/ref['qs']
    P['Vd']=ref['Vd']*s;P['Vr']=ref['Vr']*s;P['Vdc']=ref['Vdc']*s;P['Ad']=ref['Ad']*s**(2/3)
    P['mt']=ref['mt']*s;P['mr']=ref['mr']*s;P['md']=P['mt']-P['mr'];P['k']=25;P['beta']=0.3;P['Td']=12;P['Vt']=P['Vd']+P['Vr']+P['Vdc']
    P['tauQ']=15;P['tauF']=4;S=steam(P['p0']);hc=S['hs']-S['hw'];Q0=P['qs0']*(S['hs']-P['hf']);qdc=Q0/(0.05*hc);av=abar_eq(0.05,S)
    P['Adc']=P['k']*qdc**2/(2*S['rw']*(S['rw']-S['rs'])*P['g']*av*P['Vr']);P['lref']=P['Vd']/(2*P['Ad']);Vsd0=0.125*P['Vd']
    P['V0sd']=Vsd0+P['Td']*(S['hw']-P['hf'])/(S['rs']*hc)*P['qs0'];return P
def abar_derivs(ar,S):
    rs,rw=S['rs'],S['rw'];D=rw-rs;Dp=S['drw']-S['drs'];a=rw/D;b=rs/(D*ar);eta=ar*D/rs;lg=np.log(1+eta);av=a*(1-b*lg)
    dar=(a/ar)*(b*lg-1/(1+eta));ap=(-S['drw']*rs+rw*S['drs'])/D**2;bp=(S['drs']*D-rs*Dp)/(D**2*ar);etap=ar*(Dp*rs-D*S['drs'])/rs**2
    return av,ap*(1-b*lg)-a*(bp*lg+b*etap/(1+eta)),dar
def core(x,qf,Q,qs,P,aux=False):
    Vwt,p,ar,Vsd=x;S=steam(p);rs,rw,hs,hw=S['rs'],S['rw'],S['hs'],S['hw'];hc=hs-hw;av,dav_dp,dav_dar=abar_derivs(ar,S)
    Vr,Vt,b=P['Vr'],P['Vt'],P['beta'];Vst=Vt-Vwt;Vwd=Vwt-P['Vdc']-(1-av)*Vr
    e11=rw-rs;e12=Vwt*S['drw']+Vst*S['drs'];e21=rw*hw-rs*hs
    e22=Vwt*(hw*S['drw']+rw*S['dhw'])+Vst*(hs*S['drs']+rs*S['dhs'])-Vt+P['mt']*P['Cp']*S['dts']
    e32=((rw*S['dhw']-ar*hc*S['drw'])*(1-av)+((1-ar)*hc*S['drs']+rs*S['dhs'])*av)*Vr+(rs+(rw-rs)*ar)*hc*Vr*dav_dp-Vr+P['mr']*P['Cp']*S['dts']
    e33=((1-ar)*rs+ar*rw)*hc*Vr*dav_dar
    e42=Vsd*S['drs']+(rs*Vsd*S['dhs']+rw*Vwd*S['dhw']-Vsd-Vwd+P['md']*P['Cp']*S['dts'])/hc+ar*(1+b)*Vr*(av*S['drs']+(1-av)*S['drw']+(rs-rw)*dav_dp)
    e43=ar*(1+b)*(rs-rw)*Vr*dav_dar;e44=rs
    E=np.array([[e11,e12,0,0],[e21,e22,0,0],[0,e32,e33,0],[0,e42,e43,e44]])
    qdc=np.sqrt(2*rw*P['Adc']*(rw-rs)*P['g']*av*Vr/P['k'])
    g=np.array([qf-qs,Q+qf*P['hf']-qs*hs,Q-ar*hc*qdc,rs/P['Td']*(P['V0sd']-Vsd)+(P['hf']-hw)/hc*qf])
    dx=np.linalg.solve(E,g)
    return (dx,(Vwd+Vsd)/P['Ad']-P['lref']) if aux else dx
def equilibrium(P,qs=None,p=None):
    qs=P['qs0'] if qs is None else qs;p=P['p0'] if p is None else p;S=steam(p);hc=S['hs']-S['hw'];qf=qs;Q=qs*S['hs']-qf*P['hf']
    fun=lambda a:Q-a*hc*np.sqrt(2*S['rw']*P['Adc']*(S['rw']-S['rs'])*P['g']*abar_eq(a,S)*P['Vr']/P['k'])
    ar=brentq(fun,1e-4,0.6);av=abar_eq(ar,S);Vsd=P['V0sd']-P['Td']*(S['hw']-P['hf'])/(S['rs']*hc)*qf
    return np.array([P['Ad']*P['lref']-Vsd+P['Vdc']+(1-av)*P['Vr'],p,ar,Vsd]),np.array([qf,Q/1e6,qs])
def ode(z,uc,qs,P):
    dx=core(z[:4],z[5],z[4]*1e6*P.get('etaQ',1.0),qs,P);return np.concatenate([dx,[(uc[1]-z[4])/P['tauQ'],(uc[0]-z[5])/P['tauF']]])
def step(z,uc,qs,Ts,P,h):
    n=max(1,round(Ts/h));h=Ts/n
    for _ in range(n):
        k1=ode(z,uc,qs,P);k2=ode(z+h/2*k1,uc,qs,P);k3=ode(z+h/2*k2,uc,qs,P);k4=ode(z+h*k3,uc,qs,P);z=z+h/6*(k1+2*k2+2*k3+k4)
    return z
def output(z,P):
    _,l=core(z[:4],z[5],z[4]*1e6,0.0,P,aux=True);return np.array([l,z[1]/1e6])
def jac(fun,z0):
    f0=np.atleast_1d(fun(z0));J=np.zeros((f0.size,len(z0)))
    for i in range(len(z0)):
        d=1e-6*max(abs(z0[i]),1);zp=z0.copy();zp[i]+=d;zm=z0.copy();zm[i]-=d;J[:,i]=(np.atleast_1d(fun(zp))-np.atleast_1d(fun(zm)))/(2*d)
    return J
TZ=np.array([1,1e-6,100,1,1,1]);TS6=np.diag(TZ)
def c2d(A,B,Ts):
    n,m=A.shape[0],B.shape[1];M=expm(np.block([[A,B],[np.zeros((m,n+m))]])*Ts);return M[:n,:n],M[:n,n:]
def linearize_at(P,z,uc,qs,Ts):
    T=TS6;Ti=np.linalg.inv(T);A=jac(lambda zz:ode(zz,uc,qs,P),z);B=jac(lambda uu:ode(z,uu,qs,P),uc)
    Bd=jac(lambda dd:ode(z,uc,dd[0],P),np.array([qs]));C=jac(lambda zz:output(zz,P),z)
    As=T@A@Ti;Bs=T@B;Bds=T@Bd;Cs=C@Ti;Ad,Bx=c2d(As,np.hstack([Bs,Bds]),Ts);return Ad,Bx[:,:2],Bx[:,2:3],Cs,As,Bs,Bds

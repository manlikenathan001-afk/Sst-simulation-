import numpy as np, time, sys
from scipy.linalg import expm
w=2*np.pi*50; Vph=415/np.sqrt(3); Vm=Vph*np.sqrt(2)
th=np.array([0,-2*np.pi/3,2*np.pi/3])
TAU_I=2e-3; TAU=150e-6; T_END=1.4; T1,T2=1.0,1.2
NAMES=['No load','Light load (25 kVA)','Normal load (60 kVA)','Heavy load (100 kVA)','Non linear load','Sudden load change','Voltage sag (0.7 pu)','Voltage swell (1.2 pu)']
def RL(S):
    if S==0: return 1e7,1e-1
    Z=Vph**2/(S*1e3/3); return Z*0.85, Z*np.sin(np.arccos(0.85))/w
S0=[0,25,60,100,30,25,60,60]; S1=[0,25,60,100,30,100,60,60]
Id=np.array([0,0,0,0,40e3/(1.35*415),0,0,0.])
sc0=np.ones(8); sc1=np.array([1,1,1,1,1,1,0.7,1.2])
def params(S): 
    r=[RL(s) for s in S]; return np.array([a for a,_ in r])[:,None],np.array([b for _,b in r])[:,None]
Rl0,Ll0=params(S0); Rl1,Ll1=params(S1)
def inl(vc):
    mx=vc.max(axis=1,keepdims=True); mn=vc.min(axis=1,keepdims=True)
    return Id[:,None]*((vc>=mx)*1.0-(vc<=mn)*1.0)
def run_lft():
    dt=10e-6; N=int(T_END/dt); Ls=0.21523e-3; Rs=0.018645; C=10e-6
    i_s=np.zeros((8,3)); vc=np.zeros((8,3)); il=np.zeros((8,3)); ns=np.zeros((8,3))
    rec=[];Rl,Ll,sc=Rl0,Ll0,sc0
    V=[];IS=[];ILD=[];VS=[]
    for k in range(N):
        t=k*dt
        if k==int(T1/dt): Rl,Ll,sc=Rl1,Ll1,sc1
        if k==int(T2/dt): Rl,Ll,sc=Rl0,Ll0,sc0
        vs=Vm*sc[:,None]*np.sin(w*t+th)
        ns+=dt/TAU*(inl(vc)-ns); n=ns
        il=(Ll*il+dt*vc)/(Ll+dt*Rl)
        i_s+=dt/Ls*(vs-Rs*i_s-vc)
        vc+=dt/C*(i_s-il-n)
        if k%2==0: V.append(vc.copy());IS.append(i_s.copy());ILD.append(il+n);VS.append(vs.copy())
    return dict(v=np.array(V),isrc=np.array(IS),iload=np.array(ILD),vs=np.array(VS),dt=20e-6)
def design_res(h,Kr,wc,Ts):
    wh=w*h; A=np.array([[-2*wc,-wh**2],[1,0]]); B=np.array([[1.],[0]])
    M=np.zeros((3,3)); M[:2,:2]=A*Ts; M[:2,2:]=B*Ts; E=expm(M)
    return E[:2,:2],E[:2,2:],np.array([2*Kr*wc,0.])
def run_sst(Kpv=0.1,Kpi=9.0,Kr1=2.0,Krh=0.8,wc1=20.0,wch=10.0):
    dt=5e-6; N=int(T_END/dt); Ts=50e-6; spp=20
    Lf=1e-3; Cf=50e-6; Rf=0.05; Cdc=10e-3; Vdc_ref=800.; eta=0.97
    Rfd=1.0*(415/11000)**2; Lfd=2.2e-3*(415/11000)**2
    hs=[1,5,7,11,13]; Krs=[Kr1]+[Krh]*4
    res=[design_res(h,k,(wc1 if h==1 else wch),Ts) for h,k in zip(hs,Krs)]
    iL=np.zeros((8,3)); vc=Vm*np.sin(th)[None,:]*np.ones((8,1)); il=np.zeros((8,3)); ns=np.zeros((8,3))
    x=np.zeros((8,3,len(hs),2)); m=np.zeros((8,3)); Vdc=np.full(8,Vdc_ref)
    Pint=np.zeros(8); Pacc=np.zeros(8); Rl,Ll,sc=Rl0,Ll0,sc0
    Kp_dc=1000.; Ki_dc=31000.; I_lim=1.3*139.1
    V=[];ILD=[];PF=[];VDC=[];IIN=[]
    Pcmd=np.zeros(8)+1.0; Iin=np.zeros(8); pfsrc=np.ones(8)
    for k in range(N):
        t=k*dt
        if k==int(T1/dt): Rl,Ll,sc=Rl1,Ll1,sc1
        if k==int(T2/dt): Rl,Ll,sc=Rl0,Ll0,sc0
        p=k%spp
        if k%10==0:
            iload=il+ns
            vref=Vm*np.sin(w*t+th)[None,:]
            e=vref-vc
            iref=Kpv*e+iload
            for j,(Ad,Bd,Cd) in enumerate(res):
                xj=x[:,:,j,:]
                iref=iref+(xj@Cd.reshape(2,1))[:,:,0]
                x[:,:,j,:]=xj@Ad.T+e[:,:,None]*Bd.reshape(1,1,2)
            vinv=Kpi*(iref-iL)+vc
            m=np.clip(vinv/(Vdc[:,None]/2),-1,1)
            # DC link and input side
            Pout=Pacc/Ts; Pacc=np.zeros(8)
            Vs=Vph*sc
            e_dc=Vdc_ref-Vdc
            Pint=Pint+Ki_dc*e_dc*Ts
            Pcmd=Kp_dc*e_dc+Pint
            Icmd=np.clip(Pcmd/(eta*3*Vs*0.999),-I_lim,I_lim)
            Iin=Iin+Ts/TAU_I*(Icmd-Iin)
            Vin=np.sqrt(np.maximum(Vs**2-(Lfd*w*Iin)**2,0))-Rfd*Iin
            Pdc=eta*3*Vin*Iin
            W=0.5*Cdc*Vdc**2+(Pdc-Pout)*Ts; Vdc=np.sqrt(2*np.maximum(W,1.0)/Cdc)
            pfsrc=(Vin+Rfd*Iin)/np.maximum(Vs,1e-9)
        c0=4*abs(p/spp-0.5)-1; c1=4*abs((p+1)/spp-0.5)-1
        lo=min(c0,c1); hi=max(c0,c1)
        s=2*np.clip((m-lo)/(hi-lo),0,1)-1
        vinv_a=s*Vdc[:,None]/2
        Pacc+=(vinv_a*iL).sum(axis=1)*dt
        ns+=dt/TAU*(inl(vc)-ns); n=ns
        il=(Ll*il+dt*vc)/(Ll+dt*Rl)
        iL+=dt/Lf*(vinv_a-vc-Rf*iL)
        vc+=dt/Cf*(iL-il-n)
        if k%4==0: V.append(vc.copy());ILD.append(il+n);PF.append(pfsrc.copy());VDC.append(Vdc.copy());IIN.append(Iin.copy())
    return dict(v=np.array(V),iload=np.array(ILD),pf=np.array(PF),vdc=np.array(VDC),iin=np.array(IIN),dt=20e-6)
if __name__=='__main__':
    which=sys.argv[1]; t0=time.time()
    r=run_lft() if which=='lft' else run_sst()
    import os; os.makedirs('results',exist_ok=True); np.savez_compressed(f'results/{which}.npz',**r); print(which,'done',round(time.time()-t0,1),'s')

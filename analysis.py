import numpy as np, json, sim
dt=20e-6; f0=50
def thd(x,hmax=50):
    n=len(x); X=np.abs(np.fft.rfft(x))*2/n; b=lambda h:int(round(h*f0*n*dt))
    h1=X[b(1)]; hs=np.array([X[b(h)] for h in range(2,hmax+1)])
    return 100*np.sqrt((hs**2).sum())/h1, 100*hs.max()/h1, h1/np.sqrt(2), 2+int(hs.argmax())
def W(a,t0,t1): return a[int(round(t0/dt)):int(round(t1/dt))]
def rms1(v):
    n=int(round(0.02/dt)); sq=v**2; c=np.cumsum(np.concatenate([np.zeros((1,)+sq.shape[1:]),sq]),axis=0)
    return np.sqrt((c[n:]-c[:-n])/n)   # index i -> window ending at i+n
def stats(name):
    d=np.load('results/'+name+'.npz'); v=d['v']; il=d['iload']
    R={}
    for c in range(8):
        wv=W(v[:,c,:],0.8,1.0); wi=W(il[:,c,:],0.8,1.0)
        tv=[thd(wv[:,p]) for p in range(3)]; ti=[thd(wi[:,p]) for p in range(3)]
        r=dict(vrms=float(np.mean([t[2] for t in tv])),vthd=float(np.mean([t[0] for t in tv])),vmaxh=float(np.mean([t[1] for t in tv])),
               ithd=float(np.mean([t[0] for t in ti])),irms=float(np.mean([t[2] for t in ti])))
        r['tdd']=float(np.sqrt(np.mean([(ti[p][0]/100*ti[p][2])**2 for p in range(3)]))/139.1*100)
        if name=='lft':
            wis=W(d['isrc'][:,c,:],0.8,1.0); wvs=W(d['vs'][:,c,:],0.8,1.0)
            P=np.mean(wvs*wis,axis=0).sum(); S=3*np.sqrt(np.mean(wvs**2))*np.sqrt(np.mean(wis**2))
            r['pf_src']=float(P/S) if S>1e-6 else float('nan')
            tsrc=[thd(wis[:,p]) for p in range(3)]; r['src_ithd']=float(np.mean([t[0] for t in tsrc])); r['src_tdd']=float(np.sqrt(np.mean([(tsrc[p][0]/100*tsrc[p][2])**2 for p in range(3)]))/(139.1*415/11000)*100)
        else:
            r['pf_src']=float(W(d['pf'][:,c:c+1],0.8,1.0).mean()) if True else 0
        R[c]=r
    rs=rms1(v).mean(axis=2)   # (T,8)
    dyn={}
    def seg(c,t0,t1): return rs[int(round(t0/dt))-int(round(0.02/dt)):int(round(t1/dt))-int(round(0.02/dt)),c]
    for c in (5,6,7):
        pre=seg(c,0.9,1.0).mean(); during=seg(c,1.0+0.02,1.2)  # complete windows inside event
        post=seg(c,1.2+0.02,1.4)
        dyn[c]=dict(pre=float(pre),ev_min=float(during.min()),ev_max=float(during.max()),ev_end=float(seg(c,1.17,1.2).mean()))
        # recovery after step at 1.0 into +-1% of event steady value; and after 1.2 into +-1% of pre
        full=rs[:,c]; off=int(round(0.02/dt))
        def tr(t_ev,target,tol=0.01):
            i0=int(round(t_ev/dt))-off; i1=i0+int(0.19/dt); s=full[i0:i1]
            bad=np.where(np.abs(s-target)>tol*target)[0]
            return float(bad[-1]*dt*1000) if len(bad) else 0.0
        if c==5: dyn[c]['t_rec_up_ms']=tr(1.0,dyn[c]['ev_end']); dyn[c]['t_rec_down_ms']=tr(1.2,pre)
        else: dyn[c]['t_rec_start_ms']=tr(1.0,dyn[c]['ev_end']); dyn[c]['t_rec_end_ms']=tr(1.2,pre)
        # use the window with cycle-end alignment note: rms window ending at event contains pre-event samples
    if name=='sst':
        dyn['vdc_min']={c:float(d['vdc'][int(round(0.9/dt)):,c].min()) for c in range(8)}
        dyn['iin_max']={c:float(d['iin'][int(round(0.9/dt)):,c].max()) for c in range(8)}
    return R,dyn,rs
if __name__=='__main__':
    out={}
    for n in ('lft','sst'):
        R,dyn,rs=stats(n); out[n]=dict(R={str(k):v for k,v in R.items()},dyn={str(k):v for k,v in dyn.items()})
        print(n)
        for c,r in R.items(): print(f"{sim.NAMES[c][:20]:20s} V {r['vrms']:6.2f} THDv {r['vthd']:5.2f} THDi {r['ithd']:5.1f} TDD {r['tdd']:4.1f} PFsrc {r['pf_src']:.3f}"+(f" srcTHDi {r['src_ithd']:.1f}" if n=='lft' else ''))
        for c,v in dyn.items(): print(c,v)
    import os; os.makedirs('results',exist_ok=True); json.dump(out,open('results/results.json','w'),indent=1)

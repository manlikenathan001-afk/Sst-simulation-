import os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, analysis as ana2, sim
os.makedirs('figures',exist_ok=True)
plt.rcParams.update({'font.family':'serif','font.size':9})
L=np.load('results/lft.npz'); S=np.load('results/sst.npz'); dt=20e-6
t=np.arange(len(L['v']))*dt
# Fig 1: nonlinear load waveform
fig,ax=plt.subplots(1,2,figsize=(7.2,2.8),sharey=True)
i0,i1=int(0.90/dt),int(0.94/dt)
for a,d,n in zip(ax,(L,S),('LFT','SST')):
    a.plot(t[i0:i1]*1000,d['v'][i0:i1,4,0],lw=1); a.set_title(n+' output voltage, phase A'); a.set_xlabel('Time (ms)'); a.grid(alpha=.3)
ax[0].set_ylabel('Voltage (V)'); plt.tight_layout(); plt.savefig('figures/fig1.png',dpi=200); plt.close()
# rms series
rl=ana2.rms1(L['v']).mean(axis=2); rs=ana2.rms1(S['v']).mean(axis=2); tr=(np.arange(len(rl))+int(0.02/dt))*dt
def pan(ax,c,title,ylim=None):
    m=(tr>0.9)&(tr<1.4)
    ax.plot(tr[m],rl[m,c],label='LFT'); ax.plot(tr[m],rs[m,c],label='SST'); ax.set_title(title); ax.set_xlabel('Time (s)'); ax.grid(alpha=.3)
    if ylim: ax.set_ylim(*ylim)
fig,ax=plt.subplots(figsize=(4.8,2.8)); pan(ax,5,'Sudden load change: rms output voltage'); ax.set_ylabel('rms phase voltage (V)'); ax.legend(); plt.tight_layout(); plt.savefig('figures/fig2.png',dpi=200); plt.close()
fig,ax=plt.subplots(1,2,figsize=(7.2,2.8))
pan(ax[0],6,'Voltage sag (0.7 pu source)'); pan(ax[1],7,'Voltage swell (1.2 pu source)'); ax[0].set_ylabel('rms phase voltage (V)'); ax[0].legend(); plt.tight_layout(); plt.savefig('figures/fig3.png',dpi=200); plt.close()
print('ok')

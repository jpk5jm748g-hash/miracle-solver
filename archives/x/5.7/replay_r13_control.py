#!/usr/bin/env python3
"""Independent double-precision replay of the exact-certified stored control."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
import verify_r5_control as R5
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('results'); rows=np.loadtxt(O/'r13_control_candidate.csv',delimiter=',',skiprows=1); A=rows[:,2];N=len(A)-1;h=20/N
m=R5.matrices();u,c,s,d=m['Hu'],m['Hc'],m['Hs'],m['D'];g=m['ground'];H0=u+c
E0=np.vdot(g,H0@g).real;y=np.r_[g,0j];ts=[0]; ds=[np.vdot(g,d@g).real]; works=[0]; energies=[E0]
for j in range(N):
    a=A[j];v=(A[j+1]-a)/h
    def rhs(t,y):
        p=y[:-1];x=a+v*t;H=u+np.cos(x)*c+np.sin(x)*s;dh=-np.sin(x)*c+np.cos(x)*s
        return np.r_[-1j*H@p,v*np.vdot(p,dh@p).real]
    r=solve_ivp(rhs,(0,h),y,rtol=1e-12,atol=1e-14,method='DOP853');assert r.success;y=r.y[:,-1]
    p=y[:-1];H=u+np.cos(A[j+1])*c+np.sin(A[j+1])*s;ts.append((j+1)*h);ds.append(np.vdot(p,d@p).real);works.append(y[-1].real);energies.append(np.vdot(p,H@p).real)
p=y[:-1];W=y[-1].real;E=np.vdot(p,H0@p).real
out=dict(F=float(sum(np.diff(A)**2)/h),D=float(ds[-1]),kinetic_excess=float(np.vdot(p,c@p).real+4),work=float(W),work_ledger_residual=float(E-E0-W),norm_residual=float(abs(np.vdot(p,p).real-1)),max_ledger_residual=float(max(abs(np.array(energies)-E0-np.array(works)))),method='independent floating point DOP853; state certificate separate')
assert abs(out['work_ledger_residual'])<1e-9 and abs(out['D']-R5.TARGET)<1e-6 and out['kinetic_excess']<.019
(O/'r13_control_replay.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
fig,axs=plt.subplots(3,1,figsize=(7.5,6.2),sharex=True)
axs[0].plot(ts,A);axs[0].set_ylabel('Link phase')
axs[1].plot(ts,ds);axs[1].set_ylabel('Doublon/site')
axs[2].plot(ts,np.array(energies)-E0,label='Internal energy increase');axs[2].plot(ts,works,'--',label='Accumulated work');axs[2].set(xlabel='Time ($\\hbar/t_h$)',ylabel='Energy ($t_h$)');axs[2].legend()
for a in axs:a.grid(alpha=.18)
fig.tight_layout();fig.savefig(O/'figure23_r13_control.png',dpi=170);plt.close(fig)

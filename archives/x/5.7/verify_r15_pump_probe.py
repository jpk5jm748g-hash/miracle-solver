#!/usr/bin/env python3
"""R9 twisted cube + total phonon occupation <=1: finite-delay probe.
Numerical finite model only: no new interval certification, stationary or bulk dc claim.
A unit electric impulse at the end of the pump is a step -epsilon in link phase.
"""
import numpy as np, scipy.sparse as sp
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply
from pathlib import Path
import json
from verify_r6 import model
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('results'); n=8; g=.01; U=12.; tau=.4; omega=11.538314; T=2.
m=model((2,2,2),4,4,U=U,twists=[np.pi/2]*3); d=m['dim']; P=9
I=sp.eye(P,format='csr'); hc=sp.kron(m['hc'],I,format='csr'); hs=sp.kron(m['hs'],I,format='csr'); H0=sp.kron(m['base'],I,format='csr')+hc+sp.kron(sp.eye(d),sp.diags([0]+[1]*8),format='csr')
X=np.array([[(u>>j&1)+(v>>j&1)-1 for j in range(n)] for u,v in m['states']]); rr=[];cc=[];vv=[]
for i in range(d):
    for j in range(n):
        if X[i,j]:rr.extend([9*i,9*i+j+1]);cc.extend([9*i+j+1,9*i]);vv.extend([g*X[i,j]]*2)
H0=H0+sp.csr_matrix((vv,(rr,cc)),shape=(d*P,d*P)); J=-hs; K=-hc
p0=np.load(O/'r9_ground_candidate.npy').astype(complex);p0/=np.linalg.norm(p0)
print('dim',len(p0),'projected initial residual',np.linalg.norm(H0@p0-np.vdot(p0,H0@p0)*p0),flush=True)
def phase(t):
    z=t-1.; s=np.sin(np.pi*t/T); return .42*np.exp(-z*z/(2*tau*tau))*s*s*np.cos(omega*z)
def pump(t,y):
    a=phase(t);return -1j*(H0@y+(np.cos(a)-1)*(hc@y)+np.sin(a)*(hs@y))
sol=solve_ivp(pump,(0,T),p0,rtol=1e-10,atol=1e-12,method='DOP853',max_step=.025);assert sol.success
pp=sol.y[:,-1];pp/=np.linalg.norm(pp)
q=expm_multiply(-1j*T*H0,p0); q/=np.linalg.norm(q)
# Evolution of [psi,z] with z=d psi_epsilon/d epsilon at epsilon=0.
B=sp.bmat([[-1j*H0,None],[1j*hs,-1j*H0]],format='csr'); times=np.linspace(0,4,81)
def probe(p,label):
    st=expm_multiply(B,np.r_[p,np.zeros_like(p)],start=0.,stop=4.,num=len(times),endpoint=True)
    vals=[]
    for v in st:
        psi,z=np.split(v,2); vals.append(float((2*np.vdot(z,J@psi).real+np.vdot(psi,K@psi).real)/n))
    del st
    # central finite difference in phase step for two observation times; same exact formula for current.
    checks=[]
    for t in [0.5,2.0]:
        eps=1e-5; yy=[]
        for e in [eps,-eps]:
            He=H0+(np.cos(e)-1)*hc-np.sin(e)*hs
            pe=expm_multiply(-1j*t*He,p)
            Je=-np.sin(e)*hc-np.cos(e)*hs
            yy.append(np.vdot(pe,Je@pe).real/n)
        fd=(yy[0]-yy[1])/(2*eps); v=vals[int(round(t/.05))]; checks.append(dict(time=t,finite_difference=float(fd),tangent=v,abs_error=float(abs(fd-v))))
    assert max(c['abs_error'] for c in checks)<1e-6
    out=dict(label=label,D=float(m['D']@np.sum(abs(p.reshape(d,P))**2,axis=1)),sigma_t0=vals[0],sigma_t05=vals[10],sigma_t2=vals[40],sigma_t4=vals[-1],finite_difference_checks=checks,finite_window_Abel={str(e):float(np.trapezoid(np.exp(-e*times)*vals,times)) for e in [.25,.5,1.,2.]})
    print(out,flush=True);return out,np.array(vals)
r1,v1=probe(q,'unpumped');r2,v2=probe(pp,'pumped');np.savetxt(O/'r15_probe_response.csv',np.c_[times,v1,v2],delimiter=',',header='delay,unexcited,excited',comments='')
(O/'r15_pump_probe.json').write_text(json.dumps(dict(scope='twisted finite cube with total phonon cutoff 1 and R9 projected ground candidate; numerical tangent and finite differences only',dimension=d*P,probe_window=4,unpumped=r1,pumped=r2),indent=2)+'\n')
fig,ax=plt.subplots(figsize=(7,3.4));ax.plot(times,v1,label='Unpumped');ax.plot(times,v2,label='Pumped');ax.set(xlabel='Delay ($\hbar/t_h$)',ylabel='Impulse response/site');ax.axhline(0,color='.3',lw=.7);ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(O/'figure26_r15_probe.png',dpi=170)

#!/usr/bin/env python3
"""R6 resonant finite cube pump scan and coherent finite-time probe verification."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify_r6 import model,ham,ground,run,with_phonon,expval,obs

def lanczos(H,v,steps=60):
    norm=np.linalg.norm(v);q=v/norm;Q=[];d=[];b=[];old=np.zeros_like(q);beta=0.
    for k in range(steps):
        Q.append(q);w=H@q-beta*old;alpha=np.vdot(q,w).real;d.append(alpha);w-=alpha*q
        # full double reorthogonalization
        for _ in range(2):
            for z in Q:w-=np.vdot(z,w)*z
        beta=np.linalg.norm(w)
        if beta<1e-11 or k==steps-1:break
        b.append(beta);old=q;q=w/beta
    E,V=eigh_tridiagonal(d,b);weights=norm**2*abs(V[0])**2
    return E,weights

def probe(m,p):
    H=ham(m,0);hc=m['hc'];hs=m['hs'];t0,t1=0.,4.;t=np.linspace(t0,t1,101)
    # smooth, exactly zero endpoints; current measured inside probe and after
    def f(t):return np.sin(np.pi*t/t1)**2*np.cos(2.5*t)
    def rhs(t,y):
        s,z=np.split(y,2);return np.r_[-1j*(H@s),-1j*(H@z+f(t)*(hs@s))]
    so=solve_ivp(rhs,(t0,t1),np.r_[p,np.zeros_like(p)],t_eval=t,rtol=8e-11,atol=8e-13,method='DOP853');assert so.success
    y,z=np.split(so.y,2,axis=0);a=np.array([-2*np.vdot(z[:,j],hs@y[:,j]).real+f(t[j])*expval(y[:,j],hc) for j in range(len(t))]);eps=1e-4
    def direct(e):
        def rhs(t,y):return -1j*(ham(m,e*f(t))@y)
        s=solve_ivp(rhs,(t0,t1),p,t_eval=t,rtol=8e-11,atol=8e-13,method='DOP853');assert s.success
        return np.array([expval(v,hc*np.sin(e*f(ti))-hs*np.cos(e*f(ti))) for ti,v in zip(t,s.y.T)])
    b=(direct(eps)-direct(-eps))/(2*eps);err=float(np.max(abs(a-b)));assert err<2e-5
    return dict(max_absolute_probe_discrepancy=err,max_abs_response=float(max(abs(a))),epsilon=eps),np.c_[t,a,b]

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('results'));out=ap.parse_args().out;out.mkdir(exist_ok=True,parents=True)
    m=model((2,2,2),4,4,U=12,twists=[np.pi/2]*3);H=ham(m,0);e,g,r=ground(H);v=m['hs']@g;v-=g*np.vdot(g,v);E,w=lanczos(H,v);omega=float(E[np.argmax(w)]-e);print('resonance',omega,flush=True)
    table=[];series=[];picked=None
    for A in (.15,.42,.7):
        for tau in (.55,.85,1.1):
            q,_,p,t,d=run(m,A,tau,omega,initial=g);table.append(q);print('scan',A,tau,q['D_final'],q['work'],flush=True)
            if A==.42 and tau==.85:picked=p;series.append(('Electronic resonant pump',t,d))
    result,arr=probe(m,picked);np.savetxt(out/'r6_cube_probe.csv',arr,delimiter=',',header='time,tangent_current,finite_difference_current',comments='');print('probe',result,flush=True)
    m3=with_phonon(m,3);_,g3,r=ground(ham(m3,0));p0=np.zeros((m['dim'],7),complex);p0[:,:3]=g3.reshape(m['dim'],3);m7=with_phonon(m,7)
    q,_,p,t,d=run(m7,.42,.85,omega,initial=p0.ravel());series.append(('Selected phonon M=7',t,d));print('resonant phonon',q,flush=True)
    fig,ax=plt.subplots(1,2,figsize=(8.2,3.7));
    for lab,t,d in series:ax[0].plot(t,d,label=lab)
    ax[0].set(xlabel='Time (hbar/t_h)',ylabel='Doublon/site');ax[0].legend(fontsize=7)
    ax[1].plot(arr[:,0],arr[:,1],label='Tangent response');ax[1].plot(arr[:,0],arr[:,2],'--',label='Direct central difference');ax[1].set(xlabel='Probe time (hbar/t_h)',ylabel='Current derivative');ax[1].legend(fontsize=7)
    fig.tight_layout();fig.savefig(out/'figure15_cube_resonance_probe.png',dpi=180);plt.close(fig)
    data={'resonance':omega,'lanczos_weight_sum_error':float(abs(w.sum()-np.vdot(v,v).real)),'optical_lines':[{'gap':float(x-e),'weight':float(y)} for x,y in zip(E,w) if y>1e-7],'scan':table,'resonant_phonon':q,'probe':result,'all_assertions_passed':True};(out/'r6_resonance.json').write_text(json.dumps(data,indent=2)+'\n');print('R6 RESONANCE PASS',flush=True)
if __name__=='__main__':main()

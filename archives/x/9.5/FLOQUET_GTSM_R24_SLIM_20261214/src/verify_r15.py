#!/usr/bin/env python3
"""R15 finite precision cross-checks; analytic proof in main.tex."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, eigvalsh, expm, solve
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import quad
from functools import reduce
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1.])]
P=[np.asarray(a,dtype=complex) for a in P]
def op(n, sites):
    return reduce(np.kron,[P[sites.get(i,0)] for i in range(n)])
def vec(a):return a.reshape(-1,order='F')
def mat(a,d):return a.reshape((d,d),order='F')
def ad(a):
    d=len(a);return np.kron(np.eye(d),a)-np.kron(a.T,np.eye(d))
def dissip_adj(a):
    d=len(a);b=a.conj().T@a
    return np.kron(a.T,a.conj().T)-.5*(np.kron(np.eye(d),b)+np.kron(b.T,np.eye(d)))
def Hring(n):
    return sum(-.63*op(n,{i:3,(i+1)%n:3}) for i in range(n)) + sum((.27+.013*i)*op(n,{i:1})+.11*op(n,{i:3}) for i in range(n))
def davies(n,beta,gamma=.19):
    h=Hring(n);es,u=eigh(h);d=len(es);nu=es[:,None]-es[None,:];nf=vec(nu);mask=abs(nf[:,None]-nf[None,:])<1e-9
    # At beta=0, secular average is exactly the equal-frequency mask of the unsecularized dissipator.
    d0=np.zeros((d*d,d*d),complex)
    for i in range(n):
        for p in (1,3):
            a=u.conj().T@op(n,{i:p})@u
            d0+=gamma*dissip_adj(a)
    sec=d0*mask
    if beta==0:
        gap=float(-eigvalsh((sec+sec.conj().T)/2)[-2]);return {'n':n,'beta':beta,'gap':gap,'bound':2*gamma,'hermiticity':float(np.linalg.norm(sec-sec.conj().T))}
    weights=np.exp(-beta*(es-es.min()));weights/=sum(weights)
    w=np.repeat(weights,d); sq=np.sqrt(w)
    # Independently build the Bohr-component generator at beta>0.
    dd=np.zeros_like(sec)
    for i in range(n):
        for p in (1,3):
            a=u.conj().T@op(n,{i:p})@u
            fs=np.unique(np.round(nu,10))
            for f in fs:
                af=np.where(abs(nu-f)<1e-9,a,0)
                if np.linalg.norm(af)<1e-12:continue
                dd+=gamma*np.exp(-beta*f/2)*dissip_adj(af)
    s=dd*sq[:,None]/sq[None,:]
    gap=float(-eigvalsh((s+s.conj().T)/2)[-2]);bound=float(2*gamma*np.exp(-1.5*beta*(es.max()-es.min())))
    return {'n':n,'beta':beta,'gap':gap,'bound':bound,'weighted_hermiticity':float(np.linalg.norm(s-s.conj().T)),'stationarity':float(np.linalg.norm(dd.conj().T@vec(np.diag(weights))))}
def reset_gen(h,n,gamma):
    d=len(h);l=1j*ad(h)
    for i in range(n):
        for p in (1,2,3):l+=gamma/4*dissip_adj(op(n,{i:p}))
    return l
def main():
    out={}
    out['davies']=[davies(n,b) for n,b in [(2,0),(3,0),(4,0),(2,.7),(3,.7)]]
    for r in out['davies']:assert r['gap']>=r['bound']-1e-8 and r.get('weighted_hermiticity',0)<1e-7 and r.get('stationarity',0)<1e-7
    n=4;d=2**n;gam=.23
    h=sum(-.7*op(n,{i:3,(i+1)%n:3})-.4*op(n,{i:1,(i+1)%n:1}) for i in range(n))
    l=reset_gen(h,n,gam);hv=vec(h)
    exactres=float(np.linalg.norm(l@hv+2*gam*hv));assert exactres<1e-10
    rho=np.zeros((d,d),complex);rho[0,0]=1
    t=.83;rt=mat(expm_multiply(t*l.conj().T,vec(rho)),d)
    e0=float(np.trace(rho@h).real/n);e1=float(np.trace(rt@h).real/n);pred=e0*np.exp(-2*gam*t)
    assert abs(e1-pred)<1e-10
    out['noise_floor']={'n':n,'gamma':gam,'t':t,'e0':e0,'e1':e1,'prediction':pred,'operator_residual':exactres,'time_error':abs(e1-pred),'noncommuting_bond_norm':float(np.linalg.norm(op(n,{0:3,1:3})@op(n,{1:1,2:1})-op(n,{1:1,2:1})@op(n,{0:3,1:3})))}
    # Noncommuting local Hamiltonian, traceless local probe and exact resolvent vs time integral.
    n=3;d=2**n;h=Hring(n);l=reset_gen(h,n,gam);a=vec(op(n,{0:3}));q=vec(np.eye(d))/np.sqrt(d);Q=np.eye(d*d)-np.outer(q,q.conj());assert np.linalg.norm(l@q)<1e-10
    # Full inverse at zero regularized only on the identity direction, irrelevant to centered A.
    spec=[]
    for v in (0.,.5,1.7,3.):
        x=solve(1j*v*np.eye(d*d)-l+np.outer(q,q.conj()),a)
        r=2*np.vdot(a,x).real/d
        # Stable quadrature using eigendecomposition, cross-check with a direct expm at t=.71.
        ev,V=np.linalg.eig(l);co=(a.conj()@V)*np.linalg.solve(V,a)/d
        corr=lambda t:np.sum(co*np.exp(ev*t))
        integ=2*quad(lambda t:(np.exp(-1j*v*t)*corr(t)).real,0,100,epsabs=1e-9,limit=500)[0]
        tail=2*np.exp(-gam*100)/gam
        assert r>=-1e-9 and abs(r-integ)<tail+1e-8
        spec.append({'nu':v,'resolvent':float(r),'integral_0_100':float(integ),'error':float(abs(r-integ)),'tail_bound':float(tail)})
    direct=np.vdot(a,expm(.71*l)@a)/d
    assert abs(direct-corr(.71))<1e-9
    out['spectrum']={'rows':spec,'correlation_error':float(abs(direct-corr(.71)))}
    # Folding of a crossed seam at every L: physical cycle order, then fold opposing ends.
    for L in range(2,33):
        N=2*L;f=lambda i:min(i,N-1-i)
        assert all(abs(f(i)-f((i+1)%N))<=1 for i in range(N))
        assert max(sum(f(i)==j for i in range(N)) for j in range(L))==2
    out['folding']={'L_checked':[2,32],'max_qubits_per_cell':2,'exact_integer_adjacency':True}
    root=Path(__file__).resolve().parents[1]
    (root/'results/verification_r15.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));print('R15 PASS')
if __name__=='__main__':main()

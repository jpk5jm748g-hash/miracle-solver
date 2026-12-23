#!/usr/bin/env python3
"""Independent operator-algebra spot checks of V197; not simulations of the quartic flow.
Uses real skew-symmetric matrices with cyclic currents, including explicit zero atoms.
Tests Schur complement, time-domain two-system identity, stability and spectral-window integrals.
The proof in the module, not these checks, supplies the universal conclusions.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import null_space, eigh
from scipy.special import roots_legendre

rng = np.random.default_rng(19720261124)
counts = {}
max_err = {}
def check(name, a, b, *, rtol=1e-8, atol=1e-9):
    a,b=np.asarray(a),np.asarray(b)
    assert np.allclose(a,b,rtol=rtol,atol=atol), (name,a,b)
    counts[name]=counts.get(name,0)+1
    max_err[name]=max(max_err.get(name,0.0),float(np.max(np.abs(a-b))))
def le(name, a,b):
    assert a <= b + 1e-9*(1+abs(b)),(name,a,b)
    counts[name]=counts.get(name,0)+1

class Spec:
    def __init__(self,L,u):
        self.L=L; self.u=u/np.linalg.norm(u)
        self.Q=null_space(self.u[None,:]); self.B=self.Q.T@L@self.Q
        self.f=self.Q.T@L@self.u
        self.w,V=eigh(-1j*L); self.wt=np.abs(V.conj().T@self.u)**2
        self.s,X=eigh(-1j*self.B); self.sw=np.abs(X.conj().T@self.f)**2
        self.A2=float(self.wt@(self.w**2)); self.A4=float(self.wt@(self.w**4))
        check('current probability mass',self.wt.sum(),1)
        check('compression skew symmetry',self.B+self.B.T,np.zeros_like(self.B))
        check('force mass',self.sw.sum(),self.A2)
        check('force second moment',self.sw@(self.s**2),self.A4-self.A2**2)
    def c(self,t,k=0):
        return np.real(np.sum(np.exp(1j*np.asarray(t)[...,None]*self.w)*self.wt*(1j*self.w)**k,axis=-1))
    def h(self,t):
        return np.sum(np.cos(np.asarray(t)[...,None]*self.s)*self.sw,axis=-1)
    def I(self,r):
        return float(np.sum(self.sw/(r*r+self.s**2)))
    def a(self,r):
        return float(np.sum(self.wt*r*r/(r*r+self.w**2)))
    def resolvent_tests(self,r):
        c=self.u@np.linalg.solve(r*np.eye(len(self.u))-self.L,self.u)
        M=self.f@np.linalg.solve(r*np.eye(len(self.f))-self.B,self.f)
        check('actual matrix Schur',c,1/(r+M),rtol=3e-8)
        check('compressed spectral inverse moment',M/r,self.I(r),rtol=3e-8)
        check('normalized Abel inverse',self.a(r)*(1+self.I(r)),1,rtol=3e-8)
        le('Jensen lower bound',r*r/(r*r+self.A2),self.a(r))
        # Integrate the stepwise cumulative force spectrum exactly over its windows.
        ix=np.argsort(np.abs(self.s)); a=np.abs(self.s[ix]); w=self.sw[ix]; cum=np.cumsum(w)
        inv=1/(r*r+a*a)
        integ=float(np.sum(cum[:-1]*(inv[:-1]-inv[1:]))+cum[-1]*inv[-1])
        check('layer cake integral',integ,self.I(r),rtol=2e-8)

def random_spec(k,atom=False):
    L=np.zeros((2*k+int(atom),2*k+int(atom)))
    for i,w in enumerate(rng.uniform(.15,3,k)):
        L[2*i,2*i+1]=-w; L[2*i+1,2*i]=w
    return Spec(L,rng.normal(size=len(L)))

nodes,weights=roots_legendre(32); z=(nodes+1)/2; W=weights/2
for trial in range(48):
    A=random_spec(1+trial%5,bool(trial%2)); B=random_spec(1+(trial+2)%5,bool((trial+1)%2))
    A2=max(A.A2,B.A2); A4=max(A.A4,B.A4)
    for r in (.01,.05,.2,.7,1.,3.,10.):
        A.resolvent_tests(r); B.resolvent_tests(r)
        a,b=A.a(r),B.a(r)
        le('inverse stability from spectral difference',abs(A.I(r)-B.I(r)),(1+A2/r**2)**2*abs(a-b))
    for t in (0.,.05,.2,.7,1.5,3.,5.):
        def dc(x,k=0): return A.c(x,k)-B.c(x,k)
        term1=t*np.sum(W*(A.h(t*(1-z))+B.h(t*(1-z)))*dc(t*z,1))
        # Triangle: integrate x in [0,t], y in [0,t-x].
        x=t*z[:,None]; y=(t-x)*z[None,:]
        term2=np.sum(W[:,None]*W[None,:]*t*(t-x)*A.h(x)*B.h(y)*dc(t-x-y))
        check('exact two-system memory convolution',A.h(t)-B.h(t),-dc(t,2)-term1-term2,rtol=2e-8,atol=2e-8)
        # Independent integration-by-parts identity uses direct spectral derivatives.
        for X in (A,B):
            tt=t*(1-z)
            hd=np.sum(-np.sin(tt[:,None]*X.s)*X.s*X.sw,axis=1)
            lhs=t*np.sum(W*X.h(tt)*dc(t*z,1))
            rhs=X.h(0)*dc(t)+t*np.sum(W*hd*dc(t*z))
            check('causal integration by parts',lhs,rhs,atol=2e-8)
# Exactly known endpoint models: atom-free current, atom in compressed force;
# and current with zero-frequency fraction d in a one-oscillator plus zero mode.
for w in (.3,1.,2.,5.):
    A=Spec(np.array([[0.,-w],[w,0.]]),np.array([1.,0.]))
    for r in (.001,.01,.1,1.):
        check('zero-current-atom / force-atom endpoint',A.I(r),w*w/r**2,rtol=1e-9)
    for d in (.05,.2,.5,.8,.95):
        B=Spec(np.array([[0.,-w,0.],[w,0.,0.],[0.,0.,0.]]),np.array([np.sqrt(1-d),0.,np.sqrt(d)]))
        check('finite inverse moment equals Drude fraction',B.I(0),(1-d)/d,rtol=1e-9)
        check('compressed force atom-free in finite inverse endpoint',np.sum(B.sw[np.abs(B.s)<1e-10]),0.)

report={'version':'V197','date_kst':'2026-11-24','status':'PASS',
        'total_checks':sum(counts.values()),'checks_by_type':counts,'max_absolute_errors':max_err,
        'scope':'Finite-dimensional synthetic skew-generator algebra only; not original Hamiltonian trajectory simulations. The inherited V155/V156 transfer and uniform moments, plus the written proof, establish the physical finite-to-bulk theorem.',
        'bulk_Drude_zero':'NOT CLOSED','actual_inverse_moment_divergence':'NOT CLOSED'}
Path(__file__).with_name('V197_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))

#!/usr/bin/env python3
"""Exact Pauli-polynomial algebra; optional finite-volume floating-point spectral cross-check.
Run: python verify.py. No external solver/API; exact integer/rational traces are authoritative.
"""
from fractions import Fraction as F
from collections import defaultdict
from pathlib import Path
import csv, json, math, platform
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
# Pauli strings: 0=I, 1=X, 2=Y, 3=Z. Coefficients real fractions for Hermitian polynomials.
def add(*ps):
    out=defaultdict(F)
    for p in ps:
        for k,v in p.items(): out[k]+=v
    return {k:v for k,v in out.items() if v}
def scale(p,c): return {k:v*c for k,v in p.items() if v*c}
def term(n, sites, c):
    s=[0]*n
    for x,a in sites.items(): s[x%n]=a
    return {tuple(s):F(c)} if c else {}
def mulstr(a,b):
    s=[]; phase=0
    for x,y in zip(a,b):
        if x==0: s.append(y)
        elif y==0: s.append(x)
        elif x==y: s.append(0)
        else:
            s.append(6-x-y); phase+=(1 if (x,y) in [(1,2),(2,3),(3,1)] else -1)
    return tuple(s),phase%4
def icomm(a,b):
    out=defaultdict(F)
    for p,c in a.items():
        for q,d in b.items():
            r,ph=mulstr(p,q)
            if ph%2: out[r]+=(-2 if ph==1 else 2)*c*d
    return {k:v for k,v in out.items() if v}
def norm2(p): return sum((v*v for v in p.values()),F(0))
def model(n,name):
    pars={'XXZ':((1,1,2),0,0),'tilted_Ising':((0,0,1),1,F(1,2)), 'commuting_Ising':((0,0,1),0,F(1,2))}
    a,g,b=pars[name]; h=[]
    for x in range(n):
        y=(x+1)%n
        h.append(add(*(term(n,{x:k,y:k},a[k-1]) for k in (1,2,3)),
            term(n,{x:1},F(g,2)),term(n,{y:1},F(g,2)),term(n,{x:3},F(b,2)),term(n,{y:3},F(b,2))))
    j=[icomm(h[x],h[(x+1)%n]) for x in range(n)]
    H=add(*h); J=add(*j)
    for x in range(n): assert icomm(H,h[x])==add(j[(x-1)%n],scale(j[x],-1))
    return H,J,h,j
pauli=[np.eye(2,dtype=complex),np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]],complex),np.diag([1,-1]).astype(complex)]
def dense(p,n):
    out=np.zeros((2**n,2**n),complex)
    for s,c in p.items():
        v=np.array([[1]],complex)
        for k in s: v=np.kron(v,pauli[k])
        out+=float(c)*v
    return out
names=['XXZ','tilted_Ising','commuting_Ising']
rows=[]; checks=[]; spec=[]
for name in names:
    for n in (6,8,12,16):
        H,J,h,j=model(n,name); A=icomm(H,J); B=icomm(H,A)
        chi,m0,m2,m4=(norm2(p)/n for p in (H,J,A,B))
        if name=='XXZ': assert not A and m0==72 and chi==6
        if name=='commuting_Ising': assert not J
        if name=='tilted_Ising':
            def trans(P,Q): return add(*(term(n,{x:P,(x+1)%n:Q},1) for x in range(n)))
            assert J==add(trans(2,3),scale(trans(3,2),-1))
            assert A==add(trans(1,3),scale(trans(3,1),-1))
            assert B==add(scale(trans(1,2),2),scale(trans(2,1),-2),trans(3,2),scale(trans(2,3),-1))
        assert m0*m4>=m2*m2
        rows.append(dict(model=name,L=n,chi=str(chi),m0=str(m0),m2=str(m2),m4=str(m4),current_conserved=not A))
        if n==8 and name=='XXZ':
            # Reshetikhin local telescoping identity with icomm squared: minus the double commutator.
            a=(1,1,2)
            for x in range(n):
                Bx=add(*(term(n,{x:k,(x+1)%n:k},4*a[k-1]*sum(a[l-1]**2 for l in (1,2,3) if l!=k)) for k in (1,2,3)))
                y=(x+1)%n
                By=add(*(term(n,{y:k,(y+1)%n:k},4*a[k-1]*sum(a[l-1]**2 for l in (1,2,3) if l!=k)) for k in (1,2,3)))
                assert icomm(add(h[x],h[y]),j[x])==add(Bx,scale(By,-1))
    for n in (6,8):
        H,J,_,_=model(n,name); hd=dense(H,n); jd=dense(J,n)
        E,U=np.linalg.eigh(hd); jj=U.conj().T@jd@U
        omega=E[:,None]-E[None,:]; w=np.abs(jj)**2/(n*2**n)
        exact=next(r for r in rows if r['model']==name and r['L']==n)
        moments=[float(np.sum(w*omega**k)) for k in (0,2,4)]
        target=[float(F(exact[k])) for k in ('m0','m2','m4')]
        errs=[abs(a-b)/max(1,abs(b)) for a,b in zip(moments,target)]
        assert max(errs)<1e-9
        res=float(np.linalg.norm(hd@U-U*E)/max(1,np.linalg.norm(hd)))
        orth=float(np.linalg.norm(U.conj().T@U-np.eye(len(E)))/len(E)**.5)
        checks.append(dict(model=name,L=n,eigen_residual=res,orthogonality=orth,relative_moment_errors=errs))
        for eta in (0.1,0.25,0.5,1.,2.,4.,8.):
            m0,m2,m4=target
            lo=m0*eta/(eta*eta+m2/m0) if m0 else 0.
            hi=m0/eta-m2*m2/(eta*(eta*eta*m2+m4)) if m2 else m0/eta
            val=float(np.sum(w*eta/(eta*eta+omega*omega)))
            assert lo-1e-8*max(1,hi)<=val<=hi+1e-8*max(1,hi)
            spec.append(dict(model=name,L=n,eta=eta,lower=lo,abel=val,upper=hi))
        if n==8:
            ts=np.linspace(0,4,101); cf=np.array([np.sum(w*np.cos(omega*t)) for t in ts]);
            plt.plot(ts,cf/target[0] if target[0] else cf,label=name.replace('_',' '))
plt.xlabel('Time (inverse coupling units)'); plt.ylabel('Normalized current correlation (zero if current vanishes)'); plt.legend(); plt.grid(alpha=.2); plt.tight_layout(); plt.savefig(ROOT/'correlations.pdf'); plt.close()
for fname,data in [('moments.csv',rows),('abel.csv',spec)]:
    with open(ROOT/fname,'w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
fig,ax=plt.subplots(figsize=(6.2,3.6)); d=[r for r in spec if r['model']=='tilted_Ising' and r['L']==8]; x=[r['eta'] for r in d];
ax.fill_between(x,[r['lower'] for r in d],[r['upper'] for r in d],alpha=.22,label='Exact moment bounds'); ax.plot(x,[r['abel'] for r in d],'o-',label='Finite spectral calculation');ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Abel rate');ax.set_ylabel('Reduced conductivity');ax.legend();fig.tight_layout();fig.savefig(ROOT/'bounds.pdf');plt.close(fig)
summary={'exact_checks':'PASS','finite_spectral_checks':'PASS (floating point, not interval arithmetic)','python':platform.python_version(),'numpy':np.__version__,'checks':checks,'max_relative_moment_error':max(max(r['relative_moment_errors']) for r in checks),'max_eigen_residual':max(r['eigen_residual'] for r in checks),'max_orthogonality':max(r['orthogonality'] for r in checks),'external_solver':'not used; local direct Pauli algebra and finite matrix diagonalization'}
(ROOT/'verification.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2));print(*rows,sep='\n')

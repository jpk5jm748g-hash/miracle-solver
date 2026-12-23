#!/usr/bin/env python3
"""Independent finite-graph identities and abstract spectral tests for V186.
No numerical experiment is treated as a thermodynamic/mixing proof."""
import numpy as np, math, json
from pathlib import Path
rng=np.random.default_rng(20261116)
count=0
maxerr=0.

def close(a,b,rtol=2e-11,atol=2e-11):
    global count,maxerr
    err=abs(float(a)-float(b))
    maxerr=max(err,maxerr)
    if not np.isclose(a,b,rtol=rtol,atol=atol):
        raise AssertionError((a,b,err))
    count+=1

def s_map(N,twisted):
    v=N**3
    perm=np.empty(v,dtype=int)
    def idx(x,y,z):return ((x*N)+y)*N+z
    for x in range(N):
        for y in range(N):
            for z in range(N):
                a=(x+1)%N
                y2=(-y)%N if twisted and x==N-1 else y
                perm[idx(x,y,z)]=idx(a,y2,z)
    assert sorted(perm.tolist())==list(range(v))
    prev=np.argsort(perm)
    for i in range(v):
        assert perm[i] != prev[i] and perm[i] != i
    return perm,prev

for N in range(3,9):
 for twisted in (False,True):
  V=N**3
  perm,prev=s_map(N,twisted)
  for g in (0.0,0.07,0.41,1.3):
   Omega=1.3;T=0.9; nu=0.8
   for i in range(35):
    q=rng.normal(size=V)*0.8
    p=rng.normal(size=V)*math.sqrt(T)
    delta=q[perm]-q
    W=Omega**2*delta+g*delta**3
    Wprev=W[prev]
    j=-(p*(W+Wprev)).sum()/(2*math.sqrt(V))
    lb=(p*(Wprev-W)).sum()/(2*math.sqrt(V))
    jl=-(p*W).sum()/math.sqrt(V)
    jr=-(p[perm]*W).sum()/math.sqrt(V)
    close(jl,j+lb);close(jr,j-lb)
    # Momentum-integrated exact Ward and static Pythagoras, at every fixed q.
    cov=T*np.dot(W+Wprev,Wprev-W)/( -4*V)   # j dot Lb
    close(cov,0.,atol=1e-11)
    normj=T*np.dot(W+Wprev,W+Wprev)/(4*V)
    normlb=T*np.dot(Wprev-W,Wprev-W)/(4*V)
    normjl=T*np.dot(W,W)/V
    close(normjl,normj+normlb)
    for th in (-3.,-1.,0.,1.,2.5):
      ntheta=T*np.dot((-(W+Wprev)+th*(Wprev-W)),(-(W+Wprev)+th*(Wprev-W)))/(4*V)
      close(ntheta,normj+th*th*normlb)
    # Uniform monotonic quartic force pointwise.
    close(float(np.min((Wprev-W)**2-Omega**4*(delta[prev]-delta)**2))>=-1e-9, True)

# Abstract spectral transfer for arbitrary real skew-adjoint generators.
for size in (6,9,12):
 for i in range(30):
  M=rng.normal(size=(size,size))
  L=(M-M.T)/2
  b=rng.normal(size=size)
  j=rng.normal(size=size)
  j=j-(np.dot(j,L@b)/(np.linalg.norm(L@b)**2))*(L@b)
  assert abs(np.dot(j,L@b))<1e-10
  H=1j*L  # Hermitian: i L, eigenvalues real (sign is irrelevant for windows)
  lam,U=np.linalg.eigh(H)
  for r in (0.03,0.1,0.7,2.0):
   Pf=U[:,abs(lam)<=r]@U[:,abs(lam)<=r].conj().T
   Q=U@np.diag(r*r/(r*r+lam*lam))@U.conj().T
   for th in (-2.,0.5,1.3):
    jt=j+th*(L@b)
    p0=float(np.linalg.norm(Pf@j))
    pt=float(np.linalg.norm(Pf@jt))
    assert abs(pt-p0)<=abs(th)*r*np.linalg.norm(b)+2e-10
    f0=float(np.real(np.vdot(j,Q@j)))
    ft=float(np.real(np.vdot(jt,Q@jt)))
    assert abs(ft-f0)<=2*abs(th)*r*np.linalg.norm(b)*math.sqrt(f0)+th*th*r*r*np.linalg.norm(b)**2+2e-9
    count+=2

obj={'result':'PASS','tests':count,'max_abs_identity_error':maxerr,'graphs':['T3','reflected Möbius'], 'N_range':[3,8],'g':[0.,0.07,0.41,1.3], 'note':'Finite algebra and spectral inequalities only; the genuine D_g=0 and DC limit are not proved.'}
Path('V186_VERIFICATION.json').write_text(json.dumps(obj,indent=2)+'\n')
print(json.dumps(obj,indent=2))

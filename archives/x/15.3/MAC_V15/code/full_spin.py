#!/usr/bin/env python3
"""Full 2-electron/2-nuclear spin benchmark; synthetic angular frequencies in us^-1."""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
ROOT=Path(__file__).resolve().parents[1]
I=np.eye(2); pauli=[np.array([[0,1],[1,0]],complex)/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5])]
def embed(j,x):
    out=np.array([[1.]])
    for k in range(4): out=np.kron(out,x if k==j else I)
    return out
s1,s2,i1,i2=[[embed(j,x) for x in pauli] for j in range(4)]
U=[a+b for a,b in zip(s1,s2)]; D=[a-b for a,b in zip(s1,s2)]
Id=np.eye(16); P=Id/4-sum(a@b for a,b in zip(s1,s2)); Q=Id-P
H0=.8*U[2]+.5*sum(a@b for a,b in zip(s1,s2))+sum(u@(.24*a+.16*b) for u,a,b in zip(U,i1,i2))
V=sum(d@(a-b) for d,a,b in zip(D,i1,i2)); C=np.sqrt(.15/2)*(P-Q); CdC=C.conj().T@C
T=4.; ke=.03; t=np.linspace(0,T,2001); phase=4.921828490624009

def rates(t):
    p=np.cos(2*np.pi*t+phase); return np.exp(.2*p),.7*np.exp(-.12*p)
def envelope(t):
    sol=solve_ivp(lambda x,w:(rates(x)[0]+ke)*w-rates(x)[0],(T,0),[0.],rtol=2e-12,atol=2e-14,dense_output=True,method='DOP853')
    return sol.sol(t)[0]
W=envelope(t); ks,kt=rates(t); coef=ks*(1-W)+kt*W
rows=[]
for eta in [0.,.01,.03,.1,.3]:
    H=H0+eta*V; eps=np.linalg.norm(Q@H@P,2)
    def rhs(t,y):
        r=y[:256].reshape(16,16); ks,kt=rates(t); K=ks*P+kt*Q+ke*Id
        dr=-1j*(H@r-r@H)+C@r@C.conj().T-.5*(CdC@r+r@CdC)-.5*(K@r+r@K)
        return np.r_[dr.ravel(),ks*np.trace(P@r),kt*np.trace(Q@r),ke*np.trace(r)]
    y0=np.r_[(P/4).ravel(),[0.,0.,0.]].astype(complex)
    sol=solve_ivp(rhs,(0,T),y0,t_eval=t,rtol=1e-10,atol=1e-12,method='DOP853'); assert sol.success
    rho=sol.y[:256].T.reshape(-1,16,16); yy=sol.y[256:].real; pp=np.einsum('ij,tji->t',Q,rho).real; N=np.trace(rho,axis1=1,axis2=2).real
    bound=np.exp(.2)*eps**2*T**3/3
    defect=W[0]-yy[0,-1]; defect_int=np.trapezoid(coef*pp,t)
    row=dict(eta=eta,epsilon=float(eps),yield_target=float(yy[0,-1]),yield_competing=float(yy[1,-1]),escape=float(yy[2,-1]),remaining=float(N[-1]),selectivity=float(yy[0,-1]/sum(yy[:2,-1])),defect=float(defect),defect_integral=float(defect_int),defect_bound=float(bound),lower_yield=float(max(0,W[0]-bound)),max_triplet=float(pp.max()),ledger_error=float(np.max(abs(N+yy.sum(axis=0)-1))),min_eig=float(min(eigvalsh(r)[0] for r in rho[::20])))
    assert np.max(pp-eps**2*t*t)<1e-9 and defect<=bound+1e-9
    assert abs(defect-defect_int)<1e-6 and row['ledger_error']<1e-9 and row['min_eig']>-1e-9
    assert abs(eps-np.sqrt(3)*eta)<1e-12
    rows.append(row)
assert rows[0]['yield_competing']<1e-12 and abs(rows[0]['yield_target']-W[0])<1e-9
psi=np.array([0,1,-1,0])/np.sqrt(2); d2=[np.kron(a,I)-np.kron(I,a) for a in pauli]; Z=np.stack([d@psi for d in d2],axis=1); assert np.max(abs(Z.conj().T@Z-np.eye(3)))<1e-14
res=dict(dimension=16,nuclear_spins=2,sharp_envelope=float(W[0]),rows=rows,tests='PASS',note='Synthetic common-bath hyperfine coupling; exact symmetry not asserted for any actual molecule. Ordinary floating-point diagnostics, not interval ODE proofs.')
(ROOT/'results/full_spin.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))

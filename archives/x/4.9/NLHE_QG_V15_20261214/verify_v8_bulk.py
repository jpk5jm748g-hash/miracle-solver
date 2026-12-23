"""Finite-box floating-point diagnostics for the V8 bounded-derivation theorem.
No Monte Carlo mean or eta->0 extrapolation is certified here.
"""
import numpy as np, csv
from scipy.linalg import eigh
from scipy.special import expit, zeta
from pathlib import Path
P=Path(__file__).parent
rng=np.random.default_rng(20261127)
beta=4.;eta=.25;mu=1.4162
J1=J2=Jx=1.; m1=beta/4; m2=7*zeta(3)*beta**2/(2*np.pi**3)
M=(m1+m2)/eta**2+2*m1/eta**3
sites0=np.array([(x,y,z) for x in range(5) for y in range(5) for z in range(5)])
d2=((sites0[:,None,:]-sites0[None,:,:])**2).sum(axis=2)
C=.05**2*np.exp(-d2/2); L=np.linalg.cholesky(C)
fields=np.array([L@rng.standard_normal(len(sites0)) for _ in range(4)])
rows=[]
for n in (2,3,4,5):
    idx=np.flatnonzero((sites0<n).all(axis=1)); sites=sites0[idx]; m=len(sites); N=2*m
    ix={tuple(s):i for i,s in enumerate(sites)}
    sx=np.array([[0,1],[1,0]]);sz=np.diag([1,-1]);Tx=np.array([[0,0],[1,0]])
    H=np.kron(np.eye(m),2*sx+3*sz)
    for i,s in enumerate(sites):
        for ax,T in enumerate([Tx,sz/2,-sz/2]):
            q=s.copy();q[ax]+=1;j=ix.get(tuple(q))
            if j is not None:
                H[2*i:2*i+2,2*j:2*j+2]=T;H[2*j:2*j+2,2*i:2*i+2]=T.T
    x,y=np.repeat(sites[:,0],2),np.repeat(sites[:,1],2)
    J=1j*(x[:,None]-x[None,:])*H
    H1=1j*(y[:,None]-y[None,:])*H/eta
    H2=1j*(y[:,None]-y[None,:])*H1/(2*eta)
    for trial in range(len(fields)):
        Hd=H+np.diag(np.repeat(fields[trial,idx],2));E,U=eigh(Hd)
        f=expit(-beta*(E-mu)); Y=U.T@(y[:,None]*U);X=U.T@(x[:,None]*U)
        Je=U.T@J@U; V1=U.T@H1@U; V2=U.T@H2@U
        gaps=E[:,None]-E[None,:]
        d1=1j*Y*(f[None,:]-f[:,None])
        r1=-d1/(eta+1j*gaps)
        r2=-(1j*(Y@r1-r1@Y))/(2*eta+1j*gaps)
        chi=np.trace(Je@r2).real/m
        # Velocity gauge: J commutes with Y for pure x hoppings.
        v1=-1j*V1*(f[None,:]-f[:,None])/(eta+1j*gaps)
        v2=-1j*((V1@v1-v1@V1)+V2*(f[None,:]-f[:,None]))/(2*eta+1j*gaps)
        chic=np.trace(Je@v2).real/m
        pol=-2*eta*np.trace(X@r2).real/m
        assert abs(chi)<M and abs(chi-chic)<1e-10 and abs(chi-pol)<1e-10
        rows.append([n,trial,chi,chic,abs(chi-chic),abs(chi-pol),M])
with open(P/'bulk_v8.csv','w') as f:
    w=csv.writer(f);w.writerow(['cube_side','draw','length_gauge_per_cell','velocity_gauge_per_cell','gauge_difference','polarization_difference','uniform_analytic_bound']);w.writerows(rows)
print('V8 bulk numerical diagnostic: 16 correlated-disorder finite-box calculations; max gauge difference',max(r[4] for r in rows),'max polarization difference',max(r[5] for r in rows),'bound',M)

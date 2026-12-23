#!/usr/bin/env python3
"""Independent finite-matrix spectral ledger for QSI-29.
Uses an induced eight-spin subgraph, NOT the full periodic 32-spin ground state.
"""
from pathlib import Path
import itertools, json
import numpy as np
from qsi_core import Diamond
root=Path(__file__).resolve().parent
rng=np.random.default_rng(29)
D=Diamond(2); n=8; dim=1<<n
bonds=sorted({tuple(sorted((i,j))) for t in D.tetra for i,j in itertools.combinations(t,2) if i<n and j<n})
bits=np.arange(dim); z=np.array([((bits>>i)&1)-.5 for i in range(n)])
rows=[]
for case in range(6):
    V=np.zeros((dim,dim),complex)
    H0=np.zeros(dim)
    js=[]
    for i,j in bonds:
        a= .25 if case==0 else -.25 if case==1 else .15*(rng.normal()+1j*rng.normal())
        js.append(a); H0+=z[i]*z[j]
        s=bits[((bits>>i)&1)==0]; s=s[((s>>j)&1)==1]
        dst=s^(1<<i)^(1<<j)
        V[dst,s]=-a; V[s,dst]=-np.conj(a)
    H=V+np.diag(H0); E,W=np.linalg.eigh(H); ids=np.where(E-E[0]<1e-10)[0]
    X=W[:,ids]; v=float(np.trace(X.conj().T@V@X).real/len(ids)); energy=np.maximum(E-E[0],0.)
    weights=np.zeros(dim)
    for i in range(n): weights+=np.sum(np.abs(W.conj().T@(z[i,:,None]*X))**2,axis=1)/(len(ids)*n)
    m0=weights.sum(); m1=weights@energy; m2=weights@(energy**2); J=max(abs(a) for a in js); u=-2*v/n
    assert abs(m0-.25)<1e-11 and abs(m1+v/n)<1e-11 and m2<=12*J*J+1e-10
    assert u>0
    inel=weights[energy>1e-10].sum(); band=weights[(energy>=u)&(energy<=96*J*J/u)].sum()
    assert inel>=u*u/(48*J*J)-1e-10 and band>=u*u/(768*J*J)-1e-10
    rows.append(dict(case=case,ground_multiplicity=len(ids),m0=float(m0),m1=float(m1),m2=float(m2),negative_exchange_per_spin=-v/n,ward_residual=abs(m1+v/n),u_from_exchange=u,inelastic_weight=float(inel),band_weight=float(band)))
result=dict(spins=n,bonds=len(bonds),cases=rows,maximum_ward_residual=max(r['ward_residual'] for r in rows),scope='Induced subgraph numerical moment/measure audit; u here is inferred from actual exchange expectation, not a full-lattice variational bound.')
(root/'data/ground_spectral_R29_certificate.json').write_text(json.dumps(result,indent=2)+'\n'); print('PASS: 6 finite-matrix spectral audits; max Ward residual',result['maximum_ward_residual'])

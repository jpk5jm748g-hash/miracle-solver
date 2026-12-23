"""Independent direct Liouville-space control of spectral one-switch code."""
import numpy as np
import r4_full_spin as r4
import r3_spin as r3
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
rowsA=r3.A[:1];rowsB=[];b=np.array([.05,0.,0.]);h,plus,minus,Z=r4.make(rowsA,rowsB,b,1,1.8,0);g,_,_,_=r4.make(rowsA,rowsB,b,1.01,2,5);d=len(h)
W=np.zeros((d,Z),complex);W[plus,np.arange(Z)]=1/np.sqrt(2);W[minus,np.arange(Z)]=-1/np.sqrt(2);P=W@W.conj().T;delta=P/Z-np.eye(d)/d;I=np.eye(d);L=lambda H:1j*(np.kron(I,H)-np.kron(H.T,I));v=delta.ravel(order='F');l0=L(h);l1=L(g);errs=[]
rows,checks=r4.run_pair(rowsA,rowsB,b)
for gamma,lam,p,_,_ in rows:
    r=1+gamma; x=np.linalg.solve((r+lam)*np.eye(d*d)+l0,v);y=np.linalg.solve(r*np.eye(d*d)+l1,lam*x);pd=.25+np.trace(P@(x+y).reshape((d,d),order='F')).real;errs.append(abs(p-pd))
assert max(errs)<1e-12
(ROOT/'r4_crosscheck.json').write_text(json.dumps(dict(d=d,max_abs_error=max(errs),cases=len(errs)),indent=2)+'\n');print(errs)

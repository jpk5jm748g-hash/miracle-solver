#!/usr/bin/env python3
"""Independent positive zero-mode benchmark: free untwisted periodic 3-site fermions.
Shows why dropping the reactive delta under beta->0 misses the tracial spectrum.
"""
import json
import numpy as np
from pathlib import Path
N=3; D=1<<(2*N)
def hop(bit,src,dst):
    if not (bit>>src&1) or (bit>>dst&1):return None
    sign=(-1)**((bit&((1<<src)-1)).bit_count())
    mid=bit^(1<<src)
    sign*=(-1)**((mid&((1<<dst)-1)).bit_count())
    return mid|(1<<dst),sign
H=np.zeros((D,D),complex);J=H.copy();K=H.copy()
for ket in range(D):
    for x in range(N):
        y=(x+1)%N
        for s in range(2):
            res=hop(ket,2*x+s,2*y+s)
            if res:
                i,sgn=res
                H[i,ket]+=-sgn;H[ket,i]+=-sgn
                J[i,ket]+=1j*sgn;J[ket,i]+=-1j*sgn
                K[i,ket]+=sgn;K[ket,i]+=sgn
assert np.max(abs(H@J-J@H))<1e-13
trj=float(np.trace(J@J).real/(D*N))
assert abs(trj-1)<1e-13
E,Q=np.linalg.eigh(H); Je=Q.conj().T@J@Q; Ke=Q.conj().T@K@Q
reg=np.abs(E[None,:]-E[:,None])>1e-10
tr_zero=float(np.sum(abs(Je[~reg])**2)/(D*N))
assert abs(tr_zero-trj)<1e-13
betas=[0.4,0.1,0.025,0.00625]
checks=[]
for b in betas:
    weights=np.exp(-b*(E-E.min()));weights/=weights.sum()
    Kavg=float(np.sum(weights*np.diag(Ke).real)/N)
    Dscaled=Kavg/b
    checks.append({'beta':b,'drude_over_beta':Dscaled,'limit':tr_zero})
assert abs(checks[-1]['drude_over_beta']-tr_zero)<.003
p=Path(__file__).with_name('verified_zero_mode.json')
p.write_text(json.dumps({'case':'free U=0 W=0 untwisted 3 site periodic ring','commutator_norm':float(np.max(abs(H@J-J@H))), 'tracial_zero_mode_mass':tr_zero,'regular_mass':float(np.sum(abs(Je[reg])**2)/(D*N)),'checks':checks},indent=2)+'\n')
print(p.read_text())

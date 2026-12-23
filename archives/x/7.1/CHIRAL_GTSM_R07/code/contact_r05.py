"""Finite cluster surface Green function, positive-imaginary-energy bound.
No real surface electronic structure claimed. Ordinary scalar continued fraction.
"""
from pathlib import Path
import json,math
import numpy as np
ROOT=Path(__file__).resolve().parents[1];rows=[]
for eta in [.1,.25,.5,1.]:
 a=math.log1p(eta/4)
 for N in [16,32,64,128,256]:
  err=0.
  for E in np.linspace(-3,3,301):
   z=E+1j*eta;g=(z-np.sqrt(z*z-4))/2
   if g.imag>0:g=(z+np.sqrt(z*z-4))/2
   r=0j
   for _ in range(N):r=1/(z-r)
   err=max(err,abs(g-r))
  bound=4/eta**2*math.exp(-a*(2*N-1));assert err<=bound+1e-12
  rows.append(dict(eta=eta,N=N,maximum_sample_error=err,analytic_bound=bound))
(ROOT/'verification'/'r05_contact.json').write_text(json.dumps(dict(model='scalar semi-infinite nearest-neighbor chain, hopping=1; 301 energies per row',rows=rows),indent=2)+'\n');print(json.dumps(rows,indent=2))

"""Independent finite matrix spectral measure check (not the rational certificate)."""
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent))
from certify_fourth_rf import certify

cert=certify()['results']
for gam in (1,2,4):
    K=20
    n=np.arange(-K,K+1)
    h=np.diag(n*n)+gam*np.exp(-0.5*(n[:,None]-n[None,:])**2)
    b=h-gam*np.eye(len(n))
    e=np.zeros(len(n));e[K]=1
    a=b@e
    c=b@a
    mu2_1=float(a@a)
    mu4_1=float(c@c)
    mu4_3=3*mu4_1+18*mu2_1**2
    lo=float(cert[str(gam)]['central_fourth_lower'])
    hi=float(cert[str(gam)]['central_fourth_upper'])
    ok=lo-1e-9<=mu4_3<=hi+1e-9
    print('gamma=',gam,'moment4_3d=',format(mu4_3,'.14f'),'certified=',[lo,hi], 'within_double_tolerance=',ok)
    assert ok

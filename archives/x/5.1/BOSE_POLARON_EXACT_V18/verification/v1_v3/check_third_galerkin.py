"""Independent double-precision spectral moments by 1D Fourier Galerkin;
3D spectrum is a tensor sum. Numerically cross-checks the exact rational bounds.
"""
import numpy as np
from scipy.linalg import eigh
from certify_third_rf import certify

def moment(gam,K=22):
    n=np.arange(-K,K+1)
    pot=gam*np.exp(-0.5*(n[:,None]-n[None,:])**2)
    h=np.diag(n*n)+pot
    b=h-gam*np.eye(len(n))
    z=np.zeros(len(n)); z[K]=1
    v=b@z
    second=3*float(v@v)
    third=3*float(v@(b@v))
    return {'gamma':gam,'mu':3*gam,'variance':second,'third_centered':third}
if __name__=='__main__':
    for g in (1,2,4):
        r=moment(g); c=certify(g)
        assert float(c['kappa3_lower'])-1e-10 <=r['third_centered']<=float(c['kappa3_upper'])+1e-10
        print(r,'rational enclosure',c['kappa3_lower'],c['kappa3_upper'])

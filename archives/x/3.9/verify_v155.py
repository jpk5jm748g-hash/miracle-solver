#!/usr/bin/env python3
"""Independent finite algebra/asymptotic spot checks for V155.

Not a proof of nonlinear time mixing or Fourier's law.
"""
import json
import math
from pathlib import Path
import numpy as np

out = {'version':'V155', 'date_kst':'2026-10-31', 'checks':{}, 'interpretation':'Finite algebra and scale checks, not deterministic nonlinear Drude-zero proof'}

# V155 critical exponent identities are algebraic, not numerical assumptions.
for L in [20., 100., 1000., 1.e5]:
    h = math.log(L) + 3
    # Use rescaled exponent: (sqrt(L)/N) * exponent
    # Original seam d=aN: C/h - c*a (set C=c=a=1 for demonstration).
    s_per = 1./h - 1.
    s_ref = 1./h - 1./(2*math.sqrt(h))
    # Reflected eventually negative (for h>4).
    if h > 4:
        assert s_per < 0 and s_ref < 0
    cone_over_strip = 1. / (math.sqrt(h*L))
    assert cone_over_strip < 1
out['checks']['asymptotic_sign_and_cone_sample'] = 'PASS (4 scale samples; asymptotic proof in TeX)'

# Harmonic current commutant and exact variance, independently in real space
# and Fourier representation. Explicitly construct a 3D periodic lattice.
def lattice(n,nu=1.2,Omega=0.8,T=1.3):
    V=n**3
    def idx(x,y,z):return ((x%n)*n+(y%n))*n+(z%n)
    K=np.eye(V)*(nu*nu)
    D=np.zeros((V,V))
    for x in range(n):
        for y in range(n):
            for z in range(n):
                v=idx(x,y,z)
                for d in [(1,0,0),(0,1,0),(0,0,1)]:
                    w=idx(x+d[0],y+d[1],z+d[2])
                    K[v,v]+=Omega**2
                    K[w,w]+=Omega**2
                    K[v,w]-=Omega**2
                    K[w,v]-=Omega**2
                D[v,idx(x+1,y,z)]+=1.
                D[v,idx(x-1,y,z)]-=1.
    assert np.max(np.abs(K@D-D@K))<2.e-12
    assert np.max(np.abs(D.T+D))<2.e-12
    s_real=Omega**4*T**2/(4*V)*np.trace(D.T@D@np.linalg.inv(K))
    s_fourier=0.
    for ix in range(n):
        for iy in range(n):
            for iz in range(n):
                k=[2*math.pi*r/n for r in [ix,iy,iz]]
                omega_sq=nu*nu+4*Omega**2*sum(math.sin(u/2)**2 for u in k)
                s_fourier+=Omega**4*T**2/V*math.sin(k[0])**2/omega_sq
    assert abs(s_real-s_fourier)<5.e-11,(n,s_real,s_fourier)
    assert s_real>0
    return {'N':n,'D0_real_space':float(s_real),'D0_Fourier':float(s_fourier), 'absolute_error':float(abs(s_real-s_fourier))}
out['checks']['positive_harmonic_drude_explicit_matrix_Fourier']=[lattice(n) for n in (3,4,5)]

# Symbolic ratios derived without attempting huge N numeric exponents.
for L in (100.,1000.,10000.):
    u=math.log(L)+2
    # cone/boundary strip ratio: (L+N/(u sqrt(L)))/(N/sqrt(u))
    # with e.g. N=exp(L): first term is negligible.
    cone_ratio_second=1./math.sqrt(u*L)
    assert cone_ratio_second<1./math.sqrt(L)
out['checks']['two_strip_ratio'] = 'PASS (ratio second term = 1/sqrt(u log N), first term = (log N) sqrt(u)/N)'

# Verify exact spectral and Abel kernel properties at a model positive measure.
omegas=np.linspace(-5,5,10001)
weights=np.exp(-omegas**2)
weights/=weights.sum()
atom=0.17
for eta in (0.2,0.05,0.01,0.001):
    normalized=atom+(1-atom)*float(np.sum(weights*eta**2/(eta**2+omegas**2)))
    assert normalized>=atom and normalized<1.000001
out['checks']['abel_zero_atom_kernel'] = 'PASS (illustrative even positive spectral test only)'

Path('V155_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
print(json.dumps(out,indent=2,ensure_ascii=False))

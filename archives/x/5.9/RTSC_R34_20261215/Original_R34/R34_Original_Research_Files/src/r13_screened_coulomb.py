#!/usr/bin/env python3
"""R13: proof-reproduction calculations for a positive lattice-Yukawa Coulomb
kernel on the momentum three-torus. Pairing attraction is NOT asserted to be a
material prediction. Uses positive Bessel/Laplace integral and independent FFT.
"""
from pathlib import Path
import json, math, numpy as np
from scipy.special import i0e, ive
from scipy.integrate import quad
from scipy.fft import fftn
ROOT=Path(__file__).resolve().parent.parent
MU0=.12

def g_bessel(n,kappa):
    # scaled Bessel prevents overflow: exp(-6t) product I_{n_j}(2t)
    return quad(lambda t: math.exp(-kappa*kappa*t)*np.prod([ive(abs(nj),2*t) for nj in n]),
                0,np.inf,epsabs=1e-12,epsrel=1e-12,limit=300)[0]

def lattice_kernel(kappa,N):
    q=2*np.pi*np.arange(N)/N
    s=4*(np.sin(q/2)**2)
    W=1/(kappa*kappa+s[:,None,None]+s[None,:,None]+s[None,None,:])
    return MU0*W/W.mean()

rows=[]
for kappa in [.5,1.,2.,4.,8.]:
    g0=g_bessel((0,0,0),kappa)
    g1=g_bessel((1,0,0),kappa)
    g2=g_bessel((1,1,0),kappa)
    g3=g_bessel((2,0,0),kappa)
    ident=(kappa*kappa+6)*g0-6*g1
    row={'kappa':kappa,'g0':g0,'g100':g1,'g110':g2,'g200':g3,
         'mu_star_uniform':MU0,'mu_star_first_harmonic':MU0*g1/g0,
         'mu_star_110':MU0*g2/g0,'mu_star_200':MU0*g3/g0,
         'lattice_resolvent_identity_residual':ident-1.}
    for N in [24,64,128]:
        W=lattice_kernel(kappa,N)
        wn=fftn(W).real/W.size
        assert wn.min()>-1e-12, (kappa,N,wn.min())
        row[f'fft_N{N}_mu_first']=float(wn[1,0,0])
        row[f'fft_N{N}_min_fourier_coeff']=float(wn.min())
    rows.append(row)
    print(f'kappa={kappa:<5} g0={g0:.12f}  mu1*={MU0*g1/g0:.12f}  identity residual={ident-1:.2g}', flush=True)

(ROOT/'results/r13_screened_coulomb_harmonics.json').write_text(json.dumps({'description':'Positive lattice-Yukawa harmonic theorem, independent Bessel and discrete FFT. Discrete FFT results are not continuum proofs.', 'rows':rows},indent=2))

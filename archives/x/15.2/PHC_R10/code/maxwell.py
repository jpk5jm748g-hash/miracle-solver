#!/usr/bin/env python3
"""Exact planar SPP identities and numerical full-wave isolated-sphere Mie check."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

def sqrt_bounds(x, digits=20):
    scale=10**digits
    n=isqrt(x.numerator*scale*scale//x.denominator)
    l,u=F(n,scale),F(n+1,scale)
    assert l*l<=x<u*u
    return l,u

def csqrt_bounds(a,b):
    assert b>0
    r0,r1=sqrt_bounds(a*a+b*b,26)
    u0=sqrt_bounds((r0+a)/2)[0]; u1=sqrt_bounds((r1+a)/2)[1]
    v0=sqrt_bounds((r0-a)/2)[0]; v1=sqrt_bounds((r1-a)/2)[1]
    return [[str(u0),str(u1)],[str(v0),str(v1)]]

def planar():
    # eps=-3+i; e^{-i omega t}; dielectric eps=1; mu=1; k0=1.
    # k_parallel^2=(7+i)/5, kappa_d^2=(2+i)/5.
    # kappa_m=(3-i) kappa_d. Squared relation and boundary sign exact.
    a,b=F(2,5),F(1,5)
    assert (8*a+6*b,8*b-6*a)==(F(22,5),F(-4,5))
    # passive Drude eps=1-wp^2/(omega*(omega+i gamma)), gamma/omega=1/4
    assert 1-F(17,4)/(1+F(1,16))==-3
    assert F(17,4)*F(1,4)/(1+F(1,16))==1
    return {'eps':[-3,1], 'k_parallel_squared':['7/5','1/5'],
            'k_parallel_bounds_re_im':csqrt_bounds(F(7,5),F(1,5)),
            'kappa_d_bounds_re_im':csqrt_bounds(a,b),
            'boundary_identity':'kappa_m/eps_m + kappa_d = 0; Re kappa_m>0'}

def mie(x,eps,nmax):
    import numpy as np
    from scipy.special import spherical_jn as j,spherical_yn as y
    m=np.sqrt(complex(eps)); n=np.arange(1,nmax+1)
    def psi(z):return z*j(n,z)
    def psip(z):return j(n,z)+z*j(n,z,True)
    xi=x*(j(n,x)+1j*y(n,x)); xip=j(n,x)+1j*y(n,x)+x*(j(n,x,True)+1j*y(n,x,True))
    a=(m*psi(m*x)*psip(x)-psi(x)*psip(m*x))/(m*psi(m*x)*xip-xi*psip(m*x))
    b=(psi(m*x)*psip(x)-m*psi(x)*psip(m*x))/(psi(m*x)*xip-m*xi*psip(m*x))
    w=2*(2*n+1)/x**2
    ext=float(np.sum(w*np.real(a+b))); sca=float(np.sum(w*(abs(a)**2+abs(b)**2)))
    absorption_terms=w*(np.real(a+b)-abs(a)**2-abs(b)**2)
    assert np.all(absorption_terms>=-1e-13)
    ab=float(np.sum(absorption_terms)); assert abs(ext-sca-ab)<1e-12
    return {'Qext':ext,'Qsca':sca,'Qabs':ab,'optical_theorem_residual':ext-sca-ab}

def main():
    data={'planar_spp':planar(),'mie_scope':'full Maxwell isolated homogeneous sphere; diagnostic convergence only, no rigorous infinite-series tail bound'}
    try:
        data['mie']={}
        for x in [0.1,0.3,1.0]:
            rows={str(n):mie(x,-2+1j,n) for n in [8,16,24]}
            data['mie'][str(x)]={'rows':rows,'last_Qabs_change':abs(rows['16']['Qabs']-rows['24']['Qabs'])}
    except ImportError:
        data['mie']='optional scipy/numpy unavailable'
    path=Path(__file__).resolve().parents[1]/'verification'/'maxwell.json'; path.write_text(json.dumps(data,indent=2)+'\n'); print(json.dumps(data,indent=2))
if __name__=='__main__':main()

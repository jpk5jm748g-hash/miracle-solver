#!/usr/bin/env python3
"""FQE V5 analytic-model diagnostics. No device or interval certification."""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy, mpmath as mp
from scipy.constants import c,hbar,m_e,e,epsilon_0,alpha,physical_constants
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.linalg import expm
mp.mp.dps=65
M=mp.mpf('510998.95'); hc=mp.mpf('197.3269804'); P=lambda K:mp.sqrt(K*(2*M+K))
muB=physical_constants['Bohr magneton in eV/T'][0]; omega=e/hbar
rows=[]
for K in [10,100,1000,200000]:
    p=P(K); p1=P(K-1); Q=p-p1; q=float(Q/hc)*1e9; chi=math.sqrt(q*q-(omega/c)**2)
    sig=.2/chi; B=hbar/(2*e*sig**2); EZ=2*muB*B # g_s=2
    nD=2*epsilon_0*m_e*omega**2/(e*e*chi)
    Dspin=m_e*e/(2*math.pi*hbar*hbar) # density per eV
    ds=mp.mpf(str(Dspin*EZ/nD))
    A=mp.mpf(str(hbar*hbar*q*q/(2*m_e*e)))
    b=mp.mpf(str(hbar*hbar*q*math.sqrt(4*math.pi*nD)/(m_e*e)))
    def split(x):
        diff=min(x,ds); return (x+diff)/2,(x-diff)/2
    assert A+b<1
    def resp(x,W=mp.mpf(1)):
        out=mp.mpf(0)
        for xs in split(x):
            u=b*b*xs; cm=W-A; cp=W+A
            out+=xs/A*(1/(cm+mp.sqrt(cm*cm-u))-1/(cp+mp.sqrt(cp*cp-u)))
        return out
    lo=mp.mpf(0); hi=mp.mpf(1)
    for _ in range(200):
        mid=(lo+hi)/2
        if resp(mid)<1:lo=mid
        else:hi=mid
    x=(lo+hi)/2; xs=split(x); a=float(A)
    independent=0.
    for s in xs:
        bs=float(b*mp.sqrt(s))
        independent+=float(s)/(math.pi*a)*quad(lambda t:math.sqrt(max(0,1-t*t))*2*a/((1-bs*t)**2-a*a),-1,1,epsabs=1e-12,epsrel=1e-12)[0]
    assert abs(independent-1)<1e-10
    assert 1-float((A+b)**2)<=float(x)<=1
    edge=float(A+b*mp.sqrt(max(xs))); norm_s=2*epsilon_0/chi/4*float(-mp.diff(lambda W:resp(x,W),1)-resp(x)); norm_v=epsilon_0*q*q/(2*chi**3)
    h=1/chi; C=lambda l:math.exp(-l*chi*h+(l*chi*sig)**2/2)*ndtr(h/sig-l*chi*sig)+math.exp(l*chi*h+(l*chi*sig)**2/2)*ndtr(-h/sig-l*chi*sig)
    C1,C2=C(1),C(2)
    S=math.sin((math.atan(float(p/M))+math.atan(float(p1/M)))/2)
    a0=S*C1/(1+q/chi)
    D2=float(mp.sqrt(M*M+(p-2*Q)**2)-2*mp.sqrt(M*M+p1*p1)+mp.sqrt(M*M+p*p))
    L0=float(mp.sqrt(M*M+p*p+2*M*mp.mpf(str(EZ)))-mp.sqrt(M*M+p*p))
    L1=float(mp.sqrt(M*M+p1*p1+2*M*mp.mpf(str(EZ)))-mp.sqrt(M*M+p1*p1))
    d=min(D2,L0,L1)
    coeff=math.sqrt(3)*(2+math.pi/(2*a0)*(math.sqrt(3)+math.sqrt(2)+a0))
    w0=.0025*d/coeff; g=a0*w0; T=math.pi*hbar/(2*g*e); X=math.sqrt(3)*w0/d
    loss=.0025/(T*(1+1.5*X)); Qreq=omega/loss
    err=coeff*w0/d+T*loss*(1+1.5*X); assert abs(err-.005)<1e-14
    E0=w0*omega/(c*(1+q/chi)); area=hbar*omega/(4*(norm_s+norm_v)*E0**2)
    # strict 2D approximation screen using an illustrative 1 eV harmonic confinement energy
    ratio=EZ/1.; mass_ratio=1+ratio**2
    # soft eikonal exponent using invariant collinear relative rapidity
    rap=mp.asinh(p/M)-mp.asinh(p1/M); rel=mp.tanh(rap)
    soft=2*mp.mpf(str(alpha))/mp.pi*(rap/rel-1)
    angular=quad(lambda u:float(rel)**2*(1-u*u)/(1-float(rel)*u)**2,-1,1,epsabs=1e-30,epsrel=1e-12)[0]*float(alpha)/(2*math.pi)
    assert abs(angular/float(soft)-1)<1e-8
    overlap=mp.exp(-soft/2*mp.log(10**12))
    rows.append(dict(K_eV=K,B_T=B,zeeman_eV=EZ,spin_polarization=float((xs[0]-xs[1])/x),density_m2=float(x)*nD,density_ratio=float(x),continuum_edge=edge,independent_response_error=abs(independent-1),finite_thickness_mass_ratio_1eV=mass_ratio,C1=C1,C2=C2,spinor_factor=S,vertex_ratio=a0,second_recoil_eV=D2,landau_gap_eV=L0,spectator_gap_eV=d,vertex_w0_eV=w0,projected_g_eV=g,swap_s=T,equal_loss_rate_max_s_inv=loss,Q_min=Qreq,mode_area_m2=area,ballistic_length_m=float(p/(M+K))*c*T,certified_model_no_jump_probability_lower=(1-err)**2,soft_number_log_coefficient=float(soft),soft_overlap_loss_12_decades=float(1-overlap)))
# Finite matrix proxy for the all-level block argument, including a no-jump number loss.
# j=0,1,2,3; each j has 3 transverse states. Degenerate target (j,n)=(0,0),(1,0).
rng=np.random.default_rng(20261202); tests=[]
for strength in [.002,.01,.03]:
    for trial in range(8):
        J=4; D=3; H0=np.diag([max(j-1,0)**2+n for j in range(J) for n in range(D)]).astype(complex)
        W=np.zeros_like(H0)
        for j in range(J-1):
            z=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D)); z/=np.linalg.norm(z,2); z*=strength*math.sqrt(j+1)
            W[(j+1)*D:(j+2)*D,j*D:(j+1)*D]=z; W[j*D:(j+1)*D,(j+1)*D:(j+2)*D]=z.conj().T
        ids=[0,D]; Pmat=np.eye(J*D)[:,ids]; Hpair=Pmat.conj().T@W@Pmat; g=abs(Hpair[1,0]); t=math.pi/(2*g)
        gamma=kappa=1e-3/t; N=np.diag(np.repeat(np.arange(J),D)); Gamma=gamma*np.eye(J*D)+kappa*N
        init=Pmat[:,0]; target=Pmat@expm(-1j*Hpair*t)[:,0]
        u=expm((-1j*(H0+W)-Gamma/2)*t)@init
        d=1; X=math.sqrt(3)*strength/d
        bound=X*(2+t*((math.sqrt(3)+math.sqrt(2))*strength+g))+t/2*((gamma+kappa)+(gamma+2*kappa)*X)
        err=np.linalg.norm(u-target); assert err<=bound+1e-11
        # independent exact matrix X, sharper operator-norm bound
        inv=np.diag([1/z.real if z.real else 0 for z in H0.diagonal()]); Xmat=inv@W@Pmat
        bsharp=2*np.linalg.norm(Xmat,2)+t*(np.linalg.norm(W@Xmat-Xmat@Hpair,2)+np.linalg.norm(Gamma@Xmat,2)/2+np.linalg.norm(Gamma@Pmat,2)/2)
        assert err<=bsharp+1e-11
        tests.append(dict(strength=strength,trial=trial,error=float(err),coarse_bound=bound,sharp_bound=float(bsharp)))
# Gaussian Coulomb self-energy, checked by direct radial integration.
uv=[]
for s in [1e-9,1e-12,1e-15]:
    analytic=e*e/(8*math.pi**1.5*epsilon_0*s)
    # Fourier integral e^2/(4*pi^2*epsilon0*s) * integral exp(-u^2)du
    integrated=e*e/(4*math.pi**2*epsilon_0*s)*quad(lambda x:math.exp(-x*x),0,np.inf)[0]
    assert abs(integrated/analytic-1)<1e-13
    uv.append(dict(sigma_m=s,self_energy_eV=analytic/e,quadrature_relative_error=abs(integrated/analytic-1)))
out=dict(scope='Mathematical model diagnostics; not physical device measurements, full QED, or interval enclosures.',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),matched_sheet=rows,no_jump_proxy_tests=tests,uv=uv)
Path(__file__).with_name('verification_v5.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

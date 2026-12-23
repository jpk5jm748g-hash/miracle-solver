"""Analytic vector TE/TM uniaxial plane-slab benchmark + 4f ray and ideal pupil bounds."""
import math, json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import r03_solver as r
from scipy.special import sici
L=r.L;lam=r.LAM;f=.25; radius=.025; a=.024

def slab(wl,theta,pol):
    # Specified synthetic dielectric, normal optic axis, passive exp(-i omega t) convention.
    k0=2*np.pi/wl; kx=k0*np.sin(theta); nt=1.45+1j*1.4/(2*k0); nz=1.47+1j*.8/(2*k0); et=nt**2; ez=nz**2
    if pol=='TE':kz=np.sqrt(et*k0*k0-kx*kx);Y=kz/k0;Y0=np.cos(theta)
    else:kz=np.sqrt(et*k0*k0-et/ez*kx*kx);Y=et*k0/kz;Y0=1/np.cos(theta)
    w=np.exp(1j*kz*L)
    # a_f at entrance, b_b at exit; fields at entrance a_f+w*b_b and at exit w*a_f+b_b.
    # incident tangential E=1; H normalized by vacuum impedance.
    mat=np.array([[1,-1,-w,0],[-Y0,-Y,Y*w,0],[0,w,1,-1],[0,Y*w,-Y,-Y0]],complex)
    rhs=np.array([-1,-Y0,0,0],complex)
    rf,af,bb,tr=np.linalg.solve(mat,rhs)
    refl=abs(rf)**2; trans=abs(tr)**2
    # Exact absorption integral by two exponential moments, no fine axial quadrature.
    beta=kz.imag; alpha=kz.real; diagonal=-np.expm1(-2*beta*L)/(2*beta) if beta else L
    cross=np.exp(-beta*L)*L*np.sinc(alpha*L/np.pi) # integral exp(i alpha*(2z-L))
    ip=diagonal*(abs(af)**2+abs(bb)**2)+2*np.real(af*bb.conjugate())*cross
    im=diagonal*(abs(af)**2+abs(bb)**2)-2*np.real(af*bb.conjugate())*cross
    absfrac=k0*(et.imag*ip+(ez.imag*abs(kx*et/(kz*ez))**2*im if pol=='TM' else 0))/Y0
    residual=abs(refl+trans+absfrac-1);assert residual<2e-11 and min(refl,trans,absfrac)>=0
    return dict(lambda_nm=wl*1e9,angle_deg=theta*180/np.pi,pol=pol,R=float(refl),T=float(trans),A=float(absfrac),residual=float(residual))

def main():
    P=lambda d:np.array([[1.,d],[0,1.]])
    lens=np.array([[1.,0],[-1/f,1.]])
    M=P(f)@lens@P(2*f)@lens@P(f);assert np.max(abs(M+np.eye(2)))<1e-14
    assert np.max(abs(M@M-np.eye(2)))<1e-14
    # Ideal paraxial coherent imaging pupil cutoff; not full relay lens vignetting.
    NA=radius/math.sqrt(radius**2+f**2);fc=NA/lam;u=a*fc/math.sqrt(2)
    tail=4/(np.pi**2*u) # union bound for square spectrum outside circular pupil
    # smooth sine-apodization norm bound by Plancherel gradient inequality
    # cos(pi*x/a)cos(pi*y/a) supported on square, weak gradient in L2.
    smooth=1/(2*a*a*fc*fc)
    rows=[slab(lam+delta*1e-9,np.deg2rad(deg),pol) for deg in [0,2,5,10] for delta in np.linspace(-.05,.05,201) for pol in ['TE','TM']]
    out=dict(relay_ABCD=M.tolist(),double_ABCD=(M@M).tolist(),ideal_NA=NA,cutoff_cycles_m=fc,sharp_square_one_relay_power_tail_bound=tail,smooth_cosine_one_relay_power_tail_bound=smooth,assumption='paraxial ideal circular low-pass pupil only; not aperture vignetting, coating or real mode restoration',vector=dict(rows=rows,case_count=len(rows),max_energy_residual=max(x['residual'] for x in rows),R_range=[min(x['R'] for x in rows),max(x['R'] for x in rows)],A_range=[min(x['A'] for x in rows),max(x['A'] for x in rows)],material='synthetic complex uniaxial tensor, normal optic axis, n_t=1.45+i*1.4/(2k0), n_z=1.47+i*.8/(2k0); no actual specimen'))
    Path('r06_vector.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='vector'});print({k:v for k,v in out['vector'].items() if k!='rows'})
if __name__=='__main__':main()

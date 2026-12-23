"""Exact vector angular-spectrum layered scatterer in a periodic transverse box.
One-way ideal relay, reflected slab port dumped warm. Linear synthetic tensor only.
"""
import numpy as np, math,json
from pathlib import Path
import r03_solver as r

def coeff(k0,st,pol):
    nt=1.45+1j*1.4/(2*k0);nz=1.47+1j*.8/(2*k0);et=nt**2;ez=nz**2;co=np.sqrt(1-st**2);kx=k0*st
    if pol=='TE':kz=np.sqrt(et*k0*k0-kx*kx);Y=kz/k0;Y0=co
    else:kz=np.sqrt(et*k0*k0-et/ez*kx*kx);Y=et*k0/kz;Y0=1/co
    w=np.exp(1j*kz*r.L);ri=(Y-Y0)/(Y+Y0);af=(2*Y0/(Y+Y0))/(1-ri*ri*w*w);bb=ri*w*af;rf=af+w*bb-1;tf=w*af+bb
    be=kz.imag;al=kz.real;diag=-np.expm1(-2*be*r.L)/(2*be);cross=np.exp(-be*r.L)*r.L*np.sinc(al*r.L/np.pi);ip=diag*(abs(af)**2+abs(bb)**2)+2*np.real(af*bb.conj())*cross;im=diag*(abs(af)**2+abs(bb)**2)-2*np.real(af*bb.conj())*cross
    A=k0*(et.imag*ip+(ez.imag*abs(kx*et/(kz*ez))**2*im if pol=='TM' else 0))/Y0
    assert np.min(A)>0
    return rf,tf,A

def case(wl,N=256,span=.064,waist=.0072):
    k0=2*np.pi/wl;k=2*np.pi*np.fft.fftfreq(N,span/N);kx,ky=np.meshgrid(k,k,indexing='ij');kt=np.hypot(kx,ky);st=kt/k0;assert np.max(st)<1
    # Projection of Cartesian x polarization on the transverse TE/TM unit vectors.
    cosphi=np.divide(kx,kt,out=np.ones_like(kx),where=kt>0);sinphi=np.divide(ky,kt,out=np.zeros_like(ky),where=kt>0);g=np.exp(-waist**2*kt**2/4);co=np.sqrt(1-st**2);amps=np.stack([-sinphi*g,cosphi*co*g]);amps/=np.sqrt(np.sum(abs(amps)**2))
    rf,tf,absfrac=map(np.stack,zip(*[coeff(k0,st,pol) for pol in ['TE','TM']]));res=np.max(abs(abs(rf)**2+abs(tf)**2+absfrac-1));assert res<1e-11
    cc=.012;M=.003;P=20.;p=np.exp(-1j*np.angle(tf[1,0,0]));roundtrip=np.sqrt(1-M)*tf*p;rho=np.sqrt(1-cc)*np.max(abs(roundtrip));a=np.sqrt(cc*P)*amps/(1-np.sqrt(1-cc)*roundtrip);b=roundtrip*a;refl=np.sqrt(1-cc)*np.sqrt(P)*amps-np.sqrt(cc)*b
    power=lambda x:float(np.sum(abs(x)**2));A=float(np.sum(abs(a)**2*absfrac));B=power(rf*a);W=M*power(tf*a);R=power(refl);ledger=abs(P-A-B-W-R);assert ledger<1e-9
    return dict(wavelength_nm=wl*1e9,N=N,waist_m=waist,span_m=span,channel_count=int(2*N*N),max_slab_residual=float(res),ring_contraction_upper=float(rho),circulation_W=power(a),slab_absorption_W=A,backward_dump_W=B,warm_mirror_W=W,coupler_reflection_W=R,ledger_residual_W=ledger,phase_rad=float(np.angle(p)),central_slab_reflectance=float(abs(rf[1,0,0])**2),scope='exact propagating angular spectrum of infinite planar slab with periodic transverse basis and ideal mode-preserving warm relay; finite crystal edges, actual lens surfaces and nonlinear material not represented')
if __name__=='__main__':
    k=round(2*1.45*r.L/r.LAM);res=2*1.45*r.L/k;anti=2*1.45*r.L/(k+.5);rows=[case(wl,N) for wl in [r.LAM,res,anti] for N in [128,256]];rows.append(case(res,N=256,span=.001,waist=50e-6));Path('r07_vector.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))

from fractions import Fraction as F
from math import factorial, isqrt
import json, numpy as np
from scipy.special import jv,yv,jvp,yvp,hankel1,h1vp
from scipy.optimize import root
# Exact rational interval evaluation of published real Sellmeier fit coefficients.
def sell(lam, terms):
    l=F(str(lam))**2
    return 1+sum(F(b)*l/(l-F(c)**2) for b,c in terms)
SIN=[('3.0249','0.1353406'),('40314','1239.842')]
SIO=[('0.6961663','0.0684043'),('0.4079426','0.1162414'),('0.8974794','9.896161')]
def arctan_bounds(q,N=32):
    s=sum((-1)**k*F(1,(2*k+1)*q**(2*k+1)) for k in range(N))
    t=s+(-1)**N*F(1,(2*N+1)*q**(2*N+1))
    return min(s,t),max(s,t)
a,b=arctan_bounds(5); c,d=arctan_bounds(239)
PI=(16*a-4*d,16*b-4*c) # Machin identity

def cos_bounds(x,N=14):
    s=sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(N))
    t=s+(-1)**N*x**(2*N)/factorial(2*N)
    return min(s,t),max(s,t)
def sqrti(x,den=10**13):
    n=isqrt((x.numerator*den**2)//x.denominator)
    return F(n,den),F(n+1,den)
def outward(lo,hi,den=10**12):
    l=(lo.numerator*den)//lo.denominator
    h=-((-hi.numerator*den)//hi.denominator)
    return [f'{l/den:.12f}',f'{h/den:.12f}']
def slab(lam,thick='0.16'):
    l=F(str(lam)); a=F(thick)/2; nc2=sell(lam,SIN); ns2=sell(lam,SIO)
    Klo=(2*PI[0]*a/l)**2; Khi=(2*PI[1]*a/l)**2
    Vlo=Klo*(nc2-ns2); Vhi=Khi*(nc2-ns2)
    assert 0<Vlo<=Vhi<(PI[0]/2)**2
    out={}
    for pol in ['TE','TM']:
        lo=F(0); hi=sqrti(Vhi)[1]; assert hi<PI[0]/2
        r=nc2/ns2
        def sign_bounds(x):
            cl,ch=cos_bounds(x); assert cl>=0
            cl2,ch2=cl*cl,ch*ch
            if pol=='TE': return x*x-Vhi*ch2,x*x-Vlo*cl2
            # f= u^2 + r^2 (V^2-u^2) ? use monotone form u^2 tan^2 u+r^2 u^2-r^2 V^2;
            # divide by positive cos^2, interval via tan^2 = 1/cos^2-1
            return x*x*(1/ch2-1+r*r)-r*r*Vhi,x*x*(1/cl2-1+r*r)-r*r*Vlo
        assert sign_bounds(lo)[1]<0 and sign_bounds(hi)[0]>0
        for i in range(48):
            mid=(lo+hi)/2; fl,fh=sign_bounds(mid)
            if fh<0:lo=mid
            elif fl>0:hi=mid
            else:break
        assert sign_bounds(lo)[1]<0 and sign_bounds(hi)[0]>0
        b2lo=nc2-hi*hi/Klo; b2hi=nc2-lo*lo/Khi
        ne=(sqrti(b2lo)[0],sqrti(b2hi)[1]); assert ns2<ne[0]**2<ne[1]**2<nc2
        out[pol]=outward(*ne)
    return {'wavelength_um':float(l),'thickness_um':float(2*a),'n_core':float(nc2)**.5,'n_clad':float(ns2)**.5,'V':float(Vhi)**.5,'n_eff_intervals':out,'one_guided_mode_per_polarization':True}
slabs=[slab(x) for x in ['0.55','0.62','0.737','0.862','0.916','1.0','1.55']]
print(json.dumps({'stage':'rational_slab','rows':slabs},indent=2))
# Open 2D annulus, axial E_z, outgoing Hankel exterior. Frozen real indices at 1.55 um.
nc=float(sell('1.55',SIN))**.5; ns=float(sell('1.55',SIO))**.5
ri,ro=4.8,5.2
# Two radial continuity conditions after eliminating inner and outer amplitudes.
def mat(k,m):
    a,b=nc*k*ri,nc*k*ro; c,d=ns*k*ri,ns*k*ro
    return np.array([[jv(m,c),-jv(m,a),-yv(m,a),0],
       [ns*k*jvp(m,c),-nc*k*jvp(m,a),-nc*k*yvp(m,a),0],
       [0,jv(m,b),yv(m,b),-hankel1(m,d)],
       [0,nc*k*jvp(m,b),nc*k*yvp(m,b),-ns*k*h1vp(m,d)]],complex)
def scaled(k,m):
    M=mat(k,m); return M/np.maximum(np.linalg.norm(M,axis=0),1e-200)
def fun(z,m):
    k=z[0]+1j*z[1]; d=np.linalg.det(scaled(k,m)); return [d.real,d.imag]
ann=[]
for m in range(32,39):
    sol=root(fun,[m/(1.7*5),-.001],args=(m,),tol=1e-11)
    k=complex(*sol.x); s=np.linalg.svd(scaled(k,m),compute_uv=False)
    if sol.success and k.real>0 and k.imag<0 and s[-1]<1e-9:
        ann.append({'m':m,'k_real_per_um':k.real,'k_imag_per_um':k.imag,'lambda_um':2*np.pi/k.real,'radiative_Q':-k.real/(2*k.imag),'scaled_sigma_min':float(s[-1])})
assert ann
print(json.dumps({'stage':'outgoing_annulus','rows':ann,'scope':'2D E_z, lossless frozen indices, no bus or vertical confinement; numerical residual only'},indent=2))
waveguide_results={'slab':slabs,'annulus':ann}

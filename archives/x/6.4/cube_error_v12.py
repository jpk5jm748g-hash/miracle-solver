"""Analytic truncation bounds and exact-midpoint residual estimates.
Rational a priori flux bound is exact. State-dependent numerical evaluations are
not interval-certified and exclude sparse exponential floating point errors.
"""
from quantum_cube_v12 import build,ce,mass,hop,mag,T,amp,axis,P
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
import json,math,sys,time
from fractions import Fraction as F

def rational_bound(R):
    # local shifts change each link by at most 1; norm <= .16+4*.08=.48
    x=F(24,25) # .48 * 2
    k=R+1
    # ratio of subsequent terms <= x/(k+1)<1
    return 12*x**k/F(math.factorial(k))/(1-x/F(k+1))

def certify(R,N):
    keys,i,base,lin,quad,V,B,occ,ee,masks,unit=build(R);n=len(keys);h=T/N
    a=lambda t:amp*np.sin(np.pi*t/T)**2
    # B norm by Schur bound. For this model coefficients are rational decimals.
    bn=float(np.sqrt(np.asarray(abs(B).sum(0)).max()*np.asarray(abs(B).sum(1)).max()))
    ap=amp*np.pi/T;app=2*amp*(np.pi/T)**2
    M1=ap*(4*R+2*quad*amp);M2=app*(4*R+2*quad*amp)+2*quad*ap*ap
    comm=4*hop*(2*ce)*ap # magnetic shifts change x-link sum by zero
    L=M1*h*h/4
    loc=M2*h**3/24+comm*h**3/12+(math.expm1(L)-L)
    mid=N*loc
    psi=np.zeros(n,complex);psi[i]=1.;e0=base[i];f0=np.linalg.norm(B@psi);leak=0.;interp=0.;largest=0.
    for k in range(N):
        z=a((k+.5)*h);H=V+diags(base+lin*z+quad*z*z)
        w=H@psi-e0*psi;w=H@w-e0*w;hn=float(np.linalg.norm(w));largest=max(largest,hn)
        psi=expm_multiply(-1j*h*H,psi,traceA=-1j*h*H.diagonal().sum());f1=np.linalg.norm(B@psi)
        leak+=h*(f0+f1)/2;interp+=h**3/12*bn*hn;f0=f1
        if (k+1)%max(1,N//4)==0:print('certificate',R,k+1,N,flush=True)
    # on each interval time-varying finite solution error <= prior accumulated
    # midpoint local bounds + non-cancelled within-step M1*h^2/4 bound.
    integral_mid_error=bn*T*((N-1)*loc/2+L)
    res=dict(R=R,steps=N,dimension=n,B_schur=bn,M1=M1,M2=M2,comm_bound=comm,local_midpoint_bound=loc,final_midpoint_bound=mid,leakage_trapezoid=float(leak),leakage_interpolation_bound=interp,largest_Hshift_squared_state_norm=largest,integral_midpoint_error_bound=integral_mid_error,full_vs_exact_midpoint_bound_evaluation=float(mid+leak+interp+integral_mid_error),full_vs_exact_cutoff_bound_evaluation=float(leak+interp+integral_mid_error))
    print(json.dumps(res),flush=True);return res
if __name__=='__main__':
    prior=[]
    for R in range(1,13):
        b=rational_bound(R);prior.append(dict(R=R,numerator=str(b.numerator),denominator=str(b.denominator),bound=float(b)))
    (P/'flux_bounds_v12.json').write_text(json.dumps(dict(rational_a_priori=prior),indent=2)+'\n')
    rows=[]
    for arg in sys.argv[1:] or ['3:120']:
        R,N=map(int,arg.split(':'));rows.append(certify(R,N));(P/'flux_bounds_v12.json').write_text(json.dumps(dict(rational_a_priori=prior,state_dependent_estimates=rows),indent=2)+'\n')

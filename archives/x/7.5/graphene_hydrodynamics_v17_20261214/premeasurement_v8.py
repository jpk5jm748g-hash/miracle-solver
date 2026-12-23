"""V8 dimensionless continuous collision reduction and independent checks.
Quadrature is floating point, not interval arithmetic or physical SI viscosity.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.special import roots_laguerre,roots_legendre,expit
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.constants import hbar,k as kB,elementary_charge as e
from fractions import Fraction

out={}
g=4; x0=.5
x=np.array([math.pi*g*x0*quad(lambda r: r**(2+i)*expit(-r)*expit(r),0,100,epsabs=1e-12)[0] for i in range(2)])
# Pair coordinates in the total-momentum frame, r,s measured in thermal momenta.
# Sum all ordered flavors: g^2(|D|^2+|E|^2)-2g Re(D conj(E)).
# Common overall normalization of the event measure is 1 (dimensionless).
def matrix(ns,nt,na):
    S,sw=roots_laguerre(ns); X,xw=roots_legendre(nt); xi=(X+1)/2; xw=xw/2
    theta=2*np.pi*(np.arange(na)+.5)/na; ct=np.cos(theta); st=np.sin(theta)
    M=np.zeros((2,2)); weightangle=(2*np.pi/na)**2
    for z,wz in zip(xi,xw):
        t=1-z*z; d=math.sqrt((1-t)*(1+t));
        p1=(t+ct+1j*d*st)/2; p2=t-p1
        r1=(1+t*ct)/2; r2=1-r1
        u1=p1/r1; u2=p2/r2
        q13=np.abs(p1[:,None]-p1[None,:]); q14=np.abs(p1[:,None]-p2[None,:])
        # outgoing momenta indexed by columns
        F=lambda u,v: (1+np.conj(v[None,:])*u[:,None])/2
        D=F(u1,u1)*F(u2,u2); E=F(u1,u2)*F(u2,u1)
        h0=u1**2+u2**2; h1=r1*u1**2+r2*u2**2
        dh0=h0[:,None]-h0[None,:]; dh1=h1[:,None]-h1[None,:]
        A00=np.abs(dh0)**2; A01=np.real(dh0*np.conj(dh1)); A11=np.abs(dh1)**2
        jac=(1-t*t*ct*ct); geom=jac[:,None]*jac[None,:]*math.pi*weightangle*t*(2*z)*wz/(16*d*d)
        for s,ws in zip(S,sw):
            v=lambda q: -np.expm1(-q)/np.where(q==0,1,q)+(q==0)
            ds=D*v(s*q13); es=E*v(s*q14)
            rate=g*g*(abs(ds)**2+abs(es)**2)-2*g*np.real(ds*np.conj(es))
            pair=expit(s*r1)*expit(s*r2)
            weight=geom*rate*pair[:,None]*pair[None,:]*ws*s**4
            M[0,0]+=np.sum(weight*A00)
            M[0,1]+=np.sum(weight*A01)*s
            M[1,1]+=np.sum(weight*A11)*s*s
    M[1,0]=M[0,1]
    assert np.linalg.eigvalsh(M)[0]>0
    coeff=np.linalg.solve(M,x); eta=x@coeff
    assert abs(eta-(2*x@coeff-coeff@M@coeff))<1e-10
    return {'grid':[ns,nt,na],'M':M.tolist(),'min_eigenvalue':float(np.linalg.eigvalsh(M)[0]),'coefficients':coeff.tolist(),'eta':float(eta)}
rows=[matrix(*grid) for grid in [(16,16,32),(24,24,48),(32,32,64),(40,40,80)]]
out['dimensionless_static_matrix']={'rate_normalization':'sum of squared ordered-flavor antisymmetrized amplitudes, no physical SI prefactor','source':x.tolist(),'rows':rows}
# Exact shell-coordinate and affine cancellation checks.
rng=np.random.default_rng(20261126); max_jac=0.; max_angle=0.
for i in range(2000):
    s=math.exp(rng.uniform(-4,4)); t=rng.uniform(.5,.99999); P=s*t; phi=rng.uniform(.001,math.pi-.001)
    r=(s+P*math.cos(phi))/2; d=math.sqrt((s-P)*(s+P))
    lhs=(s*s-P*P*math.cos(phi)**2)/(4*d)
    rhs=2*r*(s-r)/(d*math.sqrt(max(P*P-(2*r-s)**2,1e-300)))*(P*math.sin(phi)/2)
    max_jac=max(max_jac,abs(lhs-rhs)/max(abs(lhs),1e-30))
    cosalpha=(P+s*math.cos(phi))/(2*r)
    assert 1-cosalpha<=2*(s-P)/r+1e-12
    max_angle=max(max_angle,(1-cosalpha)*r/(s-P))
assert max_jac<1e-7
out['shell_checks']={'count':2000,'max_relative_jacobian_difference':max_jac,'max_ratio_angle_bound':max_angle}
# RPA pair factor: each positive-energy transition obeys the same sign.
for i in range(2000):
    E,Delta,Gamma=np.exp(rng.uniform(-5,5,3))
    z=1/(E+1j*Gamma-Delta)-1/(E+1j*Gamma+Delta)
    assert z.imag<0
    assert (1/(1j*Gamma-Delta)-1/(1j*Gamma+Delta)).real<0
out['RPA_pair_sign_checks']=2000
# Exact BBGKY simplex factors; normalized time t=1/100, a_k=2k(N-k).
N=5;t=Fraction(1,100);A=1;rem=[]
for m in range(1,N+1):
    A*=2*m*(N-m);rem.append(str(2*A*t**m/math.factorial(m)))
assert rem[-1]=='0';out['hierarchy_example_remainders']=rem
# Passive-contact identity on arbitrary discrete outgoing traces.
for i in range(2000):
    c=rng.uniform(0,1); chi=rng.normal(size=8); b=rng.normal(); w=rng.uniform(.01,2,size=8)
    incoming=(1-c)*chi+c*b; J=c*(w@(chi-b)); diss=c*(2-c)/2*(w@(chi-b)**2)
    np.testing.assert_allclose(.5*(w@(chi**2-incoming**2)),b*J+diss,rtol=1e-11,atol=1e-11)
    assert diss+1e-12>=(2-c)*J*J/(2*c*w.sum())
# A selected conduction-band contact example, same density/T/radii as V1.
n=1e16;T=100.;vf=1e6;beta=1/(kB*T);g=4
pref=g/(2*np.pi)*(kB*T/(hbar*vf))**2
muT=brentq(lambda m: pref*quad(lambda r:r*expit(m-r),0,200)[0]-n,-30,100)
Gn=g*kB*T/(2*np.pi**2*hbar*hbar*vf)*np.logaddexp(0,muT)
Rc=[.5/(Gn*e*e*2*np.pi*r) for r in (1e-6,3e-6)]
out['selected_contact_example']={'n_m-2':n,'T_K':T,'vF_m_s':vf,'mu_eV':muT*kB*T/e,'c':1,'G_n':Gn,'radii_m':[1e-6,3e-6],'R_min_ohm':Rc,'R_min_sum_ohm':sum(Rc),'work_identity_checks':2000}
Path('premeasurement_v8.json').write_text(json.dumps(out,indent=2)+'\n')
tex=[r'\begin{table}[htbp]\centering\small',r'\caption{Continuous two-basis static collision integral in the declared dimensionless normalization. Grid refinement is not an interval error certificate.}',r'\begin{tabular}{rrrrrr}\toprule',r'Grid $(N_s,N_\xi,N_\theta)$ & $M_{00}$ & $M_{01}$ & $M_{11}$ & $\lambda_{\min}$ & $\eta_0$\\\midrule']
for row in rows:
    m=row['M']; grid=','.join(map(str,row['grid']))
    tex.append(f'$({grid})$ & {m[0][0]:.6f} & {m[0][1]:.6f} & {m[1][1]:.6f} & {row["min_eigenvalue"]:.6f} & {row["eta"]:.8f}'+r'\\')
tex += [r'\bottomrule\end{tabular}\end{table}',f'The selected contact illustration uses $n=10^{{16}}\\,\\mathrm{{m^{{-2}}}}$, $T=100$ K, $\\vF=10^6$ m/s, $c_a=c_b=1$, and radii 1 and 3 $\\mu$m. It gives $\\mu={muT*kB*T/e:.6f}$ eV, $R_{{c,a}}^{{\\min}}={Rc[0]:.6f}\\,\\Omega$, $R_{{c,b}}^{{\\min}}={Rc[1]:.6f}\\,\\Omega$, with a sum of {sum(Rc):.6f} $\\Omega$. These are contact-dissipation lower bounds within the chosen kinetic model, not measured terminal resistances.']
Path('v8_results.tex').write_text('\n'.join(tex)+'\n')
print(json.dumps(out,indent=2))

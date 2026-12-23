"""V7 independent checks: geometry, reflection Gram, and no-gap response.
Numerical quadrature is illustrative; exact inequalities are in extension_v7.tex.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import expit

out={}
G00,G01,G11=F(1,2),F(1,8),F(1,24)
det=G00*G11-G01**2
assert det/(G00+G11)==F(1,104)
assert F(2)*F(1,8)*F(1,256)*F(6,104)*F(1,9)==F(1,159744)
assert sum(math.comb(3,k)*math.factorial(3+k) for k in range(4))==1158
# Verify shell patch geometry and angular elimination over many scales.
rng=np.random.default_rng(20261125)
min_overlap=1.; max_err=0.; min_gram_ratio=math.inf
for _ in range(4000):
    r,t=np.exp(rng.uniform(-12,12,2)); c=rng.uniform(0,.5); st=math.sqrt(1-c*c)
    s=r+t; P=math.hypot(r+t*c,t*st)
    # stable invariant mass squared avoids cancellation for extreme ratios
    m2=2*r*t*(1-c)
    ca=rng.uniform(-.25,.25); sa=math.sqrt(1-ca*ca)*rng.choice([-1,1])
    p1=np.array([r*(r+t*c)/P,-r*t*st/P]); p2=np.array([t*(t+r*c)/P,r*t*st/P])
    p3=np.array([(P+s*ca)/2,math.sqrt(m2)*sa/2]); p4=np.array([(P-s*ca)/2,-math.sqrt(m2)*sa/2])
    for u,v in [(p1,p3),(p2,p4),(p1*np.array([1,-1]),p3),(p2*np.array([1,-1]),p4)]:
        ov=(1+np.dot(u,v)/np.linalg.norm(u)/np.linalg.norm(v))/2
        min_overlap=min(min_overlap,float(ov)); assert ov>=1/16-1e-12
    assert (s*s-P*P*ca*ca)/(4*math.sqrt(m2))>=s/8
    Hr,Ht=rng.normal(size=2)+1j*rng.normal(size=2)
    A=r*t*(Ht-Hr); B=r*r*Ht-t*t*Hr
    actual=abs(A)**2/2+np.real(A.conjugate()*B)/4+abs(B)**2/24
    lower=(abs(A)**2+abs(B)**2)/104
    assert actual>=lower*(1-1e-12)
    if max(r,t)>=2*min(r,t):
        q=t*t*(r*r-t*t)**2/(r*r+t*t)*abs(Hr)**2
        assert abs(A)**2+abs(B)**2>=q*(1-1e-12)
        assert q>=t*t*s*s/9*abs(Hr)**2*(1-1e-12)
        min_gram_ratio=min(min_gram_ratio,float(actual/lower))
    d1=2*p1[0]*p1[1]/r**2; d2=2*p2[0]*p2[1]/t**2
    expr=2*st/(P*P)*(A+c*B)
    max_err=max(max_err,abs(Hr*d1+Ht*d2-expr)/(1+abs(expr)))
assert max_err<1e-12
out['exact_gram']={'determinant':str(det),'lambda_lower':str(det/(G00+G11)),'prefactor_without_pi':'1/159744','factorial_integral':1158}
out['geometry_checks']={'count':4000,'minimum_overlap':min_overlap,'maximum_relative_reflection_error':max_err,'minimum_gram_ratio':min_gram_ratio}
# Illustrative normalization, NOT a physical device parameter set.
kappa=1.; fugacity=1.; cf=fugacity**2/(1+fugacity)**4; K0=1.; H0=1.; beta=1.; x0=.5; g=4
C0=math.pi*K0*cf/159744
CD=C0*math.exp(-2)/(8192*(1+2*kappa)**2)
def J(r):
    lo,hi=(1.,2.) if r<=.5 or r>=4. else (.125,.25)
    return quad(lambda t:t**3*math.exp(-t)/((r+t)*(1+kappa*(r+t))**2),lo,hi,epsabs=1e-13,epsrel=1e-12)[0]
def integrand(r):
    # f(1-f)^2 expression evaluated in a stable exponential form
    f=expit(-r); return r**3*math.exp(-r)/(1+math.exp(-r))**4/J(r)
I=sum(quad(integrand,a,b,epsabs=1e-7,epsrel=1e-10)[0] for a,b in [(0,.5),(.5,4),(4,100)])
# tail bound uses 1/J <= 8192 e^2 (1+2 kappa)^2 (1+r)^3.
# integrate polynomial times exponential exactly with finite factorial sum.
R=100.; tail=8192*math.exp(2)*(1+2*kappa)**2*sum(math.comb(3,j)*math.factorial(3+j)*math.exp(-R)*sum(R**m/math.factorial(m) for m in range(4+j)) for j in range(4))
U=beta*2*math.pi**2*H0**2*g*x0*x0/C0*(I+tail)
Uc=beta*2*math.pi**2*H0**2*g*x0*x0*fugacity**2*1158/CD
assert U<Uc
out['illustrative_normalization']={'kappa':kappa,'fugacity':fugacity,'K0':K0,'H0':H0,'beta':beta,'x0':x0,'flavors':g,'C0':C0,'CD':CD,'quadrature_integral_to_100':I,'analytic_tail_upper':tail,'quadrature_estimated_upper':U,'coarse_analytic_upper_float':Uc}
# Infinite no-gap model with L eigenvalues j^-2, b_j=j^-2, V swaps two blocks.
N=200000; j=np.arange(1,N+1,dtype=float); lam=1/j**2; b2=lam**2
nu=math.pi**2/6
rows=[]
for k in (1e-1,1e-2,1e-3,1e-4,1e-5,1e-6):
    z=k*k
    m=float(np.sum(b2/(lam+z+k*k/(lam+z))))
    assert m<=nu
    rows.append({'k':k,'z':z,'m_truncated':m,'tail_upper':1/N,'nu_minus_m_truncated':nu-m})
out['gapless_example']={'exact_DC':nu,'N':N,'rows':rows}
Path('continuum_v7.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

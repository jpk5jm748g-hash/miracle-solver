"""V12: exact scalar checks and independent numerical illustrations.
No external solver or experimental acquisition. Run: OPENBLAS_NUM_THREADS=1 python verify_v12.py
"""
from fractions import Fraction as F
from math import factorial
import json, csv, pathlib, platform
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
ROOT=pathlib.Path(__file__).resolve().parent
# Rigorous rational implications: exp(8)>2000, covariance floor and contraction.
exp8_lower=sum(F(8)**n/factorial(n) for n in range(17))
assert exp8_lower>2000
m_lower=2-F(2001,1999)**3
assert m_lower>F(99,100)
# sigma_cond=s sqrt(m) > 12000*0.99 =11880 > 11664, thus A<1/12.
assert 12000*F(99,100)>11664==108**2
# Gaussian scalar integral <3/sqrt(sigma) from sqrt(2 pi)>2.
# 6 sqrt(2)<9; gives A.
assert 36*2<81
assert F(16,97)+4<5
# Grazing constants from rational mu range and tmax.
assert F(1414,1000)**2<2<F(1415,1000)**2
assert F(14143,10000)**2>2
mu_upper=F(14163,10000)
assert mu_upper**2-2<F(6,1000)
assert (8-F(6,1000))>mu_upper**2 # |bx|>=sqrt(t)/2
# cos(v)>=1-v^2/2 and sin(v)/v >=1-v^2/6 on |v|<=.1.
assert 1-F(1,100)/6>F(99,100)
# Nominal reported endpoint data, NOT instrument files or uncertainty intervals.
material=[('Te, Fig.2b',300,-60,51,12),('Te, Fig.2b',300,45,51,2800),('Te, Fig.2c inset',200,None,10,148000)]
normalized=[]
for source,temp,gate,i,v in material:
    val=F(v*10**6,i*i) # microV/(microA)^2
    normalized.append((source,temp,gate,i,v,val))
with (ROOT/'material_nominal_v12.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['published_location','temperature_K','gate_V','reported_current_uA','reported_V2_uV','nominal_V2_over_I2_V_per_A2','exact_arithmetic_fraction'])
    for *p,a in normalized: w.writerow([*p,float(a),str(a)])
# Transfer / load optimum: independent scalar maximization and dense scan.
# Voltage-driven exact law: efficiency c*r/((1+r)*(1+r+c)).
load=[]
for c in [0.001,.01,.1,1,10,100,10000]:
    r=np.sqrt(1+c); eta=(r-1)/(r+1)
    rr=np.geomspace(1e-4,1e5,200001); ee=c*rr/((1+rr)*(1+rr+c))
    exact_value=c*r/((1+r)*(1+r+c))
    assert abs(exact_value-eta)<1e-13 and ee.max()<=eta+1e-13
    # Current-driven law, same numerical parameter alpha (not same physical drive).
    u0=brentq(lambda u:u+c*u**3-1,0,1)
    u=brentq(lambda u:c*u**4-(1-u)*(3-u),u0,1)
    r_i=3/u-2; eta_i=(1-u)*(3-2*u)/(3-u)
    us=np.linspace(u0,1,200001)
    vals=(1-us)*(1-(1-us)/(c*us**3))
    assert vals.max()<=eta_i+1e-12
    load.append([c,r,eta,float(ee.max()),r_i,eta_i,float(vals.max())])
with (ROOT/'load_v12.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['c_or_alpha','voltage_optimal_r','voltage_optimal_eff','voltage_scan_max','current_optimal_r','current_optimal_eff','current_scan_max']);w.writerows(load)
# Non-normal 2x2 resolvent deterministic inequality spot checks.
rng=np.random.default_rng(1212026); max_ratio=0.
for _ in range(2000):
    re=rng.normal(size=2); im=np.exp(rng.uniform(-6,3,2)); t=2*np.sqrt(np.prod(im))*rng.uniform()*np.exp(1j*rng.uniform(0,2*np.pi)); v=rng.normal()
    M=np.array([[re[0]+1j*im[0],t],[0,re[1]+1j*im[1]]]); G=np.linalg.inv(v*np.eye(2)-M)
    b=2*np.sum(1/abs(v-np.diag(M))); ratio=np.linalg.norm(G,2)/b;max_ratio=max(max_ratio,ratio)
assert max_ratio<=1+1e-12
# Actual Fermi pocket geometry, reflection-only epsilon=0, numerical quadrature.
mu=np.sqrt(2)+.002; tmax=mu**2-2
th=(np.arange(512)+.5)*2*np.pi/512; cth=np.cos(th)[None,:]; sth=np.sin(th)[None,:]
xx,ww=leggauss(80)
def geometry(t):
    t=np.asarray(t)[:,None]; m=np.sqrt(mu*mu-1-t)
    lo=np.zeros((len(t),len(th)));hi=np.full_like(lo,.15)
    for _ in range(50):
        r=(lo+hi)/2; mm=3-np.cos(r*cth)-np.cos(r*sth); low=mm<m
        lo=np.where(low,r,lo);hi=np.where(low,hi,r)
    r=(lo+hi)/2; v=r*cth; w=r*sth
    jac=r/(2*m*(cth*np.sin(v)+sth*np.sin(w)))
    by=m*np.sin(v)/mu; cosk=-1+t/4
    weight=(mu-m)/(2*mu)
    factor=2*(1-(1-weight)*(1+2*cosk)/(5+4*cosk))
    bx=np.sqrt(t*(8-t))/(2*mu)
    return jac, by, factor, bx
# Exact scaling coefficient predicted by endpoint t->0, estimated numerically only.
jac,by,factor,bx=geometry([0.]); logcoef=np.mean(jac*(factor*by*mu/np.sqrt(2))**2)/(4*np.pi**2)
# Integrate in u=sqrt(t), use geometric panel refinement near the grazing rim.
contact=[]
for h in [1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5]:
    umax=np.sqrt(tmax); cuts=np.unique(np.r_[0., np.geomspace(h*1e-3,umax,48),umax]); integral=0.
    for a,b in zip(cuts[:-1],cuts[1:]):
        u=(a+b)/2+(b-a)/2*xx; wu=(b-a)/2*ww
        jac,by,factor,bx=geometry(u*u); delta=factor*by/bx
        integrand=np.mean(jac*2*np.sin(h*delta/2)**2,axis=1)/(4*np.pi**2)
        integral+=np.dot(wu,2*u*integrand)
    contact.append([h,integral,integral/h**2,integral/(h*h*np.log(1/h))])
assert all(r[1]>0 for r in contact)
with (ROOT/'grazing_v12.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['h','reflection_difference','difference_over_h2','difference_over_h2_log1_over_h']);w.writerows(contact)
report={'exact':{'exp8_lower':str(exp8_lower),'covariance_floor':str(m_lower),'sigma_cond_lower':11880,'q_upper':'1/2 (strict)','Green_prefactor_upper':'1/6 (strict)','Te_gate_gain_nominal':str(normalized[1][-1]/normalized[0][-1]),'Te_nominal_200K_vs_300K_response_ratio':str(normalized[2][-1]/normalized[1][-1])},'numeric_only':{'max_2x2_resolvent_bound_ratio':max_ratio,'grazing_log_coefficient_numerical':float(logcoef),'last_contact_row':contact[-1],'load_scan_rows':len(load)},'environment':{'python':platform.python_version(),'numpy':np.__version__},'scope':'Exact arithmetic verifies displayed scalar inequalities only. Contact quadrature, load scans and matrix tests are numerical corroboration; no new experimental data.'}
(ROOT/'certificate_v12.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))

"""R02 local numerical and exact arithmetic checks; no experimental event data."""
from pathlib import Path
from fractions import Fraction as F
import math, json, sys, platform
import numpy as np
import scipy
from scipy.integrate import quad
import mpmath as m
# Load original definitions without re-running their top-level outputs.
base=Path(__file__).parent
pctx={};exec((base/'dirac_point.py').read_text().split("s=state(1,-1)")[0],pctx)
fctx={};exec((base/'dirac_finite.py').read_text().split('out=[run(')[0],fctx)
m.mp.dps=45
alpha=pctx['a']; z=pctx['z']
def uehling(n,k):
    _,g,l,P,Q=pctx['state'](n,k)
    def kernel(t):
        radial=sum((P[i]*P[j]+Q[i]*Q[j])*m.gamma(2*g+i+j)/(2*(l+t))**(2*g+i+j) for i in range(len(P)) for j in range(len(P)))
        return m.sqrt(t*t-1)/(t*t)*(1+1/(2*t*t))*radial
    return -2*z/(3*m.pi*alpha)*m.quad(kernel,[1,2,5,10,100,m.inf])
vp={}
for n,k in [(1,-1),(2,1),(2,-1)]:
    m.mp.dps=45; a=uehling(n,k);m.mp.dps=55;b=uehling(n,k)
    vp[f'{n},{k}']={'shift_Eh':float(b),'abs_precision_change_Eh':float(abs(a-b))}
# fixed proton charge radius; vary only weak neutron distribution
lc=fctx['lc']; al=fctx['alpha']; R_p=4.8
skin=[]
for tol,xmin,xmax in [(1e-8,1e-8,100),(1e-10,1e-9,120)]:
    s,ps=fctx['solve'](1,-1,R_p,tol,xmin,xmax);p,pp=fctx['solve'](2,1,R_p,tol,xmin,xmax)
    def overlap(R):
        sig=R/(lc*math.sqrt(3))
        def integrand(t):
            P,Q,_=ps*s.sol(sig*t);U,V,_=pp*p.sol(sig*t)
            return (U*Q-V*P)*math.exp(-t*t/2)/((2*math.pi)**1.5*sig**2*al**3)
        return quad(integrand,xmin/sig,16,epsabs=1e-7,epsrel=1e-11,points=[1,3,8],limit=200)[0]
    v0=overlap(R_p)
    # illustrative charges q_p=.0705, q_n=-.989; chosen only for model
    qp=.0705;qn=-.989; qw=55*qp+78*qn
    rows=[]
    for rn in [4.6,4.8,4.9,5.,5.2,5.4]:
        v=overlap(rn);rat=(55*qp*v0+78*qn*v)/(qw*v0)
        rows.append(dict(Rn_fm=rn,overlap_a0_3=v,ratio=v/v0,weak_amplitude_relative_change=rat-1))
    skin.append(dict(tol=tol,domain=[xmin,xmax],Rp_fm=R_p,rows=rows))
# published data: no covariance available, independent-input illustration only
Efield=5.14220674763e12; y=-1.5924; sy=.0055; N=78
extract=[]
for label,b,be,bt,k,sk in [('PDG2020',27.064,.025,.021,.8977,.0040),('PDG2024',26.911,.025,.017,.8977,.0040),('2024beta_2021K_sensitivity',26.911,.025,.017,.8893,.0027),('2024beta_2009K_sensitivity',26.911,.025,.017,.8906,.0024)]:
    Q=N*y*b/(Efield*k*1e-11);ue=abs(Q)*math.hypot(sy/y,be/b);ut=abs(Q)*math.hypot(bt/b,sk/k)
    extract.append(dict(label=label,QW=Q,exp=ue,theory=ut,total=math.hypot(ue,ut),relative=math.hypot(ue,ut)/abs(Q)))
# PDG formula multiplicative universal factor and shifts, using rounded SM proton charge for illustration
A=1-1/137.035999084/(2*math.pi); C=2*(55*.00005+78*.00006)
# exact table check
rows={'DHF':'-0.0017 0.7264 0.0137','RCCSD':'-0.0019 0.8623 0.0357','RCCSDT_DC':'-0.0018 0.8594 0.0391','RCCSDT_corrected':'-0.0018 0.8594 0.0391 -0.0055 -0.0028 0.0026 0.0003 -0.00377'}
rows={k:sum(map(F,v.split()),F(0)) for k,v in rows.items()}; assert rows['RCCSDT_corrected']==F('0.88753')
assert rows['RCCSDT_corrected']+F('.0018')==F('.88933')
# Exact rational Schur complement example: A=diag(2,3), C=diag(10,12), B=[[1,0],[1,1]]
import sympy as sp
AA=sp.diag(2,3);CC=sp.diag(10,12);BB=sp.Matrix([[1,0],[1,1]]);SS=AA-BB*CC.inv()*BB.T
HH=AA.row_join(BB).col_join(BB.T.row_join(CC)); f=sp.Matrix([1,2,3,4]);x=HH.inv()*f
xs=SS.inv()*(f[:2,0]-BB*CC.inv()*f[2:,0]);xt=CC.inv()*(f[2:,0]-BB.T*xs);assert xs.col_join(xt)==x
# exact Gershgorin lower bound on S; norm B <= Frobenius norm sqrt(3); ||C^-1||<=1/10
smin=min(SS[i,i]-sum(abs(SS[i,j]) for j in range(2) if j!=i) for i in range(2));assert smin>0
# Thue-Morse signs cancel monomials k<m exactly, first nonzero moment also exact.
drift=[]
for n in range(1,9):
    seq=[(-1)**i.bit_count() for i in range(2**n)];mom=[sum(si*i**k for i,si in enumerate(seq)) for k in range(n+1)]
    assert mom[:-1]==[0]*n and mom[-1]==(-1)**n*math.factorial(n)*2**(n*(n-1)//2)
    drift.append(dict(n=n,points=2**n,moments=mom))
# finite-range bound relative to rho(0) for one Gaussian
M=91187.6/197.3269804; sig=4.8/math.sqrt(3);rng=3/(M*sig)**2
# ring optimal point, illustrative amplitude round trip a
ring=[]
for a in [.9,.99,.999]:
    peak=a/(1-a*a);ring.append(dict(a=a,r=a,power_survival=a*a,slope=peak,QFI_per_input_photon=4*peak*peak))
out=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=m.__version__,sympy=sp.__version__,platform=platform.platform()),uehling=vp,neutron_skin=skin,extraction=extract,PDG_matching=dict(universal_factor=A,additive_inside_charge=-C,illustrative_tree_to_matched_offset=(-73.23-C)*A+73.23),table={k:str(v) for k,v in rows.items()},schur=dict(S=str(SS),solution=str(x),gershgorin_lower=str(smin),bound_inv=(1+math.sqrt(3)/10)**2*max(1/float(smin),.1)),drift=drift,finite_range_relative_peak_bound=rng,ring=ring)
print(json.dumps(out,indent=2))

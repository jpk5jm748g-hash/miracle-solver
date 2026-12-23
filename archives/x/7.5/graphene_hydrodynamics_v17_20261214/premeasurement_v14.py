"""V14 exact rational identities and elementary numerical benchmarks; not full graphene viscosity."""
from fractions import Fraction as Q
import math, json
from pathlib import Path
# Exact proofs of center overlap and derivative margins.
cos_lo=(Q(3,4)**2-2)/2; cos_hi=(Q(5,4)**2-2)/2
assert (cos_lo,cos_hi)==(Q(-23,32),Q(-7,32))
assert cos_lo**2 < Q(3,4) and cos_hi<0
assert Q(3,7)<Q(4,9)
overlap=Q(25,28)*Q(3,4); assert overlap==Q(75,112)
# Normalized chart units are multiples of pi. Distances of nonzero valley-count shift.
for m in [-4,-2,2,4]:
    assert min(abs(Q(2*m,3)-2*k) for k in range(-4,5))==Q(2,3)
# Hessian eigenvalues at the Gamma point in units t.
assert Q(-2,3)+Q(1,3)==Q(-1,3) and Q(-2,3)-Q(1,3)==-1
# Exact contact Schur complement and power identity for rational test cases.
count=0
for s in [Q(-2),Q(0),Q(1,5),Q(3)]:
 for Rq in [Q(1,2),Q(2),Q(10)]:
  for H in [Q(1,3),Q(1),Q(5)]:
   prev=None
   for scale in [Q(0),Q(1,3),Q(1),Q(3)]:
    b11,b12,b22=2*scale,-scale,scale # PSD
    F=(Rq*s-b12)/(H+Rq*s*s+b22)
    R=Rq+b11-(Rq*s-b12)**2/(H+Rq*s*s+b22)
    power=Rq*(1-s*F)**2+H*F*F+b11+2*b12*F+b22*F*F
    assert R==power and R>0
    assert (prev is None or R>=prev)
    if scale==0:
     assert R==Rq*H/(H+Rq*s*s)
    prev=R;count+=1
# Critical patch benchmark: exact energy density pi^2(1-|e|)_+ integrated against Gaussian.
critical=[]
for d in [.2,.1,.05,.025]:
    norm=math.erf(1/d)-d/math.sqrt(math.pi)*(1-math.exp(-1/d**2))
    error=1-norm; bound=d/math.sqrt(math.pi)
    assert error<=bound+1e-14
    critical.append(dict(width=d,normalized_density=norm,error=error,bound=bound))
# Dressed continuum response. Values are ordinary floating point, bounds analytically proved.
spectral=[]
for lam in [.2,.1,.05,.025,.0125]:
    e=lam*lam; S0=2*math.atan(1/e); S=S0/(1+1j*lam*S0)
    err=abs(S-math.pi); bd=2*e+lam*math.pi**2
    assert err<=bd
    spectral.append(dict(coupling=lam,real=S.real,imag=S.imag,discrepancy=err,bound=bd))
# SI example: h and electron charge exact SI definitions. Holding H fixed is illustrative.
e=1.602176634e-19; h=6.62607015e-34
sig=4*e*e/h; Rq=math.log(3)/(2*math.pi*sig); Rh0=.855505; n0=1e16
H=Rh0*(e*n0)**2
radial=[]
for x in [1,.1,.03,.01,0]:
    s=e*n0*x; R=Rq*H/(H+Rq*s*s)
    Rh=None if not x else H/(s*s)
    radial.append(dict(n_over_n0=x,R_ohm=R,R_h_ohm=Rh,relative_single_channel_error=None if Rh is None else (Rh-R)/Rh))
# Activation factor log10 for illustrative t and chemical potential, not a measured relaxation rate.
activation=[]
for T in [100,200,300]:
    log10=-(2.7/4-.1)/(8.617333262145e-5*T*math.log(10))
    activation.append(dict(T_K=T,log10_pauli_upper=log10,pauli_upper=10**log10))
result=dict(scope='exact rational identities; elementary floating point benchmarks; no full physical lattice collision calculation',overlap=str(overlap),cosine_interval=[str(cos_lo),str(cos_hi)],contact_exact_cases=count,critical=critical,spectral=spectral,sigma_Q_S=sig,R_Q_ohm=Rq,H_SI=H,radial=radial,activation_example=activation)
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))

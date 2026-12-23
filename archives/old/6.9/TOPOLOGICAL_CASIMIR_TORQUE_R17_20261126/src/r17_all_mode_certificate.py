#!/usr/bin/env python3
"""Exact rational static sphere responses and independent error budget.
No high-degree dynamic material moments are claimed to have been integrated.
All inequalities use fractions, including upward rational square roots.
"""
from fractions import Fraction as F
from math import isqrt, factorial
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]

def alpha2(l,m):
    if l<=0:return F(0)
    assert abs(m)<=l
    return F(l*l-m*m,(2*l-1)*(2*l+1))

def inverse_top(p,m,a):
    """Exact inverse diagonal entry of I+a compressed cos^2, in ball degree p."""
    assert 0<=m<=p and a>=0
    lo=m+(p-m)%2
    D=F(0)
    for l in range(lo,p+1,2):
        diagonal=1+a*(alpha2(l,m)+alpha2(l+1,m))
        if l==lo:D=diagonal
        else:D=diagonal-a*a*alpha2(l-1,m)*alpha2(l,m)/D
        assert 1<=D<=1+a
    return 1/D

def static_sphere(J,a):
    rows=[]; nonzero=0
    for j in range(1,J+1):
        for m in range(j+1):
            gram=F(3*(j*j-m*m),2*j-1)
            v=F(0) if m==j else a*gram*inverse_top(j-1,m,a)
            assert a*gram/(1+a)<=v<=a*gram
            multiplicity=1 if m==0 else 2
            nonzero+=multiplicity*int(v>0)
            rows.append({'j':j,'abs_m':m,'multiplicity':multiplicity,'gram_over_V':str(gram),'T_over_V_exact':str(v),'T_over_V_display':float(v)})
    assert nonzero==J*J
    assert sum(r['multiplicity'] for r in rows)==J*(J+2)
    return {'J':J,'contrast':str(a),'basis':'complex spherical harmonics normalized for sphere probability measure; incident field grad_x(|x|^j Y_jm(xhat)) at x=r/r_B; polar axis along optical director; diagonal in j,m; entries divided by body volume','full_dimension':J*(J+2),'nonzero_diagonal':nonzero,'unique_rows':len(rows),'rows':rows}

# Independent exact low-degree checks in R16 normalizations.
a=F(1,50)
assert a*inverse_top(0,0,a)==F(3,151)
assert a*inverse_top(1,0,a)/5==F(1,253)
assert a*inverse_top(1,1,a)/5==F(1,251)
# Independent exact dense elimination on each block through degree 10.
# A similarity transform removes radicals: choose upper entries 1, lower entries e^2.
for p in range(11):
 for m in range(p+1):
    L=list(range(m+(p-m)%2,p+1,2));N=len(L)
    A=[[F(0)]*N for _ in L];b=[F(0)]*(N-1)+[F(1)]
    for i,l in enumerate(L):
        A[i][i]=1+a*(alpha2(l,m)+alpha2(l+1,m))
        if i+1<N:A[i][i+1]=1;A[i+1][i]=a*a*alpha2(l+1,m)*alpha2(l+2,m)
    for i in range(N-1,-1,-1):
        di=A[i][i];assert di>0
        A[i]=[t/di for t in A[i]];b[i]/=di
        for k in range(N):
            if k==i:continue
            c=A[k][i];A[k]=[v-c*w for v,w in zip(A[k],A[i])];b[k]-=c*b[i]
    assert b[-1]==inverse_top(p,m,a)

# Tighten R16 with independent auxiliary radii and asymmetric angular cutoffs.
pi_lo,pi_hi=F(333,106),F(355,113)
x=F(33,1000);g=F(141,100);Vlo=F(2,1000)**2;Vroot=F(201,100000)
assert 2*pi_lo**2*F(1,2)*F(3,100)*F(3,200)*F(4,3)*pi_lo*F(3,50)**3>Vlo
assert 2*pi_hi**2*F(1,2)*F(3,100)*F(3,200)*F(4,3)*pi_hi*F(3,50)**3<Vroot**2
kaplo=2*pi_lo*F(1380649,10**29)*300/(F(1055,10**37)*299792458*10**6)
assert kaplo>F(4,5)
sA,sB=F(13,10),F(3,10);gs=2-sA-sB
ra,rb=F(53,100)/sA,F(3,50)/sB
b=F(7,8);assert 1+F(4,5)*gs/2>1/b
# c_n and translation remainder use same b^n (since g>gs).
C=Vroot*F(7,4)*8/(4*pi_lo*g**3);Cs=Vroot*F(7,4)*8/(4*pi_lo*gs**3)
normal=64*pi_hi**2*2**6/Vlo;thermal=F(1,2)+b*b/(1-b*b);q=F(1,100)
def sqrt_up(v):
    s=10**80;return F(isqrt(v.numerator*s*s//v.denominator)+1,s)
def D(t,J):
    z=t*t;return z**J*((2*J+1)/(1-z)+2*z/(1-z)**2)
def E(JA,JB):return Cs*(sqrt_up(D(ra,JA)*D(rb,0))+sqrt_up(D(ra,0)*D(rb,JB)))
def angular(JA,JB):
    e=E(JA,JB);assert x*x*(C+e)**2<q
    return normal*(2+2*x)*e*(2*C+e)*thermal/(1-q)**2
# Search a small exact grid to reduce retained dimensions, not an optimum theorem.
candidates=[]
for JA in range(25,56):
 for JB in range(12,35):
    z=angular(JA,JB)
    if z<F(1,10**9):candidates.append((2*JA*(JA+2)+2*JB*(JB+2),JA,JB,z))
assert candidates
_,JA,JB,eang=min(candidates)
# All self-response polynomial tails (coefficient integrals still must be evaluated).
rho=x/(2+x)
def self_bound(K):
    e=rho**(K+1);ep=4*e*(K+1+rho/(1-rho))
    # Trace-resolvent perturbation with exact retained C,C'; both S,S_K positive contractions.
    ec=E(JA,JB);Cbar=C+ec
    return normal*Cbar**2*thermal*((4*e+2*x*e+ep)/(1-q)+(2+2*x)*2*e*q/(1-q)**2)
K=next(k for k in range(20) if self_bound(k)<F(1,10**9))
# Frequency cutoff: sharper bound in full physical geometry, not auxiliary spheres.
# ||K||_F <= sqrt(3) (3+3u+u^2)e^-u/r^3; use R15 polynomial at gap.
# monotonic of polynomial exp(-u) since derivative = -(u+u^2)e^-u.
# kappa*g >=1.1, <=1.2, exp(-1.1)<1/3; rational proof.
assert kaplo*g>F(11,10)
assert sum(F(11,10)**i/factorial(i) for i in range(9))>3
# Use polynomial at 1.1 directly (monotone bound) and 1/3^n.
def freq_bound(N):
    n=N+1;p=F(1,3);poly=3+3*F(11,10)*n+(F(11,10)*n)**2
    ctail=Vroot*F(7,4)*poly*p**n/(4*pi_lo*g**3)
    ratio=p*p*F(n+1,n)**4;assert ratio<1
    return normal*(2+2*x)*ctail**2/((1-q)*(1-ratio))
N=next(n for n in range(5,60) if freq_bound(n)<F(1,10**9))
# Truncate the interbody Neumann resolvent after terms 0,...,M on kept modes.
# Use improved qactual on the retained transfer, no extra unknown coefficients.
qr=x*x*(C+E(JA,JB))**2;assert qr<q
def roundtrip(M):return normal*(C+E(JA,JB))**2*thermal*(2+2*x)*qr**(M+1)/(1-qr)
M=next(m for m in range(10) if roundtrip(m)<F(1,10**9))
# Total of independently derived exact error bounds, prior to moment and arithmetic error.
errors={'exterior':eang,'internal_resolvent_series':self_bound(K),'Matsubara':freq_bound(N),'roundtrip':roundtrip(M)}
total=sum(errors.values());assert total<F(4,10**9)
print('asymmetric JA,JB',JA,JB,'positive-frequency dimensions',2*JA*(JA+2),2*JB*(JB+2))
print('self polynomial K',K,'Matsubara N',N,'roundtrip M',M)
for k,v in errors.items():print(k,float(v))
print('total normalized truncation error',float(total))
# Actual static all-degree exact calculation (both cutoffs 84 and optimized B are covered).
result=static_sphere(84,a)
(ROOT/'results/r17_static_sphere_J84.json').write_text(json.dumps(result,indent=2)+'\n')
print('static exact rows',result['unique_rows'],'full diagonal dimension',result['full_dimension'],'nonzero',result['nonzero_diagonal'])
for j in (1,2,3,10,20,40,84):
    print('static j,m=0',j,float(a*F(3*j*j,2*j-1)*inverse_top(j-1,0,a)))
res={'scope':'exact rational truncation bounds, not high-precision evaluated dynamic or Mobius response moments','auxiliary_radii_um':[str(sA),str(sB)],'JA':JA,'JB':JB,'positive_frequency_dimensions':[2*JA*(JA+2),2*JB*(JB+2)],'K':K,'N':N,'M':M,'max_contrast':str(x),'q_retained_upper':float(qr),'errors_normalized':{k:{'display':float(v),'exact':str(v)} for k,v in errors.items()},'total_display':float(total),'total_exact':str(total),'remaining_budget_for_1e-8':str(F(1,10**8)-total)}
(ROOT/'results/r17_truncation_budget.json').write_text(json.dumps(res,indent=2)+'\n')
print('R17 exact rational certificates PASS')

from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from itertools import product
from pathlib import Path
import json, sys
import numpy as np
from scipy.linalg import eigh

def fs(x): return str(x)
def rational_interval_sqrt(x, d=10**18):
    y=isqrt((x.numerator*d*d)//x.denominator)
    return F(y,d),F(y+1,d)
def atan_interval(x,N):
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(N)),F(0))
    v=s+(-1)**N*x**(2*N+1)/F(2*N+1)
    return min(s,v),max(s,v)
a,b=atan_interval(F(1,5),32); c,d=atan_interval(F(1,239),12)
pi0,pi1=16*a-4*d,16*b-4*c
assert F('3.141592653589793238462643383279')<pi0<pi1<F('3.141592653589793238462643383280')
# Round outward for small rational arithmetic downstream.
pl,ph=F('3.141592653589793238462643383279'),F('3.141592653589793238462643383280')
s1,t1=rational_interval_sqrt(F(4289)); s2,t2=rational_interval_sqrt(F(39297))
dbounds=[((66-t1)/(67*ph),(66-s1)/(67*pl)),((201-t2)/(138*ph),(201-s2)/(138*pl)),(2/(69*ph),2/(69*pl)),(1/ph,1/pl),((66+s1)/(67*ph),(66+t1)/(67*pl)),((201+s2)/(138*ph),(201+t2)/(138*pl))]
assert all(0<lo<=hi<1 for lo,hi in dbounds)
t=F(1,68086179360); B2=F(136172417760); k=F(1,10**16)
weak=[]
for i,(lo,hi) in enumerate(dbounds,1):
    l=k*lo/(1+k*B2+k*hi/t); u=k*hi
    assert 0<l<u<t and (u-l)/u<F(21,10**6)
    weak.append({'j':i,'lower_exact':fs(l),'upper_exact':fs(u),'lower':float(l),'upper':float(u),'relative_width_upper':float((u-l)/u)})
assert all(F(weak[i]['upper_exact'])<F(weak[i+1]['lower_exact']) for i in range(5))
# Hard seam traction: Fourier filter comparison, based on R25 patch lemma.
C=F(16*81*172950000,2)*(2*F(22,7))**2
assert C<5*10**12
M=3_000_000
Sbound=2*M+F(2*5*10**12,M-1)
assert Sbound<10**7
T2=F(5*10**7,9) # lambda=mu=rho=1; use pi>3
T2lo=F(3,500)/729000
assert T2lo==F(1,121500000)
assert F(96)+F(16,3)+F(1,9)<102 and F(32)+48+F(8,3)<83
# R26 relative-frequency band, ideal R25 approximate match.
xi=F(1,10**6); q=F(987,1334); beta=F(1,1000)
det=(2*xi/q+2/q*(beta+beta/(1-beta))+beta)/(1-beta)
eta=1-2*det**2
assert eta>F('0.9999176')
# Passive perturbation: relative E in shifted internal A(z), terminal-only perturbation excluded.
# Sigma<=alpha for the entire band because shifted foundation remains positive.
loss=F(1,10**6)
loss_det=2*loss/(q*(1-beta)*(1-loss))
# Bound via |t'-t| <= 2*norm(delta X)/gamma; sqrt(eta) >= (1-(1-eta))=eta.
eta_loss=(eta-2*loss_det)**2 # conservative but weaker; use sqrt lower via rational approx instead
root_l,_=rational_interval_sqrt(eta)
eta_loss=(root_l-2*loss_det)**2
assert eta_loss>F('0.9999067')
# finite-thickness layer independent exact polynomial moment example: jump tangential compact support not needed for numerical check,
# choose p=0 normal-only with smooth traces supported inside disk for complementary bound.
# Model layer energy for affine-in-thickness trial, bound in proof; exact scalar benchmark uniform normal jump.
h=F(1,100); kap=F(1); area=F(1,4) # all values divided by pi
# uniform normal displacement jump, constant normal stress, exact energy per pi
assert h*kap*(1/h)**2*h*area==kap*area
J2=F(1,12); divJ2=F(1); strainJ2=F(3,2)
layer_lower=1-h*h*divJ2/(12*J2)
layer_upper=1+h*h*strainJ2/(3*J2)
assert (layer_lower,layer_upper)==(F('0.9999'),F('1.0006'))
chi2=h # rho=omega=kappa=1
assert chi2==F(1,100)
assert F(1,2)/(1-chi2/8)<1 and F(1,6)/(1-chi2/24)<1
axial_error=chi2/2
assert axial_error==F(1,200)

# Exact rational disk polynomial Ritz matrices. p=r-2, y=z; integrals divided by pi.
@lru_cache(None)
def mom(i,j):
    if i%2 or j%2: return F(0)
    a,b=i//2,j//2
    return F(factorial(2*a)*factorial(2*b), 2**(2*(a+b)+2)*4**(a+b)*factorial(a)*factorial(b)*factorial(a+b+1))
def add(*ps):
    out={}
    for p in ps:
        for k,v in p.items(): out[k]=out.get(k,F(0))+v
    return {k:v for k,v in out.items() if v}
def sc(p,c): return {k:v*c for k,v in p.items() if v*c}
def der(p,axis):
    out={}
    for (a,b),v in p.items():
        n=(a,b)[axis]
        if n: out[(a-1,b) if axis==0 else (a,b-1)]=n*v
    return out
@lru_cache(None)
def weightmom(i,j,kind):
    if kind=='r': return 2*mom(i,j)+mom(i+1,j)
    if kind=='one': return mom(i,j)
    N=20
    return sum((F((-1)**k,2**(k+1))*mom(i+k,j) for k in range(N+1)),F(0))+F(2,3*4**(N+1))*mom(i,j)
def ip(p,q,kind):
    return sum((a*b*weightmom(i+k,j+l,kind) for (i,j),a in p.items() for (k,l),b in q.items()),F(0))
def ritz(n,degree):
    basis=[]
    for comp in range(3):
        for i in range(degree+1):
            for j in range(degree+1-i):
                uvw=[{}, {}, {}];uvw[comp]={(i,j):F(1)}
                u,v,w=uvw
                ur,uz=der(u,0),der(u,1); vr,vz=der(v,0),der(v,1);wr,wz=der(w,0),der(w,1)
                A=add(u,sc(v,-n));B=add(sc(u,n),sc(v,-1));C=sc(w,n)
                basis.append((uvw,[ur,wz,add(uz,wr),add(ur,wz),vr,vz],[A,B,C]))
    N=len(basis); K=[[F(0)]*N for _ in range(N)]; mass=[[F(0)]*N for _ in range(N)]
    for i,(u,x,y) in enumerate(basis):
        for j in range(i+1):
            v,a,b=basis[j]
            Mij=sum((ip(p,q,'r') for p,q in zip(u,v)),F(0))
            kij=sum((c*ip(p,q,'r') for c,p,q in zip([2,2,1,1,1,1],x,a)),F(0))
            kij+=sum((c*ip(p,q,'inv') for c,p,q in zip([3,1,1],y,b)),F(0))
            for k,l in [(3,0),(4,1),(5,2)]: kij+=ip(x[k],b[l],'one')+ip(a[k],y[l],'one')
            K[i][j]=K[j][i]=kij;mass[i][j]=mass[j][i]=Mij
    return K,mass

def inertia(A):
    # exact symmetric elimination with 1x1 nonzero pivots. Congruence, not numerical eigenvalues.
    A=[r[:] for r in A];neg=0
    for k in range(len(A)):
        p=A[k][k]
        if p==0: raise ArithmeticError('zero pivot; choose another threshold')
        neg+=p<0
        for i in range(k+1,len(A)):
            for j in range(k+1,i+1):
                A[i][j]-=A[i][k]*A[j][k]/p; A[j][i]=A[i][j]
    return neg

hard=[]; upper_candidates=[]
# degree three yields 30 rational trial coordinates per angular sign.
for n in map(F,['1/2','3/2','5/2','7/2']):
    K,Mm=ritz(n,3)
    approx=eigh(np.array(K,dtype=float),np.array(Mm,dtype=float),eigvals_only=True)
    row={'n':fs(n),'ritz_upper_matrix_approx_first6':approx[:6].tolist(),'certified_upper_thresholds':[]}
    for i in range(3):
        den=10**8
        # strictly larger rational than floating estimate; exact negative pivots verify.
        a=F(int(np.ceil(approx[i]*den))+2,den)
        A=[[k-a*m for k,m in zip(kr,mr)] for kr,mr in zip(K,Mm)]
        neg=inertia(A)
        assert neg>=i+1
        row['certified_upper_thresholds'].append({'index_within_sector':i+1,'threshold':fs(a),'value':float(a),'exact_negative_pivots':neg})
        upper_candidates.extend([a,a])
    hard.append(row)
upper_candidates.sort()
results={'source':'R25 analytic constants and R26 proofs; unit reference lambda=mu=rho=1', 'weak_kappa':fs(k),'weak_intervals':weak,'lambda7_free_lower':fs(t),'hard_sector_ritz':hard,'all_kappa_ordered_upper_first8':[fs(x) for x in upper_candidates[:8]],'traction_high_mode_constant_upper':5000000000000,'traction_sum_bound':fs(Sbound),'traction_norm_squared_upper':fs(T2),'traction_norm_squared_lower':fs(T2lo),'layer_h':fs(h),'layer_axial_relative_dynamic_error_upper':fs(axial_error),'layer_relative_static_interval':[fs(layer_lower),fs(layer_upper)],'band_beta_squared_frequency':fs(beta),'band_detuning_bound':fs(det),'band_efficiency_lower':float(eta),'loss_relative_shifted_form':fs(loss),'loss_efficiency_lower':float(eta_loss),'notes':'Ritz upper thresholds use exact rational congruence; floating eigensolver only proposes thresholds. Not lower bounds or continuum eigenvalue estimates. No physical measurement.'}
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('r26_certificate.json');out.write_text(json.dumps(results,indent=2)+'\n')
print('PASS: exact weak intervals; Fourier traction arithmetic; scaled port and loss budgets; rational Ritz inertia')
print('weak max width',max(x['relative_width_upper'] for x in weak))
print('all-kappa upper first8',[(str(v),float(v)) for v in upper_candidates[:8]])
print('band',float(eta),'loss',float(eta_loss),'T2',float(T2))

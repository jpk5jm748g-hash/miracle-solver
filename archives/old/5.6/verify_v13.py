"""V13 exact continuous-wave-number certificate and synthetic count-model checks."""
from pathlib import Path
import math,json,platform
import sympy as s
from fractions import Fraction as F
import numpy as np
root=Path(__file__).resolve().parent
# Exact Machin enclosure and Hurwitz determinant bounds on x=k^2 in [0,36].
def ab(q,n):
    a=sum((-1)**j*s.Rational(1,(2*j+1)*q**(2*j+1)) for j in range(n)); b=a+(-1)**n*s.Rational(1,(2*n+1)*q**(2*n+1)); return min(a,b),max(a,b)
a,b=ab(5,25);c,d=ab(239,8);p0=16*a-4*d;p1=16*b-4*c
Q0=s.Rational(8674456993,10**9); dq=s.Rational(1,10**8)
assert Q0-dq<(15*p0/16)**2<(15*p1/16)**2<Q0+dq
x,Q,l,y=s.symbols('x Q l y',real=True)
A=l+x/10
real=(l+s.Rational(12,5))*(A*A-Q*x+x*(x/2+s.Rational(14,5))/2)+s.Rational(7,5)*A-s.Rational(63,100)*x
imag=2*(l+s.Rational(12,5))*A+s.Rational(7,5)
p=s.Poly(s.expand(real**2+Q*x*imag**2),l);a=p.all_coeffs()
# Verify the polynomial is the paired complex block characteristic polynomial.
k,q=s.symbols('k q',real=True);B=s.Matrix([[-k*k/10-s.I*q*k,k*k/2,s.Rational(1,2)],[-k*k/2-s.Rational(14,5),-k*k/10-s.I*q*k,-s.Rational(9,20)],[-s.Rational(14,5),0,-s.Rational(12,5)]])
assert s.expand((l*s.eye(3)-B).det()-(real+s.I*q*k*imag).subs({x:k*k,Q:q*q}))==0
# Bernstein positivity certificate with rational lower coefficients on Q interval.
# Shift Q about Q0 and bound all nonconstant powers by absolute values times dq^j.
def bernstein(poly,lo,hi):
    n=len(poly)-1; width=hi-lo
    p=[sum(poly[j]*math.comb(j,i)*lo**(j-i)*width**i for j in range(i,n+1)) for i in range(n+1)]
    return [sum(p[i]*F(math.comb(j,i),math.comb(n,i)) for i in range(j+1)) for j in range(n+1)]
cert=[]
for j in range(1,7):
    H=s.Matrix(j,j,lambda i,k:a[2*k-i+1] if 0<=2*k-i+1<=6 else 0)
    dp=s.Poly(s.expand(H.det(method='domain-ge')),x); power=min(i for (i,),v in dp.terms()); d=s.Poly(s.expand(dp.as_expr()/x**power),x)
    poly=[]
    for i in range(d.degree()+1):
        co=s.Poly(s.expand(d.nth(i).subs(Q,Q0+y)),y)
        lower=co.nth(0)-sum(abs(v)*dq**j0 for (j0,),v in co.terms() if j0)
        poly.append(F(int(s.numer(lower)),int(s.denom(lower))))
    nleaves=0; minb=None; maxdepth=0; stack=[(F(0),F(36),0)]
    while stack:
        lo,hi,depth=stack.pop(); coeff=bernstein(poly,lo,hi)
        if min(coeff)>0:
            nleaves+=1; minb=min(coeff) if minb is None else min(minb,min(coeff));maxdepth=max(maxdepth,depth)
        else:
            assert depth<20,(j,lo,hi, min(coeff));mid=(lo+hi)/2;stack.extend([(lo,mid,depth+1),(mid,hi,depth+1)])
    cert.append({'minor':j,'removed_x_power':power,'degree':d.degree(),'leaves':nleaves,'max_depth':maxdepth,'min_Bernstein_lower_float':float(minb)})
# High wave number k>=6, use V3 normalized Gershgorin bound (V9 sharper rational).
assert s.Rational(36,10)-s.Rational(8911,3000)>0
# Diffusive branch coefficient by implicit expansion.
nu=s.symbols('nu',real=True); pp=(real+s.I*q*k*imag).subs({x:k*k,Q:q*q,l:-s.I*q*k-nu*k*k})
assert s.solve(s.expand(pp).coeff(k,2),nu)==[s.Rational(41,20)]
# Harmonic stationary generator identity and deterministic entropy derivative.
r,n,P,gR=s.symbols('r n P gR',positive=True)
R1,R2,g1,g2,r1,r2=s.symbols('R1 R2 g1 g2 r1 r2',positive=True)
nstar=g1/R1; rstar=(P-gR*nstar)/(R1*nstar)
f1=(R1*n-g1)*r1; f2=(R2*n-g2)*r2; fn=P-(gR+R1*r1+R2*r2)*n
entropy=(1-rstar/r1)*f1+f2+(1-nstar/n)*fn
assert s.simplify(entropy+P*(n-nstar)**2/(n*nstar)+(g2-R2*nstar)*r2)==0
# Critical extinction inequality constants in the normalized initial reservoir case.
# For Y>=S/(16L^2) use D0<=n_* L; otherwise |z|^2>=S/(4L).
# Exact volume-normalized example (not a simulated decay rate).
L=s.Integer(16);kap=s.Rational(1,10);R=s.Integer(1);ns=s.Integer(1);gam=s.Integer(1)
cc=min(R/(4*L),kap/(8*ns*L**3));
# Synthetic simulation: exact Gillespie waiting times and integrated time averages.
def sim(K,seed,T=150.,burn=50.):
    rng=np.random.default_rng(seed);t=0.;u1=int(1.4*K);u2=0;v=K; sums=np.zeros(6);dt_sum=0.; events=0
    while t<T:
        rates=(2.4*K,v,u1,1.4*u2,(u1+1)*v/K,(u2+1)*v/K); total=sum(rates);dt=rng.exponential(1/total);w=max(0.,min(t+dt,T)-max(t,burn));
        if w:
            sums+=w*np.array([u1/K,u2/K,v/K,u1*(u1-1)/K**2,u2*(u2-1)/K**2,float(u1>0)]);dt_sum+=w
        t+=dt
        if t>=T:break
        e=rng.random()*total; c=0.;j=0
        for j,rate in enumerate(rates):
            c+=rate
            if e<c:break
        if j==0:v+=1
        elif j==1:v-=1
        elif j==2:u1-=1
        elif j==3:u2-=1
        elif j==4:u1+=1;v-=1
        else:u2+=1;v-=1
        events+=1
    return sums/dt_sum,events
simres=[]
for K in (40,160,640):
    arr=[];ev=0
    for i in range(3):
        v,ne=sim(K,20261201+K+i);arr.append(v);ev+=ne
    vals=np.mean(arr,axis=0);simres.append({'K':K,'density_winner':float(vals[0]),'density_loser':float(vals[1]),'reservoir':float(vals[2]),'g2_winner':float(vals[3]/vals[0]**2),'winner_positive_probability_time_average':float(vals[5]),'events':ev,'replicas':3,'burn_time':50,'averaging_time_per_replica':100,'between_replica_density_sd':float(np.std(np.array(arr)[:,0],ddof=1))})
res={'scope':'Exact arithmetic Hurwitz and entropy identities; finite-time synthetic Gillespie diagnostics, not formal proof or exact stationary estimates.','python':platform.python_version(),'sympy':s.__version__,'numpy':np.__version__,'Q_interval':[str(Q0-dq),str(Q0+dq)],'hurwitz':cert,'high_k':'|k|>=6 by inherited explicit analytic bound','nu':'41/20','critical_c_example':str(cc),'count_simulation':simres}
(root/'results/v13_verification.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))

#!/usr/bin/env python3
"""Global phase-constrained R13 branch comparison, independent residual checks.
128 sign regions cover every global minimum by the analytic R19 bounds.
Exact rational comparisons, Taylor arithmetic with conservative IEEE bounds.
No unrestricted continuous-phase claim.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import json, math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import r12_verify as r
import r13_certify as r13
ROOT=Path(__file__).resolve().parent
N,E,D=r.N,r.E,r.D; ne=r.n_elec
# Rational lower bounds for tanh positive arguments (exp Taylor lower sum).
def th_lower(x):
    t=F(1);s=t
    for j in range(1,15):t=t*(2*x)/j;s+=t
    return (s-1)/(s+1)
assert F(297,1750)>F(41,100)**2
assert F(11,100)*2/F(314,100)<F(71,1000)
for x in (F(41,100),F(9,10)):
    assert th_lower(x)-F(5,7)*x>F(71,1000)
assert th_lower(F(9,10))>F(716,1000)
B=F(5,7)-1+F(716,1000)**2-F(11,100)
AA=F(113,2); m=F(1,20)
assert B>m and (AA-m)*(B-m)>F(7,2)
# Re-evaluate each rational center independently with small-angle Taylor phases.
# For |x|<1, degree 20 cos / 21 sin tails <1/21!, arithmetic input/output
# error <=1e-12 per matrix entry, including derivative entries. Exact field
# energy/gradient uses rational r13 gate Taylor polynomial (tail <1e-38).
def phase(x):
    assert abs(x)<1
    p=1.+0j;s=p
    for j in range(1,23):p=p*(1j*x)/j;s+=p
    return s
bonds=r.make_bonds(False)
Kinv=r13.A*F(1000,9);L=r13.L;b=r13.b; vg=np.array(r13.vg,dtype=object)
assert np.max(np.abs(np.array(L,dtype=float)))<100

def mat(x):
    v,a,d=x[:N],x[N:N+E],x[N+E:];h=np.zeros((ne,ne),complex);p=np.zeros_like(h)
    dv=np.zeros((N,ne,ne),complex); da=np.zeros((E,ne,ne),complex);dd=np.zeros((N,ne,ne),complex)
    for i in range(N):
        for orb,mu,z in [(0,.16,.34),(1,.07,.06)]:
            j=4*i+2*orb;h[j,j]=v[i]-mu+z;h[j+1,j+1]=v[i]-mu-z
        j=4*i;h[j:j+2,j+2:j+4]=h[j+2:j+4,j:j+2]=.23*np.eye(2)
        dv[i,j:j+4,j:j+4]=np.eye(4)
        q=phase(float(r.theta[i]));p[j+2,j+3]=d[i]*q;p[j+3,j+2]=-d[i]*q
        dd[i,j+2,j+3]=q;dd[i,j+3,j+2]=-q
    for i,j,T,path in bonds:
        orb=0 if abs(T[0,0].real+.18)<1e-10 else 1
        I=slice(4*i+2*orb,4*i+2*orb+2);Q=slice(4*j+2*orb,4*j+2*orb+2)
        assert np.count_nonzero(path)==1
        k=int(np.flatnonzero(path)[0]);c=int(path[k]);assert c in (-1,1)
        B=T*phase(-.5*c*a[k]);h[I,Q]+=B;h[Q,I]+=B.conj().T
        A=-.5j*c*B;da[k,I,Q]+=A;da[k,Q,I]+=A.conj().T
    z=np.zeros_like(h)
    H=np.block([[h,p],[p.conj().T,-h.conj()]])
    deriv=np.array([np.block([[x,z],[z,-x.conj()]]) for x in np.r_[dv,da]]+[np.block([[z,x],[x.conj().T,z]]) for x in dd])
    return H,deriv

def exp_minus(x):
    y=-x/64;t=np.ones_like(x);z=t.copy()
    for j in range(1,21):t=t*y/j;z+=t
    for _ in range(6):z=z*z
    return z

def log1p_poly(y):
    s=y/(2+y);p=s.copy();out=p.copy()
    for j in range(1,20):p=p*s*s;out+=p/(2*j+1)
    return 2*out
rows=json.loads((ROOT/'r19_branches_results.json').read_text())['rows'];assert len(rows)==128
assert len({q['end'] for q in rows})==128
checks=[];max_orth=0.;max_res=0.;max_grad=0.
for q in rows:
    xq=np.array([F(str(t)) for t in q['center']],dtype=object);v=xq[:N];a=xq[N:N+E];d=xq[N+E:]
    assert all(F(9,10)<abs(t)<F(7,5) for t in d)
    assert all(abs(t)<F(3,100) for t in v) and all(abs(t)<1 for t in a)
    H,der=mat(xq.astype(float));w,U=np.linalg.eigh(H)
    assert np.max(abs(w))<3 and np.max(abs(U))<1.1 and np.max(abs(H))<3
    # Explicit 64-term sums, independent of LAPACK's internal products.
    orth=np.zeros_like(H);hq=np.zeros_like(H)
    for j in range(D):orth+=U[j,:,None].conj()*U[j,None,:];hq+=H[:,j,None]*U[j,None,:]
    oe=float(np.max(abs(orth-np.eye(D))));re=float(np.max(abs(hq-U*w[None,:])))
    assert oe<1e-11 and re<1e-11
    max_orth=max(max_orth,oe);max_res=max(max_res,re)
    ex=exp_minus(2*abs(w));th=np.sign(w)*(1-ex)/(1+ex)
    T=(U*th)@U.conj().T
    e=-.25*np.sum(abs(w)+log1p_poly(ex))
    eg=-.25*np.einsum('ij,kji->k',T,der,optimize=False).real
    # Normal-order and nref linear terms cancel exactly in the functional.
    z=v-vg;field=-F(1,2)*(z@Kinv@z)+F(1,2)*(a@L@a)-b@a+F(5,14)*(d@d)-N*F(23,100)
    stat=np.r_[-Kinv@z,L@a-b,F(5,7)*d].astype(float)
    gn=float(np.linalg.norm(stat+eg));max_grad=max(max_grad,gn)
    assert gn<1e-6
    # Conservative exact norm/energy error budgets (proof in R19 section).
    grad=F(1,100000) # includes proposed numerical gradient and evaluation errors
    value=field+F.from_float(float(e)); ev=F(1,100000)
    # max_v correction <= .003 ||F_v||^2 / 2; mixed derivative <=10;
    # ||grad Phi|| <= (1+.03) grad, and region strong convexity m=.05.
    lo=value-ev-(F(103,100)*grad)**2/(2*m)
    hi=value+ev+F(3,2000)*grad**2
    checks.append(dict(sign=q['end'],energy_proposal=float(value),lower=float(lo),upper=float(hi),gradient_proposal=gn,lower_exact=str(lo),upper_exact=str(hi)))
positive=next(c for c in checks if c['sign']=='++++++++');upper=F(positive['upper_exact'])
margin=min(F(q['lower_exact'])-upper for q in checks if q['sign']!='++++++++')
assert margin>F(11,1000),float(margin)
out=dict(scope='global minimizer selection for ORIGINAL R13 signed-amplitude phase-constrained graph; continuous phase relaxation is outside this model',regions=128,sitewise_amplitude_lower=.9,global_strong_convexity_per_region=float(m),max_orthogonality_entry_residual=max_orth,max_eigen_entry_residual=max_res,max_gradient_proposal=max_grad,global_value_gap_other_sign_regions_lower=float(margin),positive_region_value_enclosure=[positive['lower'],positive['upper']],global_minimizers='exactly two, related by global sign; R13 positive root is the positive representative',checks=checks)
(ROOT/'r19_global_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS R19 global sign selection:',float(margin),'max gradient',max_grad)

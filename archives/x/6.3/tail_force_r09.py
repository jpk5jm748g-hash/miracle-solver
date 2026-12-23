#!/usr/bin/env python3
"""Exponentially damped nuclear trace; exact perimetric force-remainder integration."""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from math import comb, factorial
import json,time
import helium_r04 as h4
import hylleraas_cert as h
from observables_r03 import rl,ru,outward
from gaussian_helium import PI,add,scale
from odd_rellich_r06 import transfer
from observables_r04 import trace

# s=2a+b+c, u=b+c, t=b-c. Horner in s.
@lru_cache(None)
def bc(j,k):
    return [sum(comb(j,l)*comb(k,m)*(-1)**(k-m) for l in range(j+1) for m in range(k+1) if l+m==n) for n in range(j+k+1)]
def perim(f):
    by={}
    for (i,j,k),v in f.items():
        row=by.setdefault(i,{})
        for l,x in enumerate(bc(j,k)):
            a=(0,l,j+k-l);row[a]=row.get(a,0)+v*x
    p={}
    for i in range(max(by),-1,-1):
        q=dict(by.get(i,{}))
        for (a,b,c),v in p.items():
            for x,w in [((a+1,b,c),2),((a,b+1,c),1),((a,b,c+1),1)]:q[x]=q.get(x,0)+w*v
        p={k:v for k,v in q.items() if v}
    return p

def trace_poly(f):
    t={}
    for (i,j,k),v in f.items():t[i+j+k]=t.get(i+j+k,0)+v*(-1)**k
    return {(i,0,n-i):v*comb(n,i) for n,v in t.items() for i in range(n+1) if v}

@lru_cache(None)
def angular(i,j):
    # t=1+v, integrand (t-1)^i(2-t)^j t^(1-i-j).
    R=L=F(0)
    for a in range(i+1):
        for b in range(j+1):
            c=comb(i,a)*comb(j,b)*(-1)**(i-a+b)*2**(j-b);d=a+b+2-i-j
            if d==0:L+=c
            else:R+=c*(F(2)**d-1)/d
    return R,L
@lru_cache(None)
def integ(i,j,k,z):
    assert i+j>=2
    fac=F(factorial(i+j-2)*factorial(k),(2*z)**(i+j+k))
    r,l=angular(i,j)
    return fac*r,fac*l

def main():
    st=time.monotonic();a=json.loads(Path('he_r04_22_1_finite.json').read_text());z=F(a['zeta']);assert z>0
    f={tuple(k):c for k,c in zip(a['exponents'],a['coefficients']) if c};h4.r3.configure(z)
    p=perim(f);g=h4.plus((p,1),(trace_poly(f),-1));assert all(i+j>=1 for i,j,k in g)
    # independent check of change of variables at rational points
    for A,B,C in [(1,2,3),(0,0,1),(2,1,0),(1,0,0)]:
        ev=lambda P,x,y,z:sum(v*x**i*y**j*z**k for (i,j,k),v in P.items())
        assert ev(p,A,B,C)==ev(f,2*A+B+C,B+C,B-C)
    # The common angular factor cancels; Jacobian |d(s,u,t)/d(a,b,c)|=4.
    den=h.I(h4.oldmul(h4.pmul(f,f),h.dict_poly(h.w)))
    p2=h4.pmul(g,g);num=h4.oldmul(p2,{(1,1,0):1,(1,0,1):1,(0,1,1):1,(0,0,2):1})
    R=L=F(0)
    for k,v in num.items():
        r,l=integ(*k,z);R+=v*r;L+=v*l
    lo,hi=scale(add((R,R),scale((h.ln2_lo,h.ln2_hi),L)),4/den)
    assert 0<=lo<=hi
    beta=F('-2.071');EL,EU,A,Y,X=transfer(a,beta)
    # For d=psi-phi, ||Delta_i d|| <=2||T d||; trace bound from R06.
    tr=trace(A,2*X,ru(F(2))*Y)
    err=F(8,3)*X+ru(8*PI[1]*z*h.ln2_hi)*tr
    rem=ru(hi)+err
    out={'source':'he_r04_22_1_finite.json','damping_exponent':str(z),'trial_remainder_norm_squared':outward(lo,hi),'trial_remainder_norm_upper':str(ru(hi)),'wavefunction_graph_error':str(X),'trace_error_upper':str(tr),'remainder_error_upper':str(err),'exact_remainder_norm_upper':str(rem),'old_R08_remainder_norm_upper':str(F(4,3)*F(json.loads(Path('vector_tail_r05_results.json').read_text())['laplacian_true_norm_upper'])),'scope':'single-electron damped trace remainder, normalized wavefunction; point-Coulomb model'}
    Path('tail_force_r09_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:float(F(v)) if k.endswith('upper') or k=='wavefunction_graph_error' else v for k,v in out.items()},indent=2),flush=True);print('seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':main()

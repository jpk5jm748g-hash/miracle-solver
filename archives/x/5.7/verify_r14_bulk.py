#!/usr/bin/env python3
"""R14 exact defect-layer comparison for full Hubbard--Holstein charge sectors.
No boson truncation; proof in manuscript. Finite-volume lower bounds only.
Integer Sylvester determinants certify the scalar Jacobi comparison eigenvalue.
"""
from fractions import Fraction as F
import math,json
from pathlib import Path
# t_h=Omega=1, g=.01; centered model with repulsion u.
S=10**6; z=6; g=F(1,100); rlo=1-g*g

def sqrtlo(x,scale=10**14):
    return F(math.isqrt(x.numerator*scale**2//x.denominator),scale)

def jacobi(V,U,q0):
    u=F(U)-2*g*g; a=u/2-z
    Q=list(range(q0,V+1,2))
    ds=[int(a*q*S) for q in Q]
    assert all(F(d,S)==a*q for d,q in zip(ds,Q))
    # norm of block q->q+2: z sqrt(2*(V-q)*(k+1)), q=q0+2k.
    bs=[2*z*z*(V-q)*(k+1)*S*S for k,q in enumerate(Q[:-1])]
    def positive(x):
        p=1; d=ds[0]-x
        if d<=0:return False
        for b,di in zip(bs,ds[1:]):
            p,d=d,(di-x)*d-b*p
            if d<=0:return False
        return True
    # integer lower/upper bracket of smallest comparison eigenvalue.
    low=min(ds)-S*4*z*V-S; high=min(ds)
    assert positive(low) and not positive(high)
    while high-low>1:
        mid=(high+low)//2
        if positive(mid):low=mid
        else:high=mid
    assert positive(low) and not positive(high)
    return F(low,S),F(high,S)

rows=[]
for V in [8,64,216,512]:
  for U in [12,24,48,64,96,128,192,256,384]:
    u=F(U)-2*g*g;a=u/2-z
    lo,hi=jacobi(V,U,1)
    d=(sqrtlo(u*u+16*rlo*rlo)-u)/4
    gap=2*(lo+V*d)
    # R12 scalar form bound (rounded comparison only).
    b=2*z; aa=float(a); dd=float(d); delta=1/V
    xstar=.5*(1-aa/math.hypot(aa,b));x=max(delta,xstar)
    old=2*V*(aa*x-b*math.sqrt(x*(1-x))+dd)
    # R14 analytic layer-count quadratic bound (when a>0).
    analytic=None if a<=0 else 2*(a-z*z*(V-1)/a+V*d)
    rows.append(dict(V=V,U=U,comparison_eigenvalue_lower=str(lo),comparison_eigenvalue_upper=str(hi),charge_gap_lower_exact=str(gap),charge_gap_lower=float(gap),r12_scalar_bound_rounded=old,analytic_layer_bound=None if analytic is None else float(analytic)))
# Validate the combinatorial bounds against all spinful 4-site ring occupation states.
# Count exact allowed moves, including both spin channels, not amplitudes.
V=4; z0=2; edges=[(i,(i+1)%V) for i in range(V)]
checks=0
for state in range(1<<(2*V)):
    occ=[((state>>(2*i))&1)+((state>>(2*i+1))&1) for i in range(V)]
    q=sum((n-1)**2 for n in occ);q0=abs(sum(occ)-V);k=(q-q0)//2
    counts={-2:0,0:0,2:0}
    for a,b in edges:
        for i,j in [(a,b),(b,a)]:
            for spin in [0,1]:
                ii=2*i+spin;jj=2*j+spin
                if ((state>>ii)&1) and not ((state>>jj)&1):
                    dq=(occ[i]-2)**2+occ[j]**2-(occ[i]-1)**2-(occ[j]-1)**2
                    counts[dq]+=1
    assert counts[0]<=z0*q and counts[2]<=z0*(V-q) and counts[-2]<=2*z0*k
    checks+=1
out=dict(scope='finite-volume full model with all hopping and untruncated local oscillators; no homogeneous thermodynamic gap claim',exact_integer_Sylvester=True,occupation_states_checked=checks,rows=rows)
Path('results/r14_bulk_layers.json').write_text(json.dumps(out,indent=2)+'\n')
for V in [8,64,216,512]:
    print('V',V,[(r['U'],round(r['charge_gap_lower'],6),round(r['r12_scalar_bound_rounded'],6)) for r in rows if r['V']==V])
print('exact checks passed',checks)

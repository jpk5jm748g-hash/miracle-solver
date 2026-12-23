#!/usr/bin/env python3
"""R15 certificates: exact three-pair parity-Weyl phase identity and all d=5 signs.

The universal d odd theorem is proved by symbolic group algebra in the manuscript.
Here all finite arithmetic is integral in Z[i,z]/Phi_d(z) or Z[sqrt(5)].
NO floating-point comparisons are used for pass/fail, including exhaustive maximum.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from itertools import product
import hashlib
import json
from pathlib import Path

import sympy as sp

I_PHASES=((1,0),(0,1),(-1,0),(0,-1))
z=sp.Symbol('z')

def conj(u): return u[0],-u[1]
def mult(u,v): return u[0]*v[0]-u[1]*v[1],u[0]*v[1]+u[1]*v[0]
def signed_group_labels(d): return [(p,q) for p in range(d) for q in range(d) if (p,q)!=(0,0)]
def neg(a,d):return (-a[0])%d,(-a[1])%d

def coeff_arrays(d,phase_values):
    """Full cubic from all ordered a,b,-a-b in the Weyl group algebra."""
    labels=signed_group_labels(d)
    u={a:(1,0) for a in labels}
    g=(1,0); h=(0,2%d); k=(1,(-2)%d)
    for a,v in zip((g,h,k),phase_values):
        u[a]=v;u[neg(a,d)]=conj(v)
    rr=[0]*d;ii=[0]*d
    inv2=pow(2,-1,d)
    for a in labels:
      for b in labels:
        c=((-a[0]-b[0])%d,(-a[1]-b[1])%d)
        if c==(0,0):continue
        w=mult(mult(u[a],u[b]),u[c])
        j=inv2*(a[1]*b[0]-a[0]*b[1])%d
        rr[j]+=d*w[0];ii[j]+=d*w[1]
    return rr,ii

def predicted_arrays(d,phases):
    # T=T0+12d sum s^2 + 24d cos(2pi/d) sum s_i s_j
    #          +12d cos(2pi/d) Re((z_g-1)(conj(z_h)-1)(conj(z_k)-1)).
    s=[1-v[0] for v in phases]
    cg=(phases[0][0]-1,phases[0][1])
    ch=(phases[1][0]-1,-phases[1][1])
    ck=(phases[2][0]-1,-phases[2][1])
    tri=mult(mult(cg,ch),ck)[0]
    rr=[0]*d;ii=[0]*d
    rr[0]=-2*d*(d*d-1)+12*d*sum(x*x for x in s)
    coef=12*d*(s[0]*s[1]+s[0]*s[2]+s[1]*s[2])+6*d*tri
    rr[1]+=coef;rr[d-1]+=coef
    return rr,ii

def reduce_equal(d,L,R):
    phi=sp.Poly(sp.cyclotomic_poly(d,z),z,domain='ZZ')
    return sp.Poly(sum((a-b)*z**k for k,(a,b) in enumerate(zip(L,R))),z,domain='ZZ').rem(phi).is_zero

def test_three_phase():
    cases={5:I_PHASES,7:I_PHASES,9:I_PHASES,11:((1,0),(0,1),(-1,0)),15:((1,0),(-1,0))}
    report=[]; digest=hashlib.sha256()
    for d,ph in cases.items():
        n=0
        for triple in product(ph,repeat=3):
            ar,ai=coeff_arrays(d,triple)
            pr,pi=predicted_arrays(d,triple)
            assert reduce_equal(d,ar,pr) and reduce_equal(d,ai,pi),(d,triple)
            digest.update(f'{d},{triple}:{ar}:{ai}\n'.encode())
            n+=1
        report.append({'dimension':d,'exact_phase_triplets':n,'status':'EXACT_PASS'})
        print('R15 full cyclotomic cubic d=',d,'triplets=',n,'PASS')
    # For 3 flipped inverse pairs, T0+144d+192d cos(2pi/d).
    for d in (5,7,9,11,15):
        ar,ai=coeff_arrays(d,((-1,0),)*3)
        expected=[0]*d
        expected[0]=-2*d*(d*d-1)+144*d
        expected[1]+=96*d;expected[d-1]+=96*d
        assert reduce_equal(d,ar,expected) and reduce_equal(d,ai,[0]*d)
    return report,digest.hexdigest()

def exact_nonnegative_sqrt5(a:int,b:int)->bool:
    """Sign of a+b*sqrt(5), with a,b integers, provably exactly."""
    if a==0:return b>=0
    if b==0:return a>=0
    if a>0 and b>0:return True
    if a<0 and b<0:return False
    if a>0 and b<0:return a*a>=5*b*b
    return 5*b*b>=a*a

def exact_d5_all_signs():
    """Independent complete Z[i,z] triple enumeration + integer Walsh transform.

    Conjugate-paired Weyl labels give 12 sign variables. The cubics are exact
    in Q(sqrt5), and maximum comparisons use integer squares only.
    """
    d=5
    labels=signed_group_labels(d)
    canonical=lambda a: min(a,neg(a,d))
    pairs=sorted({canonical(a) for a in labels})
    assert len(pairs)==12
    ix={a:j for j,p in enumerate(pairs) for a in (p,neg(p,d))}
    # C[mask][k] counts ordered Weyl triples whose inverse-pair incidence
    # has XOR mask and whose exact cocycle is zeta_5**k.
    C=defaultdict(lambda:[0]*d)
    for a in labels:
      for b in labels:
        c=((-a[0]-b[0])%d,(-a[1]-b[1])%d)
        if c==(0,0):continue
        mask=(1<<ix[a])^(1<<ix[b])^(1<<ix[c])
        power=(pow(2,-1,d)*(a[1]*b[0]-a[0]*b[1]))%d
        C[mask][power]+=1
    size=1<<len(pairs)
    T=[[0]*d for _ in range(size)]
    for m,v in C.items():T[m]=v[:]
    # Exact Walsh-Hadamard transform: T[flipmask,k] is the coefficient
    # of zeta_5**k in the unnormalised 3rd trace divided by dimension d.
    block=1
    while block<size:
      for start in range(0,size,block*2):
        for i in range(start,start+block):
          x=T[i][:];y=T[i+block][:]
          T[i]=[a+b for a,b in zip(x,y)]
          T[i+block]=[a-b for a,b in zip(x,y)]
      block*=2
    histogram=Counter()
    optimum=(480,480) # T=(A2+B2*sqrt(5))/2, exact optimum 240+240sqrt5
    maxima=[]
    for m,v in enumerate(T):
      assert v[1]==v[4] and v[2]==v[3]
      # 2T = A2 + B2 sqrt5
      a2=d*(2*v[0]-v[1]-v[2])
      b2=d*(v[1]-v[2])
      assert exact_nonnegative_sqrt5(optimum[0]-a2,optimum[1]-b2),('MAX VIOLATION',m,a2,b2)
      histogram[(a2,b2)]+=1
      if (a2,b2)==optimum:maxima.append(m)
    assert len(maxima)==50
    assert sum(histogram.values())==4096 and len(histogram)==13
    # Concrete witness for g=(1,0),h=(0,2),k=(1,-2).
    witness_labels=((1,0),(0,2),(1,3))
    witness_mask=sum(1<<ix[a] for a in witness_labels)
    assert witness_mask in maxima
    # compare a few nonoptimal points directly, no Walsh transform.
    for m in (0,1,2,3,22,38,4095):
        ph={a:(-1 if (m>>ix[a])&1 else 1) for a in labels}
        w=[0]*5
        for a in labels:
          for b in labels:
            c=((-a[0]-b[0])%5,(-a[1]-b[1])%5)
            if c==(0,0):continue
            p=3*(a[1]*b[0]-a[0]*b[1])%5
            w[p]+=ph[a]*ph[b]*ph[c]
        assert w==T[m],('direct mismatch',m)
    hist=[{'two_alpha':a,'two_beta':b,'count':count} for (a,b),count in sorted(histogram.items())]
    print('R15 all 4096 five-dimensional sign assignments: EXACT PASS; 50 maximizers; 13 moment levels')
    return {'dimension':5,'independent_pairs':12,'assignments':4096,
     'max_cubic_trace_exact':'240+240*sqrt(5)',
     'maximum_coefficient_doubled':[480,480], 'maximum_attainers':50,
     'distinct_cubic_values':13,'witness_pair_labels':[list(a) for a in witness_labels],
     'witness_sign_mask':witness_mask,'exact_integer_histogram':hist,
     'SIC_deficit_exact':'12/25 - 8*(1+sqrt(5))/(25*sqrt(6))',
     'SIC_deficit_numerical_FOR_DISPLAY_ONLY':'0.05724184971547524091909430',
     'full_rank_one_SIC_for_all_dimensions':'NOT_CLOSED','status':'EXACT_PASS'}

def main():
   report,digest=test_three_phase()
   d5=exact_d5_all_signs()
   data={'scope':'R15 exact arithmetic tests and symbolic all-odd-dimensional group-algebra theorem',
    'three_phase_cyclotomic_checks':sum(x['exact_phase_triplets'] for x in report),
    'tests':report,'third_moment_digest_sha256':digest,
    'exact_all_sign_d5':d5,'status':'EXACT_PASS',
    'all_dimension_rank_one_SIC_existence':'NOT_CLOSED'}
   out=Path(__file__).resolve().parents[1]/'certificates'/'r15_three_phase_exact.json'
   out.write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
   print('R15: EXACT_PASS. certificate',out)

if __name__=='__main__':main()

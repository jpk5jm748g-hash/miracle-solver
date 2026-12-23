#!/usr/bin/env python3
"""Exact cyclotomic Gaussian WH nonvanishing certificates.

psi_j = t^(j*j) z^j / sqrt(N), t=1/(4d), z=exp(2*pi*i/(4d)).
For d=2..12 verifies all Weyl ambiguity numerators are NONZERO in Q(zeta_4d).
The all-d proof is separate and uses a strict dominant-term bound.
No floating point or optimization in the exact checker.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
from sympy import Symbol, Poly, ZZ, cyclotomic_poly

def exact_cert(d: int) -> dict:
    assert d>=2
    z=Symbol('z')
    phi=Poly(cyclotomic_poly(4*d,z),z,domain=ZZ)
    base=4*d
    degree=2*(d-1)**2
    scale=base**degree
    nonzero=0
    digest=hashlib.sha256()
    for p in range(d):
        for q in range(d):
            coeff={}
            for j in range(d):
                k=(j+p)%d
                exponent=(j*j+k*k)
                assert exponent<=degree
                a=(j-k+4*q*j)%(4*d)
                coeff[a]=coeff.get(a,0)+base**(degree-exponent)
            F=Poly.from_dict({(e,):v for e,v in coeff.items()},z,domain=ZZ)
            r=F.rem(phi)
            assert not r.is_zero, f'vanishing ambiguity for d={d},p={p},q={q}'
            digest.update(f'{d}:{p}:{q}:'.encode())
            for (e,),a in sorted(r.terms()):
                digest.update(f'{e}={a};'.encode())
            nonzero+=1
    assert nonzero==d*d
    return {'d':d,'field':f'Q(zeta_{4*d})', 'cyclotomic_degree':phi.degree(),
            'exact_nonzero_ambiguities':nonzero,
            'canonical_remainders_sha256':digest.hexdigest(),
            'normalization_N_denominator_scale':scale}

def bound_proof(d:int):
    # Test all d-independent monotonicity claims over finite samples (not all-d proof).
    for p in range(1,d):
        ss=[j*j+((j+p)%d)**2 for j in range(d)]
        m=min(p*p,(d-p)**2)
        expected=2 if 2*p==d else 1
        assert min(ss)==m and ss.count(m)==expected
        assert all(s>=m+1 for s in ss if s!=m)
    # rational inequality 1-(d-1)/(4d)>0, sqrt(2)-(d-2)/(4d)>0
    assert 4*d>(d-1)
    assert 4*d>(d-2)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--max-d',type=int,default=12)
    ap.add_argument('--output',default='certificates/gaussian_all_d_exact.json')
    args=ap.parse_args()
    out=[]
    for d in range(2,args.max_d+1):
        bound_proof(d)
        item=exact_cert(d)
        out.append(item)
        print(f'PASS d={d:2}: {d*d:3} exact nonzero Weyl overlaps in {item["field"]}',flush=True)
    doc={'result':'PASS','range':[2,args.max_d],
         'method':'integer cyclotomic reductions, exact nonzero remainders',
         'all_d_proof':'strict minimal-exponent dominance in Main section R4',
         'checked_count':sum(x['exact_nonzero_ambiguities'] for x in out),'dimensions':out}
    target=Path(args.output);target.parent.mkdir(parents=True,exist_ok=True)
    target.write_text(json.dumps(doc,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print(f'PASS TOTAL {doc["checked_count"]} exact nonzero ambiguity numerators',flush=True)

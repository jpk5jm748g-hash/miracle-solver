#!/usr/bin/env python3
"""V3: exact Fourier-Walsh certificates and finite temporal-replica variance.
All Fourier coefficients and combinatorial checks use Python integers/Fractions.
Finite-Gaussian quadrature numbers are labelled approximations.
"""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import csv, json, math, sys
import numpy as np
from numpy.polynomial.hermite import hermgauss

sys.path.insert(0,str(Path(__file__).parent))
from verify_mit import triangular_patch, adjacency, twisted_strip, path_BFS
from verify_extension_v2 import crosses_bfs, crossing_certificate
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'data'
OUT.mkdir(exist_ok=True)

def flags_rhombus(side):
    vs, edges=triangular_patch(side,side)
    n=len(vs)
    left=[i for i, v in enumerate(vs) if v[0]==0]
    right=set(i for i,v in enumerate(vs) if v[0]==side-1)
    adj=adjacency(n,edges)
    return [int(crosses_bfs(m,adj,left,right)) for m in range(1<<n)]

def walsh_integer_transform(f):
    a=f.copy()
    N=len(a);h=1
    while h<N:
        for i in range(0,N,2*h):
            for j in range(i,i+h):
                x=a[j];y=a[j+h]
                a[j]=x+y;a[j+h]=x-y
        h*=2
    return a

def independent_replica_check(flags, degree_weights, rho=Fraction(1,2)):
    """Direct all 2^(2n) replica pairs at rho=1/2 for n<=9."""
    n=(len(flags)-1).bit_length()
    assert n<=9
    success=[i for i,v in enumerate(flags) if v]
    numerator=0
    for x in success:
        for y in success:
            h=(x^y).bit_count()
            numerator+=3**(n-h)  # joint pair same =3/8; different =1/8
    joint=Fraction(numerator,8**n)
    var=joint-Fraction(1,4)
    spec=sum((Fraction(w, (1<<(2*n))) * rho**k)
             for k,w in degree_weights.items() if k)
    assert spec==var,('two-replica mismatch',n,spec,var)
    return {'direct_successful_pairs':len(success)**2,'rho':'1/2',
            'direct_joint_success':str(joint),'exact_variance':str(var)}

def analyze(side):
    flags=flags_rhombus(side)
    n=side*side; N=1<<n
    assert len(flags)==N and sum(flags)*2==N
    W=walsh_integer_transform(flags)
    assert W[0]==N//2
    # Parseval identity for 0/1-valued Boolean crossing function.
    assert sum(w*w for w in W)==N*N//2
    D=defaultdict(int)
    for mask,coeff in enumerate(W):
        D[mask.bit_count()]+=coeff*coeff
    assert sum(D.values())==N*N//2
    assert sum(v for k,v in D.items() if k)>0
    assert sum(v for k,v in D.items() if k)==N*N//4
    # Independent direct pivotal calculation and Russo's mean influence.
    piv_numer=[]
    for v in range(n):
        bit=1<<v
        direct=sum(flags[mask|bit]-flags[mask&~bit] for mask in range(N))
        assert direct>=0
        piv_numer.append(direct)
        assert W[bit]==-direct//2 and direct%2==0
    assert sum(piv_numer)==2*sum(abs(W[1<<v]) for v in range(n))
    assert D[1]==sum((p//2)**2 for p in piv_numer)
    assert D[1]==sum(W[1<<v]**2 for v in range(n))
    response=Fraction(sum(piv_numer),N)
    assert Fraction(sum(k*w for k,w in D.items()),N*N)==response/4
    d1=Fraction(D[1],N*N)
    out={'L':side,'n_sites':n,'configurations':N,
         'mean_B_exact':'1/2','mean_pivotal_exact':str(response),
         'variance_spectral_weights_numerator_by_degree':{str(k):D[k] for k in range(n+1)},
         'variance_spectral_denominator':N*N,
         'variance_at_rho_zero':'0','variance_at_rho_one':'1/4',
         'rho_linear_coefficient_exact':str(d1),
         'sigma_squared_weak_noise_coefficient_exact':str(d1/4),
         'pivotal_numerator_by_site':piv_numer,
         'all_integer_identities_verified':True}
    if side<=3:
        out['independent_direct_replica_rho_half']=independent_replica_check(flags,D)
    return out,D,N*N

def rho_gauss(sigma):
    if sigma==0: return 0.
    x,w=hermgauss(120)
    # 2 q -1 = -tanh(sigma*Z/2)
    return float(np.dot(w,np.tanh(sigma*x/np.sqrt(2))**2)/np.sqrt(np.pi))

def variance_spectral(D,denom,rho):
    return sum((w/denom)*rho**k for k,w in D.items() if k)

def twisted_pair_spectral():
    """An independently evaluated exact finite-site Gaussian-noise topology ledger."""
    cases={}
    for mobius in (False, True):
        vertices,edges=twisted_strip(4,1,mobius)
        a=vertices.index((4,-1));b=vertices.index((1,1))
        internal=[v for v in range(len(vertices)) if v not in (a,b)]
        A=adjacency(len(vertices),edges)
        flags=[]
        for mask in range(1<<len(internal)):
            open_set={a,b}|{v for k,v in enumerate(internal) if (mask>>k)&1}
            flags.append(int(path_BFS(A,a,b,open_set) is not None))
        n=len(internal);denom=(1<<n)**2
        W=walsh_integer_transform(flags)
        D=defaultdict(int)
        for mask,w in enumerate(W):D[mask.bit_count()]+=w*w
        assert sum(D.values())==len(flags)*sum(flags)
        B=Fraction(sum(flags),len(flags))
        assert Fraction(W[0]**2,denom)==B*B
        assert Fraction(sum(w for k,w in D.items() if k),denom)==B*(1-B)
        cases['mobius' if mobius else 'cylinder']={'n_internal':n,'terminals':[(4,-1),(1,1)],
          'B_at_half':str(B),'variance_at_rho_half':str(sum((Fraction(w,denom)*Fraction(1,2)**k) for k,w in D.items() if k)),
          'rho_linear_coefficient':str(Fraction(D[1],denom)),
          'rho_degree_weights':{str(k):D[k] for k in range(n+1)},
          'denominator':denom, 'all_Fourier_integer_checks_passed':True}
    b0=Fraction(cases['cylinder']['B_at_half']);b1=Fraction(cases['mobius']['B_at_half'])
    assert b1-b0==Fraction(49,1024)
    delta=Fraction(cases['mobius']['variance_at_rho_half'])-Fraction(cases['cylinder']['variance_at_rho_half'])
    return {'models':cases,'delta_B_exact':str(b1-b0),
            'delta_variance_at_rho_half_exact':str(delta)}

def main():
    rows=[]; items=[]; allD={}
    for side in (2,3,4):
        item,D,denom=analyze(side);items.append(item);allD[side]=(D,denom)
        print('L=',side, 'mean=',item['mean_B_exact'],
              'rho-linear=',item['rho_linear_coefficient_exact'],
              'pivotal=',item['mean_pivotal_exact'])
    for sigma in (0,0.5,1,2,4,8,12):
        rho=rho_gauss(sigma)
        for side in (2,3,4):
            D,den=allD[side]
            variance=variance_spectral(D,den,rho)
            assert -1e-14<variance<0.2500000000001
            assert 0.25-variance <= (1-rho)*float(Fraction(items[side-2]['mean_pivotal_exact']))/4 + 1e-12
            rows.append({'sigma':sigma,'rho':rho,'L':side,
                         'environment_variance_quadrature':variance,
                         'one_round_success_variance':0.25,
                         'static_environment_T10_variance':0.025+0.9*variance,
                         'refreshed_environment_T10_variance':0.025})
    with (OUT/'v3_gaussian_crossing_variance.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
    with (OUT/'v3_fourier_degree_weights.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['L','degree','exact_squared_coefficient_numerator','common_denominator'])
        for side in (2,3,4):
            D,den=allD[side]
            for k in sorted(D):wr.writerow([side,k,D[k],den])
    twist=twisted_pair_spectral()
    data={'independent_integer_certificates':items,'gaussian_variance_samples':rows,'Möbius_spectral':twist,
          'theorem_scope':{'self_averaging':'requires externally proved noise sensitivity for fixed sigma<infty',
          'noncommuting_limits':'follows from exact spectral polynomial and BKS',
          'static_T':'finite-size exact binomial mixture; fixed spatial G across cycles',
          'refreshed_T':'independent Gaussian G re-drawn every cycle',
          'numerical_quadrature':'not a rigorous decimal enclosure'}}
    with (OUT/'v3_certificates.json').open('w') as f:json.dump(data,f,indent=2)
    print('Möbius spectral difference at rho=1/2:',twist['delta_variance_at_rho_half_exact'])
    print('All V3 integer and finite replica tests PASS. Samples:',
          [(x['L'],round(x['environment_variance_quadrature'],9)) for x in rows if x['sigma']==1])
if __name__=='__main__':main()

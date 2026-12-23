#!/usr/bin/env python3
"""R51 independent finite verification: rational spectral checks, LP primal/dual, rational greedy."""
import json, math, random, sys
from fractions import Fraction as F
from pathlib import Path
from scipy.optimize import linprog

ROOT=Path(__file__).resolve().parent


def incidence(n,edges):
    return [[int(i in e) for e in edges] for i in range(n)]


def lp_pair(n, edges):
    m=len(edges)
    B=incidence(n,edges)
    # max t under Bp >= t, sum p=1
    c=[0.]*m+[-1.]
    aub=[[-float(B[i][j]) for j in range(m)]+[1.] for i in range(n)]
    res=linprog(c,A_ub=aub,b_ub=[0.]*n,A_eq=[[1.]*m+[0.]],b_eq=[1.],bounds=[(0,None)]*m+[(0.,1.)],method='highs')
    if not res.success: raise AssertionError(('primal', res.message))
    # min t with sum y=1 and each S has y(S)<=t
    ca=[0.]*n+[1.]
    au2=[[float(i in e) for i in range(n)]+[-1.] for e in edges]
    res2=linprog(ca,A_ub=au2,b_ub=[0.]*m,A_eq=[[1.]*n+[0.]],b_eq=[1.],bounds=[(0,None)]*n+[(0,1)],method='highs')
    if not res2.success: raise AssertionError(('dual',res2.message))
    assert abs(res.x[-1]-res2.x[-1]) <= 1e-8
    return res.x, res2.x


def exact_certificate(n,edges,p,y):
    assert len(p)==len(edges) and len(y)==n
    assert all(v>=0 for v in p) and all(v>=0 for v in y)
    assert sum(p)==sum(y)==1
    q=[sum(p[j] for j,e in enumerate(edges) if i in e) for i in range(n)]
    v=max(sum(y[i] for i in e) for e in edges)
    assert min(q)==v, (min(q),v)
    return v


def exact_spectrum(n,edges,p,t):
    eps=(1-t)/(2-t)
    seen=[]
    for x in range(1<<n):
        hx=sum(p[j] for j,e in enumerate(edges) if any((x>>i)&1 for i in e))
        energy=eps+(1-eps)*hx
        error=abs(energy-(F(0) if x==0 else F(1)))
        assert error<=eps, (x,energy,error,eps)
        seen.append(error)
    assert max(seen)==eps
    return eps


def greedy_rational(n,edges,p,t,delta):
    # Exactly the rational potential from the R51 symbolic proof.
    assert F(0)<delta<=F(1)
    assert sum(p)==1
    ellbits=(n-1).bit_length()
    M=math.ceil(F(4*(1+ellbits),1)/(delta*delta))
    beta=1+delta
    q=[sum(p[j] for j,e in enumerate(edges) if i in e) for i in range(n)]
    R=[1-qi+qi/beta for qi in q]
    c=[0]*n
    chosen=[]
    # Evaluate candidate potentials with common scaling for speed; still exact fractions.
    for step in range(M):
        rem=M-step-1
        powers=[r**rem for r in R]
        base=[(beta**(-c[i]))*powers[i] for i in range(n)]
        value_base=sum(base)
        penalty=[v*(1-F(1,1)/beta) for v in base]
        jbest=max(range(len(edges)),key=lambda j:(sum(penalty[i] for i in edges[j]),-j))
        # Minimizing Phi is identical to maximizing the exact total discount.
        chosen.append(jbest)
        for i in edges[jbest]: c[i]+=1
    assert all(F(ci,M)>t-delta for ci in c)
    eps=(1-t)/(2-t)
    worst=F(0)
    for x in range(1<<n):
        detections=sum(1 for j in chosen if any(x>>i&1 for i in edges[j]))
        energy=eps+(1-eps)*F(detections,M)
        target=F(0) if x==0 else F(1)
        worst=max(worst,abs(energy-target))
    assert worst<=eps+(1-eps)*delta
    return {'M':M,'min_coverage':str(min(F(ci,M) for ci in c)),
            'minimum_target':str(t-delta),'exact_norm_error':str(worst),
            'certified_limit':str(eps+(1-eps)*delta)}


def example(name,n,edges,p,y,delta=None):
    t=exact_certificate(n,edges,p,y)
    eps=exact_spectrum(n,edges,p,t)
    rec={'name':name,'n':n,'m':len(edges),'t':str(t),'epsilon':str(eps),
         'primal_distribution':[str(v) for v in p],
         'dual_distribution':[str(v) for v in y],
         'exact_spectral_states_checked':1<<n}
    if delta is not None:
        rec['greedy']=greedy_rational(n,edges,p,t,delta)
    return rec


def certify_random_lp(n,edges,p_approx,y_approx):
    # Reconstruct exact rational certificates from HiGHS vertex output.
    def r(z):
        if abs(z)<1e-9: return F(0)
        return F(float(z)).limit_denominator(1000000)
    p=[r(x) for x in p_approx[:-1]]
    y=[r(x) for x in y_approx[:-1]]
    if sum(p)!=1 or sum(y)!=1: return False
    try:
        t=exact_certificate(n,edges,p,y)
        exact_spectrum(n,edges,p,t)
        return True
    except AssertionError:
        return False


def run():
    cases=[]
    cases.append(example('six-cycle-pairs',6,[frozenset([i,(i+1)%6]) for i in range(6)],[F(1,6)]*6,[F(1,6)]*6,F(1,3)))
    cases.append(example('five-star',5,[frozenset([0,i]) for i in range(1,5)],[F(1,4)]*4,[F(0)]+[F(1,4)]*4,F(1,2)))
    cases.append(example('five-disjoint-three-blocks',5,[frozenset([0,1]),frozenset([2,3]),frozenset([4])],[F(1,3)]*3,[F(1,3),F(0),F(1,3),F(0),F(1,3)]))
    cases.append(example('isolated-site',5,[frozenset([0,1]),frozenset([1,2]),frozenset([2,3])],[F(1,3)]*3,[F(0),F(0),F(0),F(0),F(1)]))
    cases.append(example('four-body',4,[frozenset(range(4))],[F(1)],[F(1,4)]*4))
    cases.append(example('four-cycle-triples',4,[frozenset([(i+j)%4 for j in range(3)]) for i in range(4)],[F(1,4)]*4,[F(1,4)]*4))

    rng=random.Random(511615)
    checked=0
    for _ in range(100):
        n=rng.randint(3,8)
        m=rng.randint(1,12)
        edges=[]
        for _ in range(m):
            k=rng.randint(1,min(n,4))
            edges.append(frozenset(rng.sample(range(n),k)))
        pr,du=lp_pair(n,edges)
        assert certify_random_lp(n,edges,pr,du), (n,edges,pr,du)
        checked+=1

    # Boolean Moebius and Gaussian identity on all possible subsets for n<=6.
    mobius_checks=0
    for n in range(1,7):
        for s_mask in range(1,1<<n):
            support=[i for i in range(n) if s_mask>>i&1]
            for x in range(1<<n):
                or_value=int(any(x>>i&1 for i in support))
                z=sum((-1)**(len([i for i in support if t>>i&1])+1) for t in range(1,1<<n) if (t&s_mask)==t and (t&x)==t)
                # Sum over nonempty subsets J subset S and J subset supp(x).
                assert z==or_value,(n,support,x,z,or_value)
                # spectral Gaussian identity: exp(-ln16*x) in {1,1/16} exactly
                assert (F(16,15)*(1-(F(1,16) if or_value else F(1))))==or_value
                mobius_checks+=1

    results={'status':'PASS','examples':cases,'random_hypergraph_exact_rational_primal_dual_certificates':checked,
             'boolean_mobius_and_gaussian_bitstring_cases':mobius_checks,
             'note':'Numerics and rational enumeration corroborate; symbolic arguments prove all dimensions.'}
    target=ROOT/'R51_FINITE_CHECKS.json'
    target.write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({k:v for k,v in results.items() if k!='examples'},indent=2))
    for v in cases:
        print(v['name'], 't='+v['t'],'epsilon='+v['epsilon'],'greedy='+str(v.get('greedy',{}).get('M','-')))

if __name__=='__main__':run()

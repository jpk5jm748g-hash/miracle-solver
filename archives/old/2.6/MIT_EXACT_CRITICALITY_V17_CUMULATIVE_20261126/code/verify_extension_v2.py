#!/usr/bin/env python3
"""Exact integer Russo certificates, Gaussian two-replica finite-graph moments,
Möbius response. Run from repository root: python3 code/verify_extension_v2.py.
No finite sample is used to assert asymptotic critical exponents.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import product
from pathlib import Path
import json, csv, sys, math
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import expit
sys.path.insert(0,str(Path(__file__).parent))
from verify_mit import triangular_patch, adjacency, enumeration, twisted_strip

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'data'; OUT.mkdir(exist_ok=True)

def crosses_bfs(mask, adj, left, right):
    todo=deque(v for v in left if (mask>>v)&1)
    seen=set(todo)
    while todo:
        v=todo.popleft()
        if v in right: return True
        for w in adj[v]:
            if w not in seen and (mask>>w)&1:
                seen.add(w);todo.append(w)
    return False

def crosses_unionfind(mask, n, edges, left, right):
    parent=list(range(n))
    def find(x):
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    for x,y in edges:
        if ((mask>>x)&1) and ((mask>>y)&1):
            parent[find(x)]=find(y)
    L={find(x) for x in left if (mask>>x)&1}
    return any(find(y) in L for y in right if (mask>>y)&1)

def crossing_certificate(side):
    vs,edges=triangular_patch(side,side);n=len(vs)
    left=[i for i,v in enumerate(vs) if v[0]==0]
    right=set(i for i,v in enumerate(vs) if v[0]==side-1)
    adj=adjacency(n,edges)
    top=[i for i,v in enumerate(vs) if v[1]==side-1]
    bottom=set(i for i,v in enumerate(vs) if v[1]==0)
    flags=bytearray(1<<n)
    counts=[0]*(n+1)
    for mask in range(1<<n):
        f=crosses_bfs(mask,adj,left,right)
        flags[mask]=f
        if f:counts[mask.bit_count()]+=1
        # Independent union-find oracle for all states on small and all on 4x4.
        assert f==crosses_unionfind(mask,n,edges,left,right)
        # Exact site duality on this triangulated rhombus: horizontal open vs vertical closed.
        vertical_closed=crosses_bfs(((1<<n)-1)^mask,adj,top,bottom)
        assert f != vertical_closed, (side,mask)
    piv_by_site=[]
    for v in range(n):
        bit=1<<v
        x=sum(flags[mask|bit] - flags[mask&~bit] for mask in range(1<<n))
        piv_by_site.append(x)
        assert x>=0
    total_piv=sum(piv_by_site)
    russo_numer=2*sum((2*k-n)*ck for k,ck in enumerate(counts))
    assert russo_numer==total_piv,(russo_numer,total_piv)
    prob=Fraction(sum(counts),1<<n)
    deriv=Fraction(total_piv,1<<n)
    return {'side':side,'n':n,'states_enumerated':1<<n,'edges':len(edges),
            'counts_by_occupied_sites':counts,'B_q_half':str(prob),
            'minus_dB_dp_at_half':str(deriv),'pivotal_count_sum':total_piv,
            'russo_polynomial_numerator':russo_numer,
            'russo_pivotal_numerator':total_piv,
            'open_horizontal_XOR_closed_vertical_verified':True,
            'pivotal_by_site_integer_counts':piv_by_site}

def finite_two_replica():
    vs,edges=triangular_patch(3,3)
    a=vs.index((0,1));b=vs.index((2,1))
    counts, branches=enumeration(len(vs),edges,a,b)
    success=[path is not None for _,path in branches]
    assert sum(success)==92
    m=len(vs)-2;allones=(1<<m)-1
    coefficient=Counter()
    for x in range(1<<m):
        if not success[x]:continue
        for y in range(1<<m):
            if not success[y]:continue
            a11=(x&y).bit_count()
            b10=(x&~y&allones).bit_count()
            c01=(~x&y&allones).bit_count()
            d00=m-a11-b10-c01
            coefficient[(a11,b10+c01,d00)]+=1
    assert sum(coefficient.values())==92**2
    nodes,w=hermgauss(140)
    out=[]
    for sigma in (0.0,0.5,1.0,2.0,4.0):
        # q_v = 1 - logistic(G_v); at mu=0 symmetry ensures m=1/2.
        q=expit(-sigma*math.sqrt(2)*nodes)
        mean=float(np.dot(w,q)/math.sqrt(math.pi))
        m2=float(np.dot(w,q*q)/math.sqrt(math.pi))
        joint11=m2;joint10=mean-m2;joint00=1-2*mean+m2
        E2=sum(c*joint11**a*joint10**bc*joint00**d for (a,bc,d),c in coefficient.items())
        avg=sum(success)/(1<<m)  # symmetry mean=1/2
        variance=max(0.,E2-avg**2)
        if sigma==0:assert abs(variance)<1e-13
        else:assert variance>0
        out.append({'sigma':sigma,'E_q':mean,'E_q2':m2,
                    'E_environment_square_conditional_B':E2,
                    'Var_environment_conditional_B':variance,
                    'annealed_B':avg})
    with (OUT/'two_replica_gaussian.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(out[0]));writer.writeheader();writer.writerows(out)
    with (OUT/'two_replica_coefficients.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['n_both_open','n_mismatched','n_both_closed','integer_coefficient'])
        for (a,bc,d),c in sorted(coefficient.items()):wr.writerow([a,bc,d,c])
    return {'replica_state_pairs_examined':(1<<m)**2,
            'both_successful_state_pairs':92**2,
            'polynomial_monomials':len(coefficient),'gaussian_examples':out}

def mobius_response():
    v0,e0=twisted_strip(4,1,False)
    v1,e1=twisted_strip(4,1,True)
    a=v0.index((4,-1));b=v0.index((1,1))
    c0,_=enumeration(len(v0),e0,a,b)
    c1,_=enumeration(len(v1),e1,a,b)
    deltaP=Fraction(sum(c1)-sum(c0),2**10)
    # q=1-p. Derivative in p of difference is minus derivative in q.
    ddelta_dp=-Fraction(sum((2*k-10)*(y-x) for k,(x,y) in enumerate(zip(c0,c1))),2**9)
    assert deltaP==Fraction(49,1024)
    assert ddelta_dp==Fraction(9,32)
    return {'L':4,'H':1,'n_qubits':12,'delta_B_at_p_half':str(deltaP),
            'derivative_of_delta_B_wrt_p_at_half':str(ddelta_dp),
            'cylinder_coefficients':c0,'mobius_coefficients':c1}

def main():
    data={'crossing_Russo':[crossing_certificate(k) for k in (2,3,4)],
          'Gaussian_replica':finite_two_replica(),
          'Mobius_response':mobius_response(),
          'exponent_transfer':{'percolation_four_arm':'5/4','pivotal_response':'3/4',
              'note':'Asymptotic exponents are imported from cited percolation theorems, not finite data.'}}
    with (OUT/'extension_v2_results.json').open('w') as f:json.dump(data,f,indent=2)
    with (OUT/'russo_finite.csv').open('w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['side','n','exact_B_at_half','exact_minus_dBdp_at_half','states'])
        for x in data['crossing_Russo']:
            wr.writerow([x['side'],x['n'],x['B_q_half'],x['minus_dB_dp_at_half'],x['states_enumerated']])
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()

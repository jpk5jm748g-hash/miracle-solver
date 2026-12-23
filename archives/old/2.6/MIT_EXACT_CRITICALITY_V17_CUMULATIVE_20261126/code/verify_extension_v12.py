#!/usr/bin/env python3
"""V12: exact rhombus crossing coefficients and correlated Gaussian reductions.
All finite-graph identities use Python integers. Integrals/plots use explicitly
uncertified double-precision Gaussian quadrature; theorems use analytic arguments.
Run at package root: python3 code/verify_extension_v12.py
"""
from __future__ import annotations
import sys, csv, json, math
from pathlib import Path
from collections import deque
from math import comb
import numpy as np
from numpy.polynomial.hermite import hermgauss
from scipy.special import expit, ndtr
from scipy.integrate import quad
sys.path.insert(0,str(Path(__file__).parent))
from verify_mit import triangular_patch, adjacency
from verify_extension_v2 import crosses_bfs, crosses_unionfind

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'data'; OUT.mkdir(exist_ok=True)


def exact_counts(L):
    sites,edges=triangular_patch(L,L)
    n=len(sites)
    adj=adjacency(n,edges)
    left=[i for i,(x,y) in enumerate(sites) if x==0]
    right={i for i,(x,y) in enumerate(sites) if x==L-1}
    bottom=[i for i,(x,y) in enumerate(sites) if y==0]
    top={i for i,(x,y) in enumerate(sites) if y==L-1}
    counts=[0]*(n+1)
    for mask in range(1<<n):
        flag=crosses_bfs(mask,adj,left,right)
        independent=crosses_unionfind(mask,n,edges,left,right)
        dual=crosses_bfs(((1<<n)-1)^mask,adj,bottom,top)
        assert flag==independent
        assert flag != dual, (L,mask)
        if flag: counts[mask.bit_count()]+=1
    for k in range(n+1):
        assert counts[k]+counts[n-k]==comb(n,k), (L,k)
    assert sum(counts)==1<<(n-1)
    return counts


def B_of_q(counts,q):
    n=len(counts)-1
    return sum(c*q**k*(1-q)**(n-k) for k,c in enumerate(counts))


def Bprime(counts,q):
    # Monotone percolation derivative, expressed in Bernstein basis.
    n=len(counts)-1
    return n*sum((counts[k+1]/comb(n,k+1)-counts[k]/comb(n,k))
             *comb(n-1,k)*q**k*(1-q)**(n-1-k) for k in range(n))


def gaussian_nodes(order):
    x,w=hermgauss(order)
    return np.sqrt(2)*x,w/math.sqrt(math.pi)

X,WX=gaussian_nodes(100)
H,WH=gaussian_nodes(120)

def qb(t,b):
    return float(np.dot(WX,expit(-t-b*X)))

def qbprime(t,b):
    y=expit(-t-b*X)
    return float(-np.dot(WX,y*(1-y)))

def conditional_curve(counts,mu,sigma,rho):
    a=sigma*math.sqrt(rho); b=sigma*math.sqrt(1-rho)
    vals=np.array([B_of_q(counts,qb(mu+a*h,b)) for h in H])
    mean=float(np.dot(WH,vals))
    common_variance=float(np.dot(WH,(vals-mean)**2))
    # Independent derivative formulas: derivative by dominated differentiation,
    # and Gaussian integration by parts (available only when a>0).
    analytic=float(np.dot(WH, [Bprime(counts,qb(mu+a*h,b))*qbprime(mu+a*h,b) for h in H]))
    score=float(np.dot(WH*H,vals)/a) if a>0 else None
    if a>0:
        assert abs(analytic-score) < 2e-9,(mu,sigma,rho,analytic,score)
        assert -1/(a*math.sqrt(2*math.pi))-2e-9 <= analytic <= 2e-9
    return mean,common_variance,analytic,score


def r_error(counts,mu,sigma,rho):
    a=sigma*math.sqrt(rho); b=sigma*math.sqrt(1-rho)
    if a<=0: return None
    hc=-mu/a
    def err(h):
        g=B_of_q(counts,qb(mu+a*h,b))
        return math.exp(-h*h/2)/math.sqrt(2*math.pi)*((1-g) if h<hc else g)
    left=quad(err, -12, hc,epsabs=1e-11,epsrel=1e-11)[0] if hc>-12 else 0
    right=quad(err,hc,12,epsabs=1e-11,epsrel=1e-11)[0] if hc<12 else 0
    return float(left+right)


def main():
    exact=[]
    curves=[]
    rows=[]
    for L in (2,3,4):
        counts=exact_counts(L)
        exact.append({'L':L,'n':L*L,'states':1<<(L*L),
                      'success_integer_counts_by_occupied_sites':counts,
                      'self_duality_coefficientwise_verified':True,
                      'bfs_vs_union_find_all_masks':True,
                      'horizontal_open_XOR_vertical_closed':True})
        for rho in (.0025,.0625,1.0):
            mu=0.0; sigma=1.0
            avg,var,der,score=conditional_curve(counts,mu,sigma,rho)
            R=r_error(counts,mu,sigma,rho)
            assert abs(avg-0.5)<2e-12
            assert 0<=var<=.25+1e-12
            assert 0<=R<=.5+1e-12
            rows.append({'L':L,'sigma':sigma,'rho':rho,'mu':mu,'annealed_mean_approx':avg,
                         'common_mode_variance_lower_bound_approx':var,
                         'd_annealed_d_mu_approx':der,'d_by_gaussian_score_approx':score,
                         'binary_disagreement_R_approx':R,
                         'rigorous_lipschitz_ceiling':1/(sigma*math.sqrt(2*math.pi*rho))})
    counts4=exact[-1]['success_integer_counts_by_occupied_sites']
    for rho in (.0025,.0625,1.0):
        for mu in np.linspace(-2.5,2.5,51):
            m,v,d,s=conditional_curve(counts4,float(mu),1.0,rho)
            curves.append({'L':4,'sigma':1,'rho':rho,'mu':float(mu),
                           'finite_mean_approx':m,'infinite_volume_exact':float(ndtr(-mu/math.sqrt(rho)))})
    with (OUT/'v12_exact_counts.json').open('w') as f:json.dump(exact,f,indent=2)
    with (OUT/'v12_common_mode_certificate.json').open('w') as f:json.dump({'method':
        'Integer masks exact, Gaussian integral columns numerical approximations; thermodynamic results are analytic.',
        'integer_total_masks':sum(x['states'] for x in exact),'finite_parameter_checks':rows},f,indent=2)
    for name,data in [('v12_annealed_rounding.csv',curves),('v12_spatial_variance.csv',rows)]:
        with (OUT/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(data[0])); w.writeheader(); w.writerows(data)
    print('V12 exact masks:',sum(x['states'] for x in exact))
    print('Coefficientwise duality and independent BFS/union-find oracles: PASS')
    print('Derivative formula vs Gaussian integration by parts:',len(rows)+len(curves),'PASS')
    for r in rows:print(f"L={r['L']} rho={r['rho']:.4f} common-var>={r['common_mode_variance_lower_bound_approx']:.9f} R={r['binary_disagreement_R_approx']:.9f}")

if __name__=='__main__':main()

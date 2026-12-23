#!/usr/bin/env python3
"""Independent full-Hamiltonian weak-hopping expansion and T3 holonomy check.

The finite-dimensional exponential coefficient calculation uses a block
upper-bidiagonal matrix, independent of Gaussian HS and determinant QMC.
It computes logZ Taylor coefficients and their exact connected-edge
inclusion-exclusion decomposition for small graphs.

Reference: exact mathematical validity is proved in the companion paper;
this code is a small-volume numerical cross-check, NOT a proof of KP.
"""
from __future__ import annotations
from itertools import combinations
from pathlib import Path
import json, math
import numpy as np
from scipy.linalg import expm
from independent_verify import hop_matrix

BASE = Path(__file__).resolve().parent.parent
OUT = BASE / 'results'
OUT.mkdir(exist_ok=True)


def ring_edges(n, flux, mobius=False, amp=1.0):
    # Up-spin directed forward bond x -> x+1 (in i,j matrix convention).
    # Down-spin links are the complex conjugates.
    if n < 3:
        raise ValueError('n>=3')
    e = []
    for j in range(n):
        phase = np.exp(1j * flux) * (-1 if mobius else 1) if j == n-1 else 1.0
        e.append((j, (j+1) % n, amp * phase))
    return e


def fock_h0_v(n, edges, U, mu):
    dim = 1 << (2*n)
    H0 = np.zeros((dim, dim), dtype=complex)
    V = np.zeros((dim, dim), dtype=complex)
    for s in range(dim):
        en = 0.
        for x in range(n):
            up = (s >> x) & 1
            dn = (s >> (n+x)) & 1
            en += -U[x]*(up-.5)*(dn-.5) - mu[x]*(up+dn)
        H0[s,s] = en
    for x,y,phase in edges:
        for sigma, ph in ((0,phase),(1,phase.conjugate())):
            p, q = x + sigma*n, y + sigma*n
            V += -ph * hop_matrix(p,q,2*n) - ph.conjugate() * hop_matrix(q,p,2*n)
    assert np.max(np.abs(V-V.conj().T)) < 5e-13
    return H0,V


def taylor_logz(H0, V, beta, degree=4):
    """c[k]=[z^k]log(Tr exp[-beta(H0+z V)]) via block matrix exp."""
    dim = len(H0)
    nblock = degree+1
    big = np.zeros((dim*nblock,dim*nblock), dtype=complex)
    A0=-beta*H0
    A1=-beta*V
    for j in range(nblock):
        sl = slice(j*dim,(j+1)*dim)
        big[sl,sl]=A0
        if j < degree:
            big[sl,slice((j+1)*dim,(j+2)*dim)]=A1
    exp_big=expm(big)
    zcoeff=np.array([np.trace(exp_big[:dim,j*dim:(j+1)*dim]) for j in range(nblock)])
    assert abs(zcoeff[0].imag)<1e-9
    p=zcoeff/zcoeff[0]
    b=np.zeros(nblock,complex)
    for n in range(1,nblock):
        b[n]=p[n]-sum(k*b[k]*p[n-k] for k in range(1,n))/n
    return float(np.log(zcoeff[0].real)), b


def connected(eids, edges):
    if not eids:return False
    adj={}
    for j in eids:
        a,b,_=edges[j]
        adj.setdefault(a,set()).add(b)
        adj.setdefault(b,set()).add(a)
    seen=set()
    stack=[next(iter(adj))]
    while stack:
        v=stack.pop()
        if v in seen:continue
        seen.add(v)
        stack.extend(adj[v]-seen)
    return len(seen)==len(adj)


def local_coeff(edge_ids, edges, U, mu, beta, degree):
    """Coefficient contributions from edge support EXACTLY edge_ids."""
    vs=sorted({v for k in edge_ids for v in edges[k][:2]})
    relabel={v:j for j,v in enumerate(vs)}
    local_u=np.array([U[v] for v in vs])
    local_mu=np.array([mu[v] for v in vs])
    # include/exclude every prescribed edge; isolated sites are harmless.
    out=np.zeros(degree+1,complex)
    for mask in range(1<<len(edge_ids)):
        e=[]
        for jj,k in enumerate(edge_ids):
            if mask>>jj &1:
                x,y,z=edges[k]
                e.append((relabel[x],relabel[y],z))
        h0,v=fock_h0_v(len(vs),e,local_u,local_mu)
        _,b=taylor_logz(h0,v,beta,degree)
        out+=(-1)**(len(edge_ids)-mask.bit_count())*b
    return out


def cluster_coefficients(edges,U,mu,beta,degree):
    out=np.zeros(degree+1,complex)
    pieces={}
    for k in range(1,min(degree,len(edges))+1):
        for subset in combinations(range(len(edges)),k):
            if not connected(subset,edges):continue
            c=local_coeff(subset,edges,U,mu,beta,degree)
            pieces[str(subset)] = [float(x.real) for x in c]
            out+=c
    return out,pieces


def demo():
    beta=0.65
    U=np.array([1.6,1.2,1.8])
    mu=np.array([0.15,-0.07,0.22])
    degree=4
    ea=ring_edges(3,flux=0.37,mobius=True)
    eb=ring_edges(3,flux=-0.22,mobius=False)
    dataset={}
    for name,edges in [('mobius_flux',ea),('untwisted_flux',eb)]:
        h0,v=fock_h0_v(3,edges,U,mu)
        logz0, coeff=taylor_logz(h0,v,beta,degree)
        cl,pieces=cluster_coefficients(edges,U,mu,beta,degree)
        assert np.max(np.abs(cl-coeff)) < 2e-10, (cl, coeff)
        t=.002
        exact_eig=np.linalg.eigvalsh(h0+t*v)
        logz_exact=float(np.log(np.exp(-beta*exact_eig).sum()))
        logz_trunc=float(logz0+sum(coeff[k].real*t**k for k in range(1,degree+1)))
        delta=abs(logz_exact-logz_trunc)
        assert delta < 1e-9
        dataset[name]={'beta':beta,'U':list(U),'mu':list(mu),'ring_size':3,
            'holonomy_q':-1 if name=='mobius_flux' else 1,
            'flux':0.37 if name=='mobius_flux' else -0.22,
            'logZ_t0':logz0,
            'logZ_coefficients':list(map(lambda x:float(x.real),coeff)),
            'max_imag_coeff':float(np.max(np.abs(coeff.imag))),
            'connected_edge_inclusion_exclusion':pieces,
            'max_full_vs_cluster_coeff_diff':float(np.max(np.abs(cl-coeff))),
            'test_hopping_t':t,'logZ_exact_t':logz_exact,
            'logZ_taylor_order4_t':logz_trunc,
            'abs_truncation_error':delta}
    a=np.array(dataset['mobius_flux']['logZ_coefficients'])
    b=np.array(dataset['untwisted_flux']['logZ_coefficients'])
    diff=np.abs(a-b)
    assert np.max(diff[:3]) < 2e-10, diff
    assert diff[3] > 1e-6, diff
    Delta=6
    D=2*(Delta-1)
    jstar=1/(2*(Delta*math.exp(3)+(1+4*D)*math.exp(2)))
    betaJ_ring=beta*(2*.002)
    Delta_ring=2
    C_ring=8*Delta_ring-7
    thresh_ring=1/(2*(Delta_ring*math.exp(3)+C_ring*math.exp(2)))
    rho_ring=2*betaJ_ring*(Delta_ring*math.exp(2)+C_ring*math.exp(1))
    assert betaJ_ring<=thresh_ring and rho_ring < 1/math.e
    result={'method':'independent CAR Fock-space block exponential, not HS QMC',
        'test':'connected 3-site ring, two flux and Z2-holonomy sectors',
        'inputs':dataset,
        'topology_threshold':{'minimum_winding_length':3,
            'absolute_logZ_coefficient_difference':diff.tolist(),
            'first_distinct_degree':int(np.where(diff>1e-6)[0][0])},
        'KP_condition_ring_test':{'betaJ':betaJ_ring,'certified_betaJ_max':thresh_ring,
            'rho':rho_ring,'topological_logZ_difference_bound':6*rho_ring**3},
        'KP_condition_3d':{'degree_bound':Delta,'line_graph_degree':D,
            'certified_betaJ_max':jstar, 'J_upper_bound_for_spinpaired_hopping':'2*t_max',
            'certified_beta_t_max':jstar/2,
            'rho_formula':'2*betaJ*(Delta*exp(2)+(8*Delta-7)*exp(1))'}}
    (OUT/'weak_hopping_clusters.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    print(json.dumps(result,indent=2))
    print('FULL-HAMILTONIAN EXPANSION + CONNECTED SUPPORT + HOLONOMY CHECKS PASSED')

if __name__=='__main__':
    demo()

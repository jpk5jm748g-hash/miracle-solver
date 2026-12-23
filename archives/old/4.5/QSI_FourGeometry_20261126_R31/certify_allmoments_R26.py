"""QSI-26 independently reproducible bounded-degree/local-support and moment audit.
Scientific claim: analytic proof in Main/Supplement; finite checks detect implementation mistakes.
Only the exact infinite-temperature two-sided spectral measure is used.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from qsi_core import Diamond
ROOT=Path(__file__).resolve().parent


def spin_bonds(d):
    # Every two diamond edges incident at a tetrahedron form one pyrochlore bond.
    b=set()
    from itertools import combinations
    for tet in d.tetra:
        b.update(tuple(sorted(e)) for e in combinations(tet,2))
    assert len(b)==12*d.L**3
    return sorted(b)


def make_adjacency(ns,bonds):
    adj=[set() for _ in range(ns)]
    for i,j in bonds:
        adj[i].add(j);adj[j].add(i)
    return adj


def bfs(adj,start,r):
    found=set(start); layer=set(start)
    for _ in range(r):
        nxt=set()
        for x in layer: nxt.update(adj[x])
        layer=nxt-found;found.update(layer)
        if not layer:break
    return found


def support_overlap_count(adj,bonds,b):
    # Radius-r support overlap iff two seed bonds are within graph distance <=2r.
    i,j=b
    return [sum(i2 in verts or j2 in verts for i2,j2 in bonds)
            for r in range(5) for verts in [bfs(adj,{i,j},2*r)]]


def xxz_matrices(n,bonds,jzz,jplus):
    dim=1<<n; H=np.zeros((dim,dim),dtype=np.complex128)
    for state in range(dim):
        for (i,j),c in zip(bonds,jplus):
            si=(state>>i)&1;sj=(state>>j)&1
            H[state,state]+=jzz*((si-.5)*(sj-.5))
            if si==1 and sj==0:
                new=state ^ (1<<i) ^ (1<<j)
                H[new,state]+=-c
                H[state,new]+=-np.conjugate(c)
    return H


def moment_direct(H,f,nmax):
    N=len(f); dim=len(H)
    A=np.diag([sum(f[i]*(((s>>i)&1)-.5) for i in range(N)) for s in range(dim)]).astype(complex)
    vals,U=np.linalg.eigh(H)
    Ab=U.conj().T@A@U
    gaps=vals[:,None]-vals[None,:]
    weights=(np.abs(Ab)**2)/(dim*N)
    return [float(np.sum(weights * gaps**(2*n))) for n in range(1,nmax+1)]


def moment_commutator(H,f,nmax):
    N=len(f); dim=len(H)
    A=np.diag([sum(f[i]*(((s>>i)&1)-.5) for i in range(N)) for s in range(dim)]).astype(complex)
    ms=[]
    for n in range(1,nmax+1):
        A=H@A-A@H
        ms.append(float(np.vdot(A,A).real/(N*dim)))
    return ms


def main():
    result={'schema':'QSI_R26_v1','geometry_checks':[], 'matrix_checks':[],
           'estimate':'mu(2n) <= 144*(4*n-3)^3 * Jstar^2 * D^2 * (12K)^(2n-2) * (n!)^2'}
    for L in (2,3,4,5):
        d=Diamond(L);bonds=spin_bonds(d);adj=make_adjacency(4*L**3,bonds)
        assert len(bonds)==3*len(adj)
        assert all(len(a)==6 for a in adj)
        for idx in (0,len(bonds)//3,len(bonds)//2):
            for n,overlap in enumerate(support_overlap_count(adj,bonds,bonds[idx]),start=1):
                bound=48*(4*n-3)**3
                assert overlap<=bound,(L,n,overlap,bound)
                result['geometry_checks'].append({'L':L,'n':n,'overlap':overlap,'bound':bound})
    rng=np.random.default_rng(26112026)
    d=Diamond(3)
    bonds_all=spin_bonds(d)
    adj=make_adjacency(4*d.L**3,bonds_all)
    for trial in range(12):
        nsites=4+trial%3
        start=trial%len(adj)
        selected=[start]
        while len(selected)<nsites:
            neighbors=sorted(set().union(*(adj[k] for k in selected))-set(selected))
            selected.append(neighbors[(trial+len(selected))%len(neighbors)])
        map_index={site:i for i,site in enumerate(selected)}
        edges=[(map_index[i],map_index[j]) for i,j in bonds_all if i in map_index and j in map_index]
        m=len(edges)
        assert m>0
        jzz=float(rng.uniform(-1.1,1.1))
        jplus=rng.normal(size=m)*.35+1j*rng.normal(size=m)*.35
        f=rng.normal(size=nsites)+1j*rng.normal(size=nsites)
        H=xxz_matrices(nsites,edges,jzz,jplus)
        assert np.max(np.abs(H-H.conj().T))<1e-12
        spectral=moment_direct(H,f,4)
        commutator=moment_commutator(H,f,4)
        max_err=max(abs(s-c) for s,c in zip(spectral,commutator))
        assert max_err<1e-8,(trial,max_err)
        Jstar=float(np.max(np.abs(jplus)))
        K=abs(jzz)/4+Jstar
        D=max(abs(f[i]-f[j]) for i,j in edges)
        bounds=[144*(4*n-3)**3*Jstar**2*D**2*(12*K)**(2*n-2)*math.factorial(n)**2 for n in range(1,5)]
        assert all(s <= b*(1+1e-10) for s,b in zip(spectral,bounds))
        mu2_exact=sum(abs(jplus[k])**2 * abs(f[i]-f[j])**2 for k,(i,j) in enumerate(edges))/(2*nsites)
        assert abs(mu2_exact-spectral[0])<1e-10,(trial,mu2_exact,spectral[0])
        result['matrix_checks'].append({'trial':trial,'N':nsites,'bonds':m,'mu2':spectral[0],
                                        'mu4':spectral[1],'mu6':spectral[2], 'mu8':spectral[3],
                                        'mu2_exact':mu2_exact,'max_commutator_residual':max_err,
                                        'all_bound_tests':'PASS'})
    out=ROOT/'data'/'allmoments_R26_certificate.json'
    out.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print('PASS: ',len(result['geometry_checks']),'overlap tests,',len(result['matrix_checks']),'independent spin-spectrum tests')
    print('Maximum spectral/commutator absolute residual:',max(v['max_commutator_residual'] for v in result['matrix_checks']))
    print('Saved',out)
if __name__=='__main__':main()

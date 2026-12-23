"""QSI-27: direct microscopic, finite-temperature local spectral certificate.
Tests finite exact matrices and two independent moment calculations; the all-volume
statement comes from the finite-support commutator proof, not sampling.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from qsi_core import Diamond

ROOT=Path(__file__).resolve().parent

def spin_bonds(d):
    from itertools import combinations
    return sorted(set(tuple(sorted(e)) for tet in d.tetra for e in combinations(tet,2)))

def matrices(n, bonds, jb, u, fields):
    dim=1<<n
    H=np.zeros((dim,dim),complex)
    for s in range(dim):
        z=np.array([((s>>k)&1)-0.5 for k in range(n)])
        H[s,s] += np.dot(fields,z)
        for (i,j),J in zip(bonds,jb):
            H[s,s] += u*z[i]*z[j]
            if z[i]>0 and z[j]<0:
                t=s^(1<<i)^(1<<j)
                H[t,s]+=-J
                H[s,t]+=-np.conjugate(J)
    return H

def thermal_state(H,beta):
    vals,U=np.linalg.eigh(H)
    if math.isinf(beta):
        mask=np.isclose(vals,vals[0],rtol=0,atol=1e-9)
        p=mask.astype(float)/np.sum(mask)
    else:
        p=np.exp(-beta*(vals-vals[0]))
        p/=p.sum()
    return vals,U,p

def moment_methods(H, site, beta, nmax=4):
    vals,U,p=thermal_state(H,beta)
    N=int(round(np.log2(len(H))))
    Sz=np.diag([((s>>site)&1)-0.5 for s in range(len(H))]).astype(complex)
    A=U.conj().T@Sz@U
    gap=vals[:,None]-vals[None,:]
    weights=np.abs(A)**2 * p[None,:]
    spectral=np.array([np.sum(weights*gap**(2*n)).real for n in range(1,nmax+1)])
    rho=(U*p)@U.conj().T
    comm=Sz.copy()
    moments=[]
    for n in range(1,nmax+1):
        comm=H@comm-comm@H
        moments.append(np.trace(rho @ (comm.conj().T@comm)).real)
    mu0=float(np.sum(weights))
    return spectral,np.array(moments),mu0,vals,p,A,gap,weights

def main():
    rng=np.random.default_rng(20261122)
    d=Diamond(3)
    all_bonds=spin_bonds(d)
    adj=[set() for _ in range(4*d.L**3)]
    for i,j in all_bonds:
        adj[i].add(j);adj[j].add(i)
    checks=[]
    max_resid=0.
    for trial in range(12):
        n=4+trial%3
        start=(trial*7)%len(adj)
        chosen=[start]
        while len(chosen)<n:
            possible=sorted(set().union(*(adj[k] for k in chosen))-set(chosen))
            chosen.append(possible[(trial+len(chosen))%len(possible)])
        index={v:k for k,v in enumerate(chosen)}
        bonds=[(index[i],index[j]) for i,j in all_bonds if i in index and j in index]
        J=rng.normal(size=len(bonds))*.22+1j*rng.normal(size=len(bonds))*.22
        u=float(rng.uniform(-0.8,1.3))
        fields=rng.normal(size=n)*.2
        H=matrices(n,bonds,J,u,fields)
        assert np.linalg.norm(H-H.conj().T)<1e-12
        Jstar=float(np.max(np.abs(J)))
        hstar=float(np.max(np.abs(fields)))
        K=abs(u)/4+Jstar
        B=12*K+hstar
        for beta in (0.,.5,2.,10.,math.inf):
            s,c,mu0,vals,p,A,gaps,w=moment_methods(H,trial%n,beta)
            resid=float(np.max(np.abs(s-c)))
            max_resid=max(max_resid,resid)
            assert resid<1e-7,(trial,beta,resid)
            assert abs(mu0-.25)<1e-11,(trial,beta,mu0)
            bounds=[36*Jstar*Jstar*B**(2*k-2)*math.factorial(k)**2 for k in range(1,5)]
            assert all(x<=y*(1+1e-10) for x,y in zip(s,bounds)),(trial,beta,s,bounds)
            # Gibbs detailed balance: pairwise spectral weights are related by exp(-beta gap).
            if beta<math.inf:
                for a in range(len(vals)):
                    for b in range(len(vals)):
                        if abs(A[a,b])>1e-10:
                            assert np.isclose(p[a]/p[b],np.exp(-beta*(vals[a]-vals[b])),rtol=1e-9,atol=1e-10)
            for threshold in (2*B, 4*B, 6*B):
                m=math.floor(threshold/(2*B))
                tail=float(w[np.abs(gaps)>=threshold-1e-10].sum())
                env=36*Jstar**2/B**2*4**(-m)
                assert tail<=env+1e-10,(trial,beta,threshold,tail,env)
            checks.append({'trial':trial,'spins':n,'edges':len(bonds),
                           'beta':('ground' if math.isinf(beta) else beta),
                           'mu0':mu0,'moments_2_4_6_8':s.tolist(),
                           'commutator_residual':resid,'Jstar':Jstar,
                           'field_max':hstar,'B':B,'bounds':bounds})
    out={'schema':'QSI_R27_v1','date':'2026-11-22_KST',
         'claim':'local thermal all-even-moment and tail, volume-uniform for bounded bond and field amplitudes',
         'cases':len(checks),'max_moment_residual':max_resid,
         'checks':checks,'test':'PASS'}
    path=ROOT/'data'/'thermal_local_R27_certificate.json'
    path.write_text(json.dumps(out,indent=2),encoding='utf-8')
    print('PASS',len(checks),'finite-Gibbs and ground-state matrix cases. Max residual',max_resid)
    print('Saved',path)
if __name__=='__main__':main()

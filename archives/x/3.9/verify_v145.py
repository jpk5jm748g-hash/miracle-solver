#!/usr/bin/env python3
"""V145 deterministic verification: physical cubic/T3 vs reflected quotient.

Verifies explicit 4 square detours for *every bond* at N=3,...,15;
recomputes the full finite-matrix Gaussian susceptibility and the new
network/Schur estimates for multiple pinning parameters. These checks
corroborate but never replace the all-N analytic proof in V145_ADDITION.tex.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy.linalg import solve

check_count = 0
cases = []

def check(condition,description):
    global check_count
    check_count+=1
    if not bool(condition):
        raise AssertionError(f'Check {check_count} failed: {description}')

def vertex(N,twist,c):
    i,j,k = c
    parity = (i//N)%2
    return ((i%N)*N + ((-j if twist and parity else j)%N))*N +(k%N)

def plus(*vs):
    return tuple(map(sum,zip(*vs)))

def graph(N,twist):
    V=N**3
    adj=[set() for _ in range(V)]
    E=[]
    successor=np.empty(V,dtype=int)
    for coords in product(range(N),repeat=3):
        u=vertex(N,twist,coords)
        for axis in range(3):
            ea=tuple(int(k==axis) for k in range(3))
            v=vertex(N,twist,plus(coords,ea))
            E.append((u,v))
            adj[u].add(v);adj[v].add(u)
            if axis==0:successor[u]=v
    check(len(E)==3*V,'exact 3V physical bonds')
    for x in range(V):check(len(adj[x])==6,'six physically distinct neighbours')
    return E,adj,successor

# The square detours are constructed from the infinite cover, not searched heuristically.
for N in range(3,16):
    for twist in (False,True):
        E,adj,succ=graph(N,twist)
        for coords in product(range(N),repeat=3):
            for axis in range(3):
                ea=tuple(int(k==axis) for k in range(3))
                u=vertex(N,twist,coords)
                v=vertex(N,twist,plus(coords,ea))
                internals=[]
                edgepaths=[]
                for perp in range(3):
                    if perp==axis:continue
                    for sg in (-1,1):
                        eb=tuple(sg*int(k==perp) for k in range(3))
                        p=(u,vertex(N,twist,plus(coords,eb)),
                           vertex(N,twist,plus(coords,ea,eb)),v)
                        internals.extend(p[1:3]);edgepaths.append(p)
                        for a,b in zip(p[:-1],p[1:]):
                            check(b in adj[a],f'real physical 3-step detour N={N} twist={twist}')
                check(len(set(internals))==8 and all(k not in (u,v) for k in internals),
                      f'four internally disjoint detours N={N} twist={twist}')
        cases.append(dict(N=N,twisted=twist,bonds=len(E),detours_per_bond=4))

# Independent exact harmonic matrix compliance and Wick susceptibility checks.
physical_cases=[]
for N in (3,4,5,6):
    for twisted in (False,True):
        E,adj,succ=graph(N,twisted)
        V=N**3
        D=np.zeros((len(E),V),dtype=float)
        for e,(x,y) in enumerate(E):D[e,x]=-1;D[e,y]=1
        S=np.zeros((V,V),dtype=float)
        S[np.arange(V),succ]=1
        A=S-S.T;R=S-np.eye(V);B=np.eye(V)+S.T
        L=D.T@D
        check(np.linalg.norm(L@S-S@L,ord=np.inf)<1e-10,'K commutes with true successor')
        for ratio in (0.001,0.02,0.2,0.6,1.,1.5,3.,12.,100.):
            T=1.;Omega=1.;nu2=ratio;nu=np.sqrt(nu2)
            K=nu2*np.eye(V)+L
            C=solve(K,T*np.eye(V),assume_a='pos',check_finite=False)
            vE=np.einsum('ij,ij->i',D@C,D)
            vL=np.einsum('ij,ij->i',R@C,R)
            Gamma9=nu2+2*Omega**2+4*nu2*Omega**2/(nu2+Omega**2)
            low=2*T/(nu2+7*Omega**2)
            upper=min(3*T/(7*Omega**2),2*T/Gamma9)
            delta=2*low-upper
            check(delta>0,'unconditional all-ratio positive two-site/square/star margin')
            check(np.min(vL)>=low-2e-8,'two-site Schur compliance lower for longitudinal edges')
            check(np.min(vE)>=low-2e-8,'two-site Schur compliance lower for all physical edges')
            check(np.max(vE)<=upper+2e-8,'four square detours plus 9-star upper for all edges')
            H=B.T@A@C@R.T
            check(np.min(np.linalg.eigvalsh((H+H.T)/2))>-5e-9,'positive-semidefinite H')
            Z=np.trace(A@C@A.T)
            check(Z>=2*V*T/(nu2+12*Omega**2)-2e-8,'Z >= 2VT/Kmax')
            term1=2*np.dot(vL,np.diag(H))
            Eproj=D@C@A.T
            term2=(Omega**2/T)*np.dot(vE,np.einsum('ij,ij->i',Eproj,Eproj))
            exact=3*T*Omega**2/(4*V)*(term1-term2)
            lowerM=3*T*T*Omega**2/(2*(nu2+12*Omega**2))*delta
            check(exact>0 and exact>=lowerM-2e-8,'exact Wick Mprime >= universal positive lower')
            physical_cases.append(dict(N=N,graph='reflected' if twisted else 'T3',
                                       nu2_over_Omega2=ratio,
                                       v_phys_min=float(np.min(vE)),
                                       v_phys_max=float(np.max(vE)),
                                       v_long_min=float(np.min(vL)),
                                       upper_cert=float(upper),lower_cert=float(low),
                                       delta_cert=float(delta),Mprime=float(exact),
                                       Mprime_lower=float(lowerM)))

report=dict(version='V145', checks_passed=check_count,
            graph_sizes_exhaustively_checked=list(range(3,16)),
            square_detour_counts=cases,
            exact_harmonic_cases=physical_cases,
            physical_matrix_checks=len(physical_cases),
            general_analytic_verdict='All N>=3, both physical graphs, any T,nu,Omega>0: Mprime(0+)>0',
            proven_N_independent_lower='3*T^2*Omega^2/(2*(nu^2+12*Omega^2)) * [4*T/(nu^2+7*Omega^2) - min(3*T/(7*Omega^2),2*T/Gamma9)]',
            open=['g>0 bulk Drude mass zero','finite strictly positive DC conductivity','nonlinear N^2 three-dimensional Fourier hydrodynamics'],
            disclaimer='Static g=0+ derivative; finite-N g interval not proven uniform; source analytic proof is decisive.')
Path(__file__).with_name('V145_VERIFICATION.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print(f'V145 PASS: {check_count:,} checks; {len(cases)} full-graph path inventories; '
      f'{len(physical_cases)} exact finite-matrix Gaussian/Wick cases.')
for d in physical_cases:
    if d['N']==3 and d['graph']=='reflected' and d['nu2_over_Omega2']==1.:
        print('Reflected N=3, T=Omega=nu=1:',d)

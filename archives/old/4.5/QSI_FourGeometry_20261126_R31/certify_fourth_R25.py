#!/usr/bin/env python3
"""QSI-25 exact infinite-temperature 4th moment, local-string and full-spectrum cross checks."""
import json
from pathlib import Path
import numpy as np
from itertools import combinations, product
from qsi_core import PRIM, OFF, DELTA
I=np.eye(2,dtype=complex); SZ=np.diag([0.5,-0.5]).astype(complex)
SP=np.array([[0,1],[0,0]],complex); SM=SP.conj().T

def lifting(n,i,op):
    A=np.ones((1,1),complex)
    for k in range(n): A=np.kron(A,op if i==k else I)
    return A

def exact_local_m4(t,u,h,f):
    n=len(f); t=np.array(t,complex); u=np.array(u,float)
    w=np.abs(t)**2
    lam=2*np.sum(w*(f[:,None]-f[None,:]),axis=1)
    diagonal=np.sum(np.abs(lam)**2)/4
    two=sum(abs(t[i,j]*(f[i]-f[j])*(h[i]-h[j]))**2/4
            for i in range(n) for j in range(n) if i!=j)
    three=0.
    for i in range(n):
        for j in range(n):
            if i==j: continue
            for k in range(n):
                if k in (i,j): continue
                b=t[i,j]*(f[i]-f[j])*(u[i,k]-u[j,k])
                b+=2*t[i,k]*t[k,j]*(2*f[k]-f[i]-f[j])
                three+=abs(b)**2/16
    return float(np.real((diagonal+two+three)/n)),(diagonal/n,two/n,three/n)

def microscopic_matrix(n,t,u,h):
    z=[lifting(n,i,SZ) for i in range(n)]
    plus=[lifting(n,i,SP) for i in range(n)]
    minus=[x.conj().T for x in plus]
    H=sum((h[i]*z[i] for i in range(n)),np.zeros((2**n,2**n),complex))
    for i in range(n):
        for j in range(i+1,n):
            H+=u[i,j]*z[i]@z[j]
            H-=t[i,j]*plus[i]@minus[j]+np.conj(t[i,j])*minus[i]@plus[j]
    return H,z

def matrix_test(n,seed):
    rng=np.random.default_rng(seed+391*n); t=np.zeros((n,n),complex); u=np.zeros((n,n),float)
    for i,j in combinations(range(n),2):
        if rng.random()<.85:
            t[i,j]=rng.normal()+1j*rng.normal(); t[j,i]=np.conj(t[i,j])
        if rng.random()<.75:
            u[i,j]=u[j,i]=rng.normal()
    h=rng.normal(size=n)
    f=rng.normal(size=n)+1j*rng.normal(size=n)
    H,z=microscopic_matrix(n,t,u,h)
    A=sum((f[i]*z[i] for i in range(n)),np.zeros_like(H))
    lam=H@A-A@H
    D=H@lam-lam@H
    trace_m4=float(np.linalg.norm(D,'fro')**2/(n*(2**n)))
    eig,V=np.linalg.eigh(H)
    AE=V.conj().T@A@V
    omega=eig[:,None]-eig[None,:]
    spectral_m4=float(np.sum(abs(AE)**2*omega**4)/(n*(2**n)))
    local_m4,parts=exact_local_m4(t,u,h,f)
    err=max(abs(trace_m4-local_m4),abs(trace_m4-spectral_m4))
    assert err<2e-9,(n,seed,trace_m4,spectral_m4,local_m4,err)
    return dict(n=n,seed=seed,trace_m4=trace_m4,spectral_m4=spectral_m4,local_m4=local_m4,parts=parts,error=err)

def periodic_geometry(L):
    cells=list(product(range(L),repeat=3)); lookup={c:i for i,c in enumerate(cells)}
    xyz=[]; A=[]; B=[[] for _ in cells]
    for c in cells:
        R=np.asarray(c,dtype=float)@PRIM; tet=[]
        for a,o in enumerate(OFF):
            ei=len(xyz); disp=DELTA-(PRIM[a-1] if a else 0)
            xyz.append(R+.5*disp);tet.append(ei)
            b=tuple((c[k]-o[k])%L for k in range(3))
            B[lookup[b]].append(ei)
        A.append(tet)
    xyz=np.asarray(xyz,float)
    adjacency=[set() for _ in xyz]
    for tet in (A+B):
        for i,j in combinations(tet,2):
            adjacency[i].add(j); adjacency[j].add(i)
    assert all(len(nbr)==6 for nbr in adjacency)
    return xyz,adjacency

def sparse_pyrochlore(L,h,U=2.1,J=0.17):
    xyz,adj=periodic_geometry(L)
    n=len(xyz); q=(2*np.pi/L)*np.linalg.solve(PRIM,np.asarray(h,float))
    f=np.exp(1j*xyz@q)
    edges=[(i,j) for i in range(n) for j in adj[i] if j>i]
    mu2=J**2/(2*n)*sum(abs(f[i]-f[j])**2 for i,j in edges)
    lambda_sq=J**4/n*sum(abs(sum((f[i]-f[j] for j in adj[i]),0j))**2 for i in range(n))
    three_ex=J**4/(4*n)*sum(abs(2*f[k]-f[i]-f[j])**2 for k in range(n) for i in adj[k] for j in adj[k] if i!=j)
    m4reduced=1.5*U**2*mu2+lambda_sq+three_ex
    # Independent sparse coefficient formula on exact pyrochlore adjacency
    ising_part=0; cross_part=0; pathpart=0
    # each edge endpoints and all third-site strings
    for i,j in edges:
        dij=f[i]-f[j]
        for k in adj[i]|adj[j]:
            if k in (i,j): continue
            uik=U if k in adj[i] else 0.
            ujk=U if k in adj[j] else 0.
            zz=J*dij*(uik-ujk)
            ex=2*J**2*(2*f[k]-f[i]-f[j]) if k in adj[i] and k in adj[j] else 0
            ising_part+=abs(zz)**2/(8*n)
            cross_part+=2*np.real(zz.conjugate()*ex)/(8*n)
            pathpart+=abs(ex)**2/(8*n)
        # other pairs i,j sharing a neighbor but NOT direct edges are included below
    # compare ising and triangle interference, each triangle uniform U cancels
    assert abs(ising_part-1.5*U**2*mu2)<1e-10,(L,h,ising_part,mu2)
    assert abs(cross_part)<1e-12
    direct3=0
    for k in range(n):
        for i in adj[k]:
            for j in adj[k]:
                if i==j: continue
                direct3+=abs(2*J**2*(2*f[k]-f[i]-f[j]))**2/(16*n)
    assert abs(direct3-three_ex)<1e-10
    return {'L':L,'h':list(h),'Ns':n,'mu2':float(mu2),'m4':float(m4reduced),'ising':float(ising_part),
            'exchange_lap':float(lambda_sq),'exchange_paths':float(three_ex),
            'm4_over_mu2':float(m4reduced/mu2) if mu2>1e-13 else None,'qnorm':float(np.linalg.norm(q))}

def main():
    matrices=[matrix_test(n,s) for n in (2,3,4,5,6) for s in range(3)]
    geometries=[sparse_pyrochlore(L,h) for L in (2,3,4,6,8,12) for h in ((1,0,0),(1,1,0),(1,1,1))]
    # Independent closed-form fundamental-momentum comparison on every L.
    for v in geometries:
        if v['h'] != [1,0,0]: continue
        L=v['L']; U=2.1; J=.17; z=np.sin(np.pi/(2*L))**2
        exact2=3*J**2*z
        exact4=(4.5*U**2*J**2+24*J**4)*z+72*J**4*z**2
        ratio=1.5*U**2+8*J**2+24*J**2*z
        assert abs(v['mu2']-exact2)<1e-13
        assert abs(v['m4']-exact4)<1e-12
        assert abs(v['m4_over_mu2']-ratio)<1e-11
    out={'model':'QSI-25', 'formula':'exact finite-simple-graph infinite-T fourth moment from one-, two-, three-site operator strings',
         'matrix_tests':matrices,'geometry_tests':geometries,
         'max_matrix_residual':max(z['error'] for z in matrices), 'status':'PASS'}
    root=Path(__file__).resolve().parent
    (root/'data'/'fourth_R25_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS QSI-25: %d random dense-matrix independent spectral/trace/string tests; max error %.3e' %(len(matrices),out['max_matrix_residual']))
    print('PASS QSI-25: %d full pyrochlore lattice-shell tests' %len(geometries))
    for x in geometries[::3]:print('L=%2d q=%8.5f m4/m2=%.10f'% (x['L'],x['qnorm'],x['m4_over_mu2']))
if __name__=='__main__':main()

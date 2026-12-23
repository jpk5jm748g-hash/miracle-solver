#!/usr/bin/env python3
"""3D P1 tetrahedral finite element elasticity on an embedded solid torus.
Both + periodic and - antiperiodic sector assembled, implementing two-channel
Möbius seam after parity decomposition. Isotropic 3D vector Hooke law.
This is an independent continuum discretization, NOT an exact FEM of the
engineered SSH spring network. Standard consistent P1 mass matrix.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

def _disk_triangles(M=8, radial_rings=2):
    def ind(k,a): return 0 if k==0 else 1+(k-1)*M+a%M
    triangles=[]
    for a in range(M):
        triangles.append(tuple(sorted((0,ind(1,a),ind(1,(a+1)%M)))))
    for k in range(1,radial_rings):
        for a in range(M):
            b=(a+1)%M
            triangles.append(tuple(sorted((ind(k,a),ind(k+1,a),ind(k+1,b)))))
            triangles.append(tuple(sorted((ind(k,a),ind(k+1,b),ind(k,b)))))
    return triangles

def _coords(N,M,radial_rings,major_radius,tube_radius):
    S=1+radial_rings*M
    arr=np.zeros((N,S,3))
    for j in range(N):
        phi=2*np.pi*j/N
        for k in range(radial_rings+1):
            ntheta=1 if k==0 else M
            for a in range(ntheta):
                idx=0 if k==0 else 1+(k-1)*M+a
                theta=2*np.pi*a/M
                r=tube_radius*k/radial_rings
                arr[j,idx]=[(major_radius+r*np.cos(theta))*np.cos(phi),
                             (major_radius+r*np.cos(theta))*np.sin(phi),
                             r*np.sin(theta)]
    return arr

def _element(X,young_lame,mu,rho,foundation):
    A=np.column_stack((np.ones(4),X))
    det=np.linalg.det(A)
    V=abs(det)/6
    if V<1e-11: raise ValueError('Degenerate tetrahedron, volume='+str(V))
    grad=np.linalg.inv(A)[1:,:]
    B=np.zeros((6,12))
    for i in range(4):
        x,y,z=grad[:,i]
        B[0,3*i] = x
        B[1,3*i+1] = y
        B[2,3*i+2] = z
        B[3,3*i+1] = z; B[3,3*i+2]=y
        B[4,3*i] = z; B[4,3*i+2]=x
        B[5,3*i] = y; B[5,3*i+1]=x
    C=np.zeros((6,6))
    C[:3,:3]=young_lame
    for i in range(3): C[i,i]+=2*mu
    for i in (3,4,5): C[i,i]=mu
    Me=np.kron((np.eye(4)+np.ones((4,4)))*rho*V/20., np.eye(3))
    Ke=V*(B.T@C@B)+(foundation/rho)*Me
    return Ke,Me,V

def assemble(N=8,M=8,radial_rings=2,sign=1,major_radius=3.,tube_radius=0.7,
             lame=2.,mu=1.,rho=1.,foundation=0.2):
    assert sign in (-1,1) and major_radius>tube_radius>0
    coords=_coords(N,M,radial_rings,major_radius,tube_radius)
    tris=_disk_triangles(M,radial_rings)
    S=coords.shape[1];ndof=3*N*S
    kr=[];kc=[];kv=[];mr=[];mc=[];mv=[]
    volume=0.;minvol=float('inf'); tetra_count=0
    for j in range(N):
        jn=(j+1)%N
        for tri in tris:
            a,b,c=tri
            # Prism split with shared-face-consistent diagonals (global index ordering)
            tetlist=[[(j,a),(j,b),(j,c),(jn,c)],
                     [(j,a),(j,b),(jn,b),(jn,c)],
                     [(j,a),(jn,a),(jn,b),(jn,c)]]
            for tetra in tetlist:
                X=np.array([coords[js,ii] for js,ii in tetra]);
                Ke,Me,V=_element(X,lame,mu,rho,foundation)
                volume+=V;minvol=min(minvol,V);tetra_count+=1
                # only the j=N-1 to j=0 seam is twisted
                sn=np.array([sign if (j==N-1 and js==0) else 1 for js,ii in tetra])
                ss=np.repeat(sn,3)
                gids=np.concatenate([np.arange(3*(js*S+ii),3*(js*S+ii)+3) for js,ii in tetra])
                Kr=Ke*ss[:,None]*ss[None,:]; Mr=Me*ss[:,None]*ss[None,:]
                kk,cc=np.meshgrid(gids,gids,indexing='ij')
                kr.extend(kk.ravel());kc.extend(cc.ravel());kv.extend(Kr.ravel())
                mr.extend(kk.ravel());mc.extend(cc.ravel());mv.extend(Mr.ravel())
    K=coo_matrix((kv,(kr,kc)),shape=(ndof,ndof)).tocsr()
    mass=coo_matrix((mv,(mr,mc)),shape=(ndof,ndof)).tocsr()
    info={'ndof':ndof,'N_tetra':tetra_count,'total_mesh_volume':volume,'min_tetra_volume':minvol,'sign':sign}
    return K,mass,info

def solve(N=8,M=8,radial_rings=2,k=12,**kwargs):
    result={'mesh':{'N':N,'M':M,'radial_rings':radial_rings}}
    for sign in [1,-1]:
        K,Mmass,info=assemble(N,M,radial_rings,sign,**kwargs)
        eigenvalues,eigenvectors=eigsh(K,k=k,M=Mmass,sigma=0.,which='LM',tol=2e-10,return_eigenvectors=True)
        ii=np.argsort(eigenvalues); eigenvalues=eigenvalues[ii]; eigenvectors=eigenvectors[:,ii]
        assert eigenvalues.min()>0.0
        residual=[]
        for eig,vec in zip(eigenvalues,eigenvectors.T):
            Kv=K@vec;Mv=Mmass@vec
            residual.append(float(np.linalg.norm(Kv-eig*Mv)/(np.linalg.norm(Kv)+abs(eig)*np.linalg.norm(Mv))))
        result['even' if sign==1 else 'odd']={'omega_sq':eigenvalues.tolist(),'max_normalized_ritz_residual':max(residual),**info}
    result['lowest_odd_minus_even_omega_sq']=result['odd']['omega_sq'][0]-result['even']['omega_sq'][0]
    return result
if __name__=='__main__':
    import json
    print(json.dumps(solve(),indent=2))

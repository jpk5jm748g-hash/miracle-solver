#!/usr/bin/env python3
"""Five-particle H3+ nonrelativistic internal Coulomb Ritz calculation.
J=1, para nuclear spin, electron singlet. Symmetric Gaussian envelope times
x_z s_y-y_z s_x, exact S3/S2 projection; floating point, no tight lower bound.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.linalg as la
from itertools import permutations,combinations,product
from pathlib import Path
import json
D=Path(__file__).resolve().parents[1]/'data'; M=1836.15267343
# orthonormal mass-unscaled nuclear Jacobi coefficients; electronic coords p,q relative nuclear CM
C=np.array([[-1/np.sqrt(2),-1/np.sqrt(6),0,0],[1/np.sqrt(2),-1/np.sqrt(6),0,0],[0,2/np.sqrt(6),0,0],[0,0,1/np.sqrt(2),1/np.sqrt(2)],[0,0,1/np.sqrt(2),-1/np.sqrt(2)]])
charges=np.array([1,1,1,-1,-1]);diff=[];qs=[]
for i,j in combinations(range(5),2):diff.append(C[i]-C[j]);qs.append(charges[i]*charges[j])
diff=np.array(diff);qs=np.array(qs);mu=np.array([1/M,1/M,1+2/(3*M),1.]);group=[]
for p in permutations(range(3)):
    for s in (1,-1):
        T=np.eye(4);T[:2,:2]=C[:3,:2].T@C[list(p),:2];T[3,3]=s;group.append(T)
group=np.array(group);assert max(np.linalg.norm(T.T@T-np.eye(4)) for T in group)<1e-14

def raw(A,B):
    Z=A+B;det=np.linalg.det(Z);V=.5*np.linalg.inv(Z);W=V[...,0,0]+V[...,1,1];base=det**(-1.5) # common pi^6 cancels
    AV=A@V;BV=B@V;AVB=AV@B
    K=2*np.sum(mu*(3*np.diagonal(AVB,axis1=-2,axis2=-1)*W[...,None]+2*np.sum(AV[...,:,:2]*BV[...,:,:2],axis=-1)),axis=-1)
    var=np.einsum('li,...ij,lj->...l',diff,V,diff);cv=np.einsum('...ij,lj->...il',V[...,:2,:],diff);U=np.sum(qs*np.sqrt(2/np.pi/var)*(W[...,None]-np.sum(cv*cv,axis=-2)/(3*var)),axis=-1)
    return base*W,base*(K+U),base*K

def proj(A,B):
    S=H=K=0.
    for T in group:
        a,b,c=raw(A,T.T@B@T);S+=a/12;H+=b/12;K+=c/12
    return S,H,K

def pool(n=900):
    rng=np.random.default_rng(8021);out=[]
    for k in range(n):
        a=np.exp(rng.uniform(np.log(.03),np.log(4.)));b,c=np.exp(rng.uniform(np.log(.04),np.log(4.),2));r=np.exp(rng.uniform(np.log(.01),np.log(2.)))
        i,j=rng.integers(0,3,2);u=C[3]-C[i];v=C[4]-C[j];w=C[3]-C[4];A=np.diag([a,a,0.,0.])+b*np.outer(u,u)+c*np.outer(v,v)+r*np.outer(w,w)
        if k%3==0:
            # general SPD correlations and different nuclear radial widths
            d=C[0]-C[1];A+=np.exp(rng.uniform(-4,1))*np.outer(d,d)
        out.append(A)
    # uncorrelated basis included
    for a,b,c in product([.1,.3,.6,1.2],[.2,.5,1.],[.2,.5,1.]):out.append(np.diag([a,a,b,c]))
    return np.asarray(out)

def main():
    a,b,c=.8,.5,.7;A=np.diag([a,a,b,c]);s,h,k=raw(A,A);expected=4*a/M+1.5*(b+c)+b/M;assert abs(k/s-expected)<1e-13
    P=pool();s,h,k=proj(P,P);assert np.all(s>0) and np.all(k>0);norm=np.sqrt(s);diag=h/s;chosen=[];n=len(P);nmax=112;Q=np.zeros((n,nmax));HH=np.zeros_like(Q);G=np.zeros((nmax,nmax));idx=int(np.argmin(diag));rows=[]
    for k in range(nmax):
        old=Q[idx,:k].copy();hv=HH[idx,:k].copy();rem=1-old@old
        if rem<1e-8:raise ValueError('rank')
        ov,hvnew,_=proj(P,P[idx]);ov/=norm*norm[idx];hvnew/=norm*norm[idx];Q[:,k]=(ov-Q[:,:k]@old)/np.sqrt(rem);HH[:,k]=(hvnew-HH[:,:k]@old)/np.sqrt(rem)
        G[:k,k]=G[k,:k]=(hv-G[:k,:k]@old)/np.sqrt(rem);G[k,k]=(diag[idx]-2*old@hv+old@G[:k,:k]@old)/rem;chosen.append(idx)
        E,U=la.eigh(G[:k+1,:k+1],subset_by_index=[0,0]);v=U[:,0];r=HH[:,:k+1]@v-E[0]*(Q[:,:k+1]@v);remall=1-np.sum(Q[:,:k+1]**2,axis=1);score=r*r/np.maximum(.1,diag-E[0])/np.maximum(remall,1e-12)**.25;score[remall<1e-8]=-np.inf;score[chosen]=-np.inf;idx=int(np.argmax(score))
        if k+1 in [1,8,16,32,64,96,112]:
            pp=P[chosen];ss,hh,kk=proj(pp[:,None],pp[None,:]);nrm=np.sqrt(np.diag(ss));ss/=nrm[:,None]*nrm;hh/=nrm[:,None]*nrm;kk/=nrm[:,None]*nrm;ss=(ss+ss.T)/2;hh=(hh+hh.T)/2;kk=(kk+kk.T)/2
            e,u=la.eigh(hh,ss,subset_by_index=[0,0]);coef=u[:,0];row=dict(n=k+1,E_Eh=float(e[0]),kinetic_Eh=float(coef@kk@coef),overlap_min=float(la.eigvalsh(ss)[0]),greedy_discrepancy=float(abs(e[0]-E[0])));rows.append(row);print(row,flush=True)
    np.savez_compressed(D/'v7_h3_nonbo_basis.npz',A=P[chosen],coeff=coef/nrm);(D/'v7_h3_nonbo.json').write_text(json.dumps(dict(rows=rows,scope='Full internal five-particle Coulomb variational trial with J=1, I=1/2, no external field; float only; not a lower or spectral gap certificate.'),indent=2))
if __name__=='__main__':main()

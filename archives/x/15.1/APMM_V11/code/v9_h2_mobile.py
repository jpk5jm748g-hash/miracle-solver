#!/usr/bin/env python3
"""Four-body H2 trial in the para, electron singlet, J=0 sector. Float design then outward interval certificate."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, scipy.linalg as la, json
from pathlib import Path
from itertools import combinations,product
from mpmath import iv
D=Path(__file__).resolve().parents[1]/'data';M=1836.15267343
# x=(p2-p1)/sqrt(2); y=(e1+e2-2 nuclear CM)/sqrt(2); z=(e1-e2)/sqrt(2)
C=np.array([[-1,0,0],[1,0,0],[0,1,1],[0,1,-1]])/np.sqrt(2)
charges=[1,1,-1,-1];pairs=list(combinations(range(4),2));ls=np.array([C[i]-C[j] for i,j in pairs]);qs=np.array([charges[i]*charges[j] for i,j in pairs]);w=np.array([1/M,1+1/M,1]);group=np.array([np.diag([s,1,t]) for s,t in product([-1,1],repeat=2)])
def raw(A,B):
 Z=A+B;V=.5*np.linalg.inv(Z);S=np.linalg.det(Z)**(-1.5);K=6*np.sum(w*np.diagonal(A@V@B,axis1=-2,axis2=-1),axis=-1);var=np.einsum('li,...ij,lj->...l',ls,V,ls);U=np.sum(qs*np.sqrt(2/(np.pi*var)),axis=-1);return S,S*(K+U)
def proj(A,B):
 S=H=0
 for G in group:
  s,h=raw(A,G@B@G);S+=s/4;H+=h/4
 return S,H
rng=np.random.default_rng(901);P=[]
for k in range(700):
 a,b,c,d=np.exp(rng.uniform([-3,-3,-3,-5],[2,2,2,0]));i,j=rng.integers(0,2,2);u=C[2]-C[i];v=C[3]-C[j];z=C[2]-C[3];A=np.diag([a,0.,0.])+b*np.outer(u,u)+c*np.outer(v,v)+d*np.outer(z,z);P.append(A)
P=np.array(P);s,h=proj(P,P);norm=np.sqrt(s);diag=h/s;nmax=20;Q=np.zeros((len(P),nmax));HH=Q.copy();G=np.zeros((nmax,nmax));chosen=[];idx=int(np.argmin(diag));rows=[]
for k in range(nmax):
 old=Q[idx,:k].copy();hv=HH[idx,:k].copy();rem=1-old@old;assert rem>1e-8
 ov,hvnew=proj(P,P[idx]);ov/=norm*norm[idx];hvnew/=norm*norm[idx];Q[:,k]=(ov-Q[:,:k]@old)/np.sqrt(rem);HH[:,k]=(hvnew-HH[:,:k]@old)/np.sqrt(rem);G[:k,k]=G[k,:k]=(hv-G[:k,:k]@old)/np.sqrt(rem);G[k,k]=(diag[idx]-2*old@hv+old@G[:k,:k]@old)/rem;chosen.append(idx)
 E,U=la.eigh(G[:k+1,:k+1],subset_by_index=[0,0]);v=U[:,0];res=HH[:,:k+1]@v-E[0]*(Q[:,:k+1]@v);ra=1-np.sum(Q[:,:k+1]**2,axis=1);score=res*res/np.maximum(.1,diag-E[0])/np.maximum(ra,1e-12)**.25;score[ra<1e-8]=-np.inf;score[chosen]=-np.inf;idx=int(np.argmax(score));rows.append(float(E[0]))
print('Ritz',rows,flush=True)
p=P[chosen];s,h=proj(p[:,None],p[None,:]);z=np.sqrt(np.diag(s));e,U=la.eigh((h+h.T)/2/z[:,None]/z,(s+s.T)/2/z[:,None]/z,subset_by_index=[0,0]);coef=U[:,0]/z
iv.dps=40;I=iv.mpf;matrices=[[[format(float(x),'.17g') for x in row] for row in A] for A in p];cs=[format(x,'.17g') for x in coef];A=[iv.matrix([[I(v) for v in row] for row in a]) for a in matrices];C0=iv.matrix([[-1,0,0],[1,0,0],[0,1,1],[0,1,-1]])/iv.sqrt(2);ls0=[[C0[i,k]-C0[j,k] for k in range(3)] for i,j in pairs];M0=I('1836.15267343');w0=[1/M0,1+1/M0,I(1)];GG=[iv.matrix(g.astype(int).tolist()) for g in group]
def invdet(M):
 a=[[M[i,j] for j in range(3)]+[I(int(i==j)) for j in range(3)] for i in range(3)];det=I(1)
 for k in range(3):
  piv=a[k][k];assert piv.a>0;det*=piv;a[k]=[v/piv for v in a[k]]
  for j in range(3):
   if j!=k:
    c=a[j][k];a[j]=[v-c*w for v,w in zip(a[j],a[k])]
 return iv.matrix([v[3:] for v in a]),det
for a in A:invdet(a)
B=[[g*a*g for g in GG] for a in A]
def integ(a,b):
 V,det=invdet(a+b);V/=2;S=1/(det*iv.sqrt(det));K=6*sum(w0[i]*(a*V*b)[i,i] for i in range(3));U=I(0)
 for l,q in zip(ls0,qs):
  var=sum(l[i]*V[i,j]*l[j] for i in range(3) for j in range(3));assert var.a>0;U+=int(q)*iv.sqrt(2/(iv.pi*var))
 return S,S*(K+U)
N=I(0);H=I(0)
for i,a in enumerate(A):
 for j in range(i+1):
  s=h=I(0)
  for b in B[j]:x,y=integ(a,b);s+=x/4;h+=y/4
  w=I(cs[i])*I(cs[j])*(1 if i==j else 2);N+=w*s;H+=w*h
assert N.a>0;E=H/N;assert E.b<I('-1.04');print('interval',E,flush=True)
(D/'v9_h2_mobile.json').write_text(json.dumps(dict(M='1836.15267343',n=nmax,ritz=rows,matrices=matrices,coeff=cs,rayleigh=str(E),norm=str(N),scope='All mobile H2 internal nonrelativistic para J=0 singlet Rayleigh interval'),indent=2))

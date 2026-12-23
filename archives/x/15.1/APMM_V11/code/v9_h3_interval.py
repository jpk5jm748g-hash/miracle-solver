#!/usr/bin/env python3
"""Outward interval Rayleigh quotient for a 40-function Pauli-compatible five-body trial.
The exact decimal matrices and coefficients are saved. This certifies an upper bound only."""
from v7_h3_nonbo import *
from mpmath import iv
iv.dps=40;I=iv.mpf
n=40;p=np.load(D/'v7_h3_nonbo_basis.npz')['A'][:n];ss,hh,_=proj(p[:,None],p[None,:]);z=np.sqrt(np.diag(ss));e,u=la.eigh((hh+hh.T)/2/z[:,None]/z,(ss+ss.T)/2/z[:,None]/z,subset_by_index=[0,0]);co=[format(v,'.17g') for v in u[:,0]/z];P=[[[format((A[i,j]+A[j,i])/2,'.17g') for j in range(4)] for i in range(4)] for A in p];
C0=[[ -1/iv.sqrt(2),-1/iv.sqrt(6),I(0),I(0)],[1/iv.sqrt(2),-1/iv.sqrt(6),I(0),I(0)],[I(0),2/iv.sqrt(6),I(0),I(0)],[I(0),I(0),1/iv.sqrt(2),1/iv.sqrt(2)],[I(0),I(0),1/iv.sqrt(2),-1/iv.sqrt(2)]]
ls=[[C0[i][k]-C0[j][k] for k in range(4)] for i,j in combinations(range(5),2)];qs0=[int(v) for v in qs];mass=I('1836.15267343');mu0=[1/mass,1/mass,1+2/(3*mass),I(1)]
T=[]
for perm in permutations(range(3)):
    for s in (1,-1):
        t=iv.eye(4);t[3,3]=s
        for i in range(2):
            for j in range(2):t[i,j]=sum(C0[k][i]*C0[perm[k]][j] for k in range(3))
        T.append(t)
A=[iv.matrix([[I(v) for v in row] for row in a]) for a in P]
# positive definiteness by outward interval LDL pivots (Sylvester criterion)
def invdet(M):
    a=[[M[i,j] for j in range(4)]+[I(int(i==j)) for j in range(4)] for i in range(4)];det=I(1)
    for k in range(4):
        piv=a[k][k];assert piv.a>0;det*=piv;a[k]=[v/piv for v in a[k]]
        for j in range(4):
            if j==k:continue
            c=a[j][k];a[j]=[v-c*w for v,w in zip(a[j],a[k])]
    return iv.matrix([v[4:] for v in a]),det
for a in A:invdet(a)
B=[[t.T*a*t for t in T] for a in A]
def integ(a,b):
    V,det=invdet(a+b);V=V/2;W=V[0,0]+V[1,1];base=1/(det*iv.sqrt(det));av=a*V;bv=b*V;avb=av*b
    K=2*sum(mu0[i]*(3*avb[i,i]*W+2*sum(av[i,j]*bv[i,j] for j in range(2))) for i in range(4));U=I(0)
    for l,q in zip(ls,qs0):
        y=[sum(V[i,j]*l[j] for j in range(4)) for i in range(4)];var=sum(l[i]*y[i] for i in range(4));assert var.a>0
        U+=q*iv.sqrt(2/(iv.pi*var))*(W-(y[0]**2+y[1]**2)/(3*var))
    return base*W,base*(K+U)
num=I(0);den=I(0)
for i in range(n):
    for j in range(i+1):
        s=I(0);h=I(0)
        for b in B[j]:x,y=integ(A[i],b);s+=x/12;h+=y/12
        w=I(co[i])*I(co[j])*(1 if i==j else 2);num+=w*h;den+=w*s
    if i%4==3:print('interval row',i+1,flush=True)
assert den.a>0;energy=num/den;assert energy.b<I('-1.207')
out=dict(n=n,matrices_exact_decimal=P,coeff_exact_decimal=co,rayleigh_interval=str(energy),certified_upper=str(energy.b),norm_without_pi6=str(den),floating_Eh=float(e[0]),scope='outward interval upper only, fixed mass 1836.15267343; exact Pauli-admissible J=1 trial; no dissociation threshold certificate')
(D/'v9_h3_interval.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k not in ['matrices_exact_decimal','coeff_exact_decimal']},indent=2),flush=True)

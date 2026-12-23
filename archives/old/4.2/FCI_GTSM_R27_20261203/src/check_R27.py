#!/usr/bin/env python3
"""Exact finite arithmetic checks for R27. General results are analytic.
Artificial reservoir enumeration is NOT a microscopic simulation.
No external solver is used. Gaussian-integer complex arithmetic below is
exact in binary64: entries are only small integers and fourth roots of unity.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import ceil
from random import Random
import json, platform
root=Path(__file__).resolve().parents[1]
old=json.loads((root/'results/R25_exact.json').read_text())
assert old['status']=='PASS' and old['exact_ground_multiplicity']==4
g=F(old['strict_gap4_lower']); ell=F(old['strict_local_noncode_lower'])
assert g==F(342360431,10**9) and ell>F(1386,10000)
h=F(1,20);w=h/2;d=w*w/(g-2*w)
width=2*F(1386,10000)*h-d
assert width>F(117,10000) and g-2*w==F(292360431,10**9)
# Verify the deterministic patch arithmetic for varied sigma and mesh sizes.
checks=0
for sigma in [F(1,10000),F(1,1000),F(1,20),F(1),F(10),F(100)]:
    C=ceil(12*(16+4*sigma));n0=2*(C+1)+1;R0=C+3+580*n0
    for k in [1,2,3,7,16,100,1000,10000]:
        h=F(1,k);n=2*(C+1)*k+1;B=17*n;T=36*n;R=C+T+32*B/h+1
        assert n<=n0*k and R+2<=R0*k*k
        assert R-C-T-32*B/h==1
        assert F(16*B)/(h/2)==32*B/h
        assert F(-(C+1))+h/4<-C and C+1>C
        assert h+h/4+2*(h/2)==9*h/4
        # At M>=216n, reservoir denominators meet their analytic bounds.
        M=216*n;N=M//3
        assert M%3==0 and 18*n<=F(M,12) and N-n>=F(M,4)
        assert (F(11*M,6)-N)/(2*M)>=F(3,4)
        assert (N-n-F(M,12))/(2*M)>=F(1,12)
        checks+=1
# Grand canonical commutator estimate, using sqrt(17)>=4.
grand=0
for mu in [F(-100),F(-1,3),F(0),F(1,3),F(100)]:
    for h in [F(1),F(1,10),F(1,100),F(1,10**6)]:
        R=abs(mu)+36+32*17/h+1
        b=h/32
        assert R+2<=(abs(mu)+583)/h
        assert h+32*(2*b+b*b)<5*h
        grand+=1
# Small adversarial, potentially nonconvex reservoirs, exact enumeration.
rng=Random(2703);nmodels=0;nalloc=0;negative=0
for C,k in [(0,1),(0,2),(1,1),(1,2),(2,1),(3,1)]:
    h=F(1,k);js=list(range(-(C+1)*k,(C+1)*k+1));n=len(js);N=n+3
    for rep in range(5):
        a=[j*h+F(rng.randrange(5),16)*h for j in js]
        ext=[F(0)]
        for i in range(N+1):
            step=F(rng.randrange(-4*C,4*C+1),4) if rep<4 else F((-1)**i*C)
            assert abs(step)<=C;ext.append(ext[-1]+step)
        e={};ms=[]
        for charge in (N-1,N,N+1):
            costs=[]
            for bits in product((0,1),repeat=n):
                m=sum(bits);v=ext[charge-m]+sum((x*b for x,b in zip(a,bits)),F(0))
                costs.append((v,bits));nalloc+=1
            val=min(v for v,_ in costs);e[charge]=val
            if charge==N:
                for v,bits in costs:
                    if v==val:
                        m=sum(bits);ms.append(m)
                        assert 0<m<n
                        assert bits==(1,)*m+(0,)*(n-m)
                        assert e[N-1]<=val-a[m-1]
        for m in ms:
            assert e[N+1]<=e[N]+a[m]
        curv=e[N+1]+e[N-1]-2*e[N]
        assert curv<=5*h/4
        negative+=int(curv<0);nmodels+=1
# Exact one-particle magnetic translation and C4 identities. The full-N
# statement follows from functorial exterior powers, not from this test.
Tx=((1,1j),(1j,-1));Ty=((1,1),(-1,-1)) # 2 times hopping
cov=0;orbits=0
for L in (3,5,7,9,11,15,21):
    M=L*L
    for sign in (1,-1):
        H={}
        def orb(x,y,a):return 2*(y*L+x)+a
        def put(i,j,z):H[i,j]=H.get((i,j),0)+z
        for y,x,a in product(range(L),range(L),range(2)):
            j=orb(x,y,a);put(j,j,2*(-1 if a==0 else 1))
            for dx,dy,t in ((1,0,Tx),(0,1,Ty)):
                xx=x+dx;yy=y+dy;z=sign if xx>=L or yy>=L else 1
                for b in range(2):
                    i=orb(xx%L,yy%L,b);val=z*t[b][a];put(i,j,val);put(j,i,val.conjugate())
        H={k:v for k,v in H.items() if v}
        def action(kind):
            p=[];f=[]
            for y,x,a in product(range(L),range(L),range(2)):
                if kind=='x':xx=(x+1)%L;yy=y;z=sign if x==L-1 else 1
                elif kind=='y':xx=x;yy=(y+1)%L;z=sign if y==L-1 else 1
                else:xx=(-y)%L;yy=x;z=(1j)**a*(sign if y else 1)
                p.append(orb(xx,yy,a));f.append(z)
            return tuple(p),tuple(f)
        def comp(A,B):
            p,f=A;q,s=B;return tuple(p[i] for i in q),tuple(s[j]*f[q[j]] for j in range(len(q)))
        def inv(A):
            p,f=A;ip=[0]*len(p);sf=[0]*len(p)
            for i,j in enumerate(p):ip[j]=i;sf[j]=f[i].conjugate()
            return tuple(ip),tuple(sf)
        idn=(tuple(range(2*M)),(1,)*(2*M))
        X,Y,R=[action(k) for k in ('x','y','r')]
        for Z in (X,Y,R):
            p,f=Z;assert {(p[i],p[j]):v*f[i]*f[j].conjugate() for (i,j),v in H.items()}==H
            cov+=1
        assert comp(X,Y)==comp(Y,X)
        assert comp(R,X)==comp(Y,R) and comp(R,Y)==comp(inv(X),R)
        for Z in (X,Y):
            ZL=idn
            for _ in range(L):ZL=comp(Z,ZL)
            assert ZL==(idn[0],(sign,)*(2*M))
        cov+=5
    for x,y in product(range(L),repeat=2):
        s={(x,y),((-y)%L,x),((-x)%L,(-y)%L),(y,(-x)%L)}
        assert len(s)==(1 if (x,y)==(0,0) else 4);orbits+=1
out={'status':'PASS','scope':'exact arithmetic and one-body CAR covariance checks; analytic proofs in Main/Supplement; no new large eigensolve','python':platform.python_version(),'canonical_patch_parameter_cases':checks,'grand_canonical_cases':grand,'artificial_reservoir_models':nmodels,'artificial_occupation_configurations':nalloc,'negative_artificial_curvature_examples':negative,'one_body_symmetry_checks':cov,'momentum_label_checks':orbits,'local_field':{'h':str(F(1,20)),'width_lower_exact':str(width),'width_lower_decimal':float(width),'gap_lower':str(g-F(1,20))}}
(root/'results/R27_exact.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))

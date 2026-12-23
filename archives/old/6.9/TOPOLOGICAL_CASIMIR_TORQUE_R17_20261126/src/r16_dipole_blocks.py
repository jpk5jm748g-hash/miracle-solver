#!/usr/bin/env python3
"""Directed actual-domain electric/magnetic j=1 response matrix enclosures.
Explicit regular-field normalization; all self orders bounded, not resolved.
"""
from r15_interval_geometry import *
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
pi=(rat(PLO)[0],rat(PHI)[1])
xi1=div(mul(mul(4,sq(pi)),rat(F(1380649,10**29)*300/F(10**15))),rat(F(662607015,10**42)))
kappa1=mul(xi1,rat(F(10**9,299792458)))
def a_n(n,which):
    om,ga=(F(3,2),F(3,25)) if which=='A' else (F(9,5),F(7,50))
    x=mul(n,xi1)
    return mul(rat(F(1,50)),div(sq(rat(om)),add(add(sq(rat(om)),mul(rat(ga),x)),sq(x))))
def coef(k,typ):
    if typ=='A':return F(2*k+2,2*k+3)/factorial(2*k+1)
    if typ=='B':return F(4*(k+2)*(k+1),factorial(2*k+5))
    return F(3*(k+1),factorial(2*k+3))
def series(t,typ):
    assert np.min(t[0])>=0 and np.max(t[1])<=25
    # For k>=25 each consecutive ratio <=50/[(2k+2)(2k+3)] <1/2.
    assert F(50,52*53)<F(1,2)
    z=rat(coef(24,typ))
    for k in range(23,-1,-1):z=add(rat(coef(k,typ)),mul(z,t))
    er=rat(2*coef(25,typ)*25**25)[1]
    return z[0],U(z[1]+er)
def dot(a,b):return add(add(mul(a[0],b[0]),mul(a[1],b[1])),mul(a[2],b[2]))
def cross(a,b):return [sub(mul(a[(i+1)%3],b[(i+2)%3]),mul(a[(i+2)%3],b[(i+1)%3])) for i in range(3)]
def run(A,nvec,wt,n,which):
    z=[mul(mul(n,kappa1),x) for x in A]
    t=add(add(sq(z[0]),sq(z[1])),sq(z[2]));t=(np.maximum(0,t[0]),np.minimum(25,t[1]))
    assert F(float(kappa1[1]))*10*F(53,100)<5
    cA,cB,cM=[series(t,k) for k in ['A','B','M']]
    nz=dot(nvec,z);cr=cross(nvec,z)
    gs=[mul(rat(F(3,2)),sub(mul(cA,nvec[i]),mul(mul(cB,nz),z[i]))) for i in range(3)]
    if n:gs += [mul(cM,cr[i]) for i in range(3)]
    else:gs=nvec # exact electrostatic uniform fields, no magnetic block
    N=len(gs);H=[[None]*N for _ in range(N)]
    for i in range(N):
      for j in range(i,N):
        v=sumint(mul(wt,sq(gs[i]) if i==j else mul(gs[i],gs[j])))
        if i==j:v=(max(0,v[0]),v[1])
        H[i][j]=H[j][i]=v
    a=a_n(n,which);low=div(a,add(1,a));mid=mul(rat(F(1,2)),add(a,low));rad=mul(rat(F(1,2)),sub(a,low))
    T=[[None]*N for _ in range(N)]
    for i in range(N):
      for j in range(i,N):
        h=mul(mid,H[i][j]);err=mul(rad,sqrt(mul(H[i][i],H[j][j])))[1]
        lo,hi=D(h[0]-err),U(h[1]+err)
        if i==j:lo=max(0,lo,mul(low,H[i][i])[0]);hi=min(hi,mul(a,H[i][i])[1])
        T[i][j]=T[j][i]=[float(lo),float(hi)]
    return {'n':n,'contrast':[float(a[0]),float(a[1])],'Gram_over_V':[[[float(t) for t in h] for h in row] for row in H],'response_over_V':T}
def main():
    ma=(256,2,8);mb=(4,8,16)
    A,na,sw,wA,_=geomA(*ma);B,wB,_=geomB(*mb);B[0]=sub(B[0],ex(2.0))
    nB=[ex(np.zeros_like(wB[0])),ex(np.ones_like(wB[0])),ex(np.zeros_like(wB[0]))]
    print('geometry cells',len(wA[0]),len(wB[0]),flush=True)
    out={'basis':['E_x','E_y','E_z','M_x','M_y','M_z'],'scope':'Actual-domain Maxwell single-body j=1 block intervals in explicit regular-field normalization; self-response enclosed, not resolved. n=0 has only E fields. theta=0, m=+1, isolated space.','mesh_A':ma,'mesh_B':mb,'A':[],'B':[]}
    for n in range(11):
        ra=run(A,na,mul(sq(sw),wA),n,'A');rb=run(B,nB,wB,n,'B')
        out['A'].append(ra);out['B'].append(rb)
        print(n,'A Ey-Ez',ra['response_over_V'][1][2],'B Ey-Ey',rb['response_over_V'][1][1],flush=True)
    l,h=out['B'][0]['response_over_V'][1][1];assert F(l)<=F(3,151)<=F(h)
    l,h=out['A'][0]['response_over_V'][1][2];assert l<0.004881656197922887<0.005020304586390838<h
    (ROOT/'results/r16_dipole_blocks.json').write_text(json.dumps(out,indent=2)+'\n')
    print('R16 external dipole block enclosure PASS')
if __name__=='__main__':main()

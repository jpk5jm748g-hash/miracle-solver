#!/usr/bin/env python3
"""Actual-volume regular vector-wave enclosures through j=3, n=0..17.
Explicit rational real solid harmonic normalization. Self-response sandwich,
not a high-accuracy solve. All arithmetic uses inherited directed intervals.
"""
from r15_interval_geometry import *
from r16_dipole_blocks import a_n,kappa1,dot,cross
from pathlib import Path
import json
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
x,y,z=sp.symbols('x y z',real=True)
J=3;N=17;K=40
basis=[]
for l in range(1,J+1):
 for m in range(l+1):
    a=sp.Rational(1);p=0
    for k in range((l-m)//2+1):
        p+=a*(x*x+y*y)**k*z**(l-m-2*k)
        a*= -sp.Rational((l-m-2*k)*(l-m-2*k-1),4*(k+1)*(m+k+1))
    p=sp.expand((x+sp.I*y)**m*p)
    for label,h in [('c',sp.re(p)),('s',sp.im(p))] if m else [('c',p)]:
        h=sp.expand(h);assert sp.expand(sum(sp.diff(h,v,2) for v in [x,y,z]))==0
        assert sp.expand(sum(v*sp.diff(h,v) for v in [x,y,z])-l*h)==0
        basis.append((l,m,label,h,[sp.diff(h,v) for v in [x,y,z]]))
assert len(basis)==J*(J+2)

def polyeval(p,pos):
    out=ex(0)
    for mon,coef in sp.Poly(p,x,y,z).terms():
        v=rat(F(int(coef.p),int(coef.q)))
        for j,k in enumerate(mon):
            for _ in range(k):v=mul(v,pos[j])
        out=add(out,v)
    return out

def coef(l,k):
    v=F(1)
    for i in range(1,k+1):v/=2*i*(2*l+2*i+1)
    return v

def series(l,t,d):
    # d-th derivative of f_l(t), t<=64. Positive coefficients.
    def c(k):return coef(l,k+d)*F(factorial(k+d),factorial(k))
    # c(k+1)/c(k) = 1/[2(k+1)(2l+2(k+d+1)+1)]
    assert F(64,2*(K+2)*(2*l+2*(K+2+d)+1))<F(1,2)
    v=rat(c(K))
    for k in range(K-1,-1,-1):v=add(rat(c(k)),mul(v,t))
    return v[0],U(v[1]+rat(2*c(K+1)*64**(K+1))[1])

def geom_prep(pos,axis,r):
    p=[div(a,rat(r)) for a in pos];r2=add(add(sq(p[0]),sq(p[1])),sq(p[2]));r2=(np.maximum(0,r2[0]),np.minimum(1,r2[1]))
    out=[]
    for l,m,label,h,grad in basis:
        hv=polyeval(h,p);gv=[polyeval(g,p) for g in grad]
        out.append((l,hv,dot(axis,gv),dot(axis,cross(p,gv))))
    return p,r2,dot(axis,p),out

def solve(prep,wt,n,which,r):
    p,r2,np0,entries=prep
    k=mul(mul(n,kappa1),rat(r));ks=sq(k);t=mul(ks,r2)
    t=(np.maximum(0,t[0]),np.minimum(64,t[1]));assert F(float(kappa1[1]))*N*r<8
    fs={l:tuple(series(l,t,d) for d in range(3)) for l in range(1,J+1)} if n else {}
    gs=[];ms=[]
    for l,hv,gv,cv in entries:
        if n:
            f,fp,fpp=fs[l]
            A=add(f,mul(rat(F(2,l+1)),mul(t,fp)))
            B=mul(div(ks,l+1),sub(add(mul(2*(l+3),fp),mul(4,mul(t,fpp))),f))
            gs.append(add(mul(A,gv),mul(mul(B,hv),np0)))
            ms.append(mul(div(k,l+1),mul(f,cv)))
        else:gs.append(gv)
    gs+=ms;L=len(gs)
    g=[[None]*L for _ in range(L)]
    for i in range(L):
      for j in range(i,L):
        v=sumint(mul(wt,sq(gs[i]) if i==j else mul(gs[i],gs[j])))
        if i==j:v=(max(0,v[0]),v[1])
        g[i][j]=g[j][i]=v
    a=a_n(n,which);low=div(a,add(1,a));mid=mul(rat(F(1,2)),add(a,low));rad=mul(rat(F(1,2)),sub(a,low))
    T=[[None]*L for _ in range(L)]
    for i in range(L):
      for j in range(i,L):
        v=mul(mid,g[i][j]);err=mul(rad,sqrt(mul(g[i][i],g[j][j])))[1]
        lo,hi=D(v[0]-err),U(v[1]+err)
        if i==j:lo=max(0,lo,mul(low,g[i][i])[0]);hi=min(hi,mul(a,g[i][i])[1])
        assert lo<=hi
        T[i][j]=T[j][i]=[float(lo),float(hi)]
    return {'n':n,'contrast':[float(a[0]),float(a[1])],'response_over_V':T}

def main():
    ma=(128,2,8);mb=(4,8,16);A,na,sw,wa,_=geomA(*ma);B,wb,_=geomB(*mb);B[0]=sub(B[0],ex(2.))
    nb=[ex(np.zeros_like(wb[0])),ex(np.ones_like(wb[0])),ex(np.zeros_like(wb[0]))]
    ra,rb=F(53,100),F(3,50);pa=geom_prep(A,na,ra);pb=geom_prep(B,nb,rb)
    desc=[{'j':l,'m':m,'type':typ,'solid_harmonic':str(h)} for l,m,typ,h,_ in basis]
    out={'scope':'All entries of actual-domain regular E/M blocks j<=3, n=1..17; static E block at n=0. Exact self response enclosed by positive contraction, not solved to high precision. Fields expressed in x=r/rbody; real solid harmonics as listed. E=-curl_x(x cross grad_x psi)/(j+1), M=kappa*rbody*(x cross grad_x psi)/(j+1).','basis_E_then_M':desc,'body_radii_um':[str(ra),str(rb)],'mesh_A':ma,'mesh_B':mb,'A':[],'B':[]}
    for n in range(N+1):
        aa=solve(pa,mul(sq(sw),wa),n,'A',ra);bb=solve(pb,wb,n,'B',rb);out['A'].append(aa);out['B'].append(bb)
        print('n',n,'dimension',len(aa['response_over_V']),'A E_y,E_z',aa['response_over_V'][2][0],flush=True)
    # l1 order z,x,y, static B y axis; exact dipole and quadrupole checks.
    b=out['B'][0]['response_over_V'];assert F(b[2][2][0])<=F(3,151)<=F(b[2][2][1])
    # l2,m=1,s harmonic y*z, gradient_y=z, normalized volume 1/5.
    k=next(i for i,(l,m,typ,h,_) in enumerate(basis) if l==2 and m==1 and typ=='s')
    assert F(b[k][k][0])<=F(1,251)<=F(b[k][k][1])
    (ROOT/'results/r17_higher_blocks_J3_N17.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
    print('R17 directed j<=3 matrix enclosures PASS')
if __name__=='__main__':main()

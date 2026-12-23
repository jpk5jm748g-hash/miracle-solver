#!/usr/bin/env python3
"""R19 exact CAR and dyadic full-space inertia certificates.
Floating eigensolvers propose witnesses; final comparisons use exact integers.
"""
from pathlib import Path
from fractions import Fraction as F
import itertools, json, math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import eigh
from ed_fci import bitstates, fermion_sign
ROOT=Path(__file__).resolve().parent.parent
S=2**24

def build(lx,ly,n,periodic=(True,True),signx=1,signy=1,signphi=1,field=F(0),mobius=False):
    """H=(A+iB)/den; field times cos(2*pi*x/3)*n_(x,y,0)."""
    M=lx*ly; d=2*M; st=bitstates(d,n); ix={s:i for i,s in enumerate(st)}
    den=math.lcm(2,2*field.denominator)
    tr=(((1,0),(0,-1)),((1,1),(-1,-1)))
    ti=(((0,1),(1,0)),((0,0),(0,0)))
    edges=set(); terms=[]
    for y in range(ly):
      for x in range(lx):
        r=y*lx+x
        for ax,(dx,dy) in enumerate(((1,0),(0,1))):
          xx=x+dx; yy=y+dy
          if (xx>=lx and not periodic[0]) or (yy>=ly and not periodic[1]):continue
          sg=signx if xx>=lx else (signy if yy>=ly else 1)
          if ax==0 and x==0 and y==0:sg*=signphi
          if mobius and xx>=lx:yy=ly-1-y
          t=(yy%ly)*lx+xx%lx
          edges.add(tuple(sorted((r,t))))
          for a,b in itertools.product(range(2),repeat=2):
            rr=sg*tr[ax][a][b]*(den//2); ii=sg*ti[ax][a][b]*(den//2)
            if rr or ii: terms.extend(((2*t+a,2*r+b,rr,ii),(2*r+b,2*t+a,rr,-ii)))
    rows=[];cols=[];ar=[];ai=[]
    for c,s in enumerate(st):
      occ=[(s>>j)&1 for j in range(d)]; nn=[occ[2*j]+occ[2*j+1] for j in range(M)]
      v=den*(sum(occ[2*j+1]-occ[2*j]+2*occ[2*j]*occ[2*j+1] for j in range(M))+sum(nn[a]*nn[b] for a,b in edges))
      z=field*den*sum(F(1) if (j%lx)%3==0 else F(-1,2) for j in range(M) if occ[2*j]);assert z.denominator==1
      rows.append(c);cols.append(c);ar.append(v+int(z));ai.append(0)
      for i,j,r,t in terms:
        f=fermion_sign(s,j,i)
        if f is not None:
          ns,sg=f;rows.append(ix[ns]);cols.append(c);ar.append(sg*r);ai.append(sg*t)
    A=coo_matrix((np.array(ar,dtype=np.int64),(rows,cols)),shape=(len(st),)*2).tocsr()
    B=coo_matrix((np.array(ai,dtype=np.int64),(rows,cols)),shape=A.shape).tocsr()
    A.eliminate_zeros();B.eliminate_zeros();assert (A-A.T).nnz==0 and (B+B.T).nnz==0
    return A,B,den,st

def norm_bound(a,b):
    n=a.shape[0]; maxabs=max(int(np.abs(a).max()),int(np.abs(b).max()))
    assert 2*n*maxabs<2**62
    u=np.abs(a)+np.abs(b)
    return max(int(u.sum(axis=0).max()),int(u.sum(axis=1).max()))

def witness(A,B,den):
    n=A.shape[0]
    e,v=eigh((A.toarray()+1j*B.toarray())/den,driver='evd')
    er=np.rint(e*S).astype(np.int64); qr=np.rint(v.real*S).astype(np.int64); qi=np.rint(v.imag*S).astype(np.int64)
    assert int(np.abs(qr).max())<=S and int(np.abs(qi).max())<=S
    assert 2*n*S*S<2**62
    assert int((qr*qr+qi*qi).sum(axis=0).max())<2*S*S
    assert 4*S*S<2**53
    x,y=qr.astype(float),qi.astype(float)
    gr=(x.T@x+y.T@y).astype(np.int64)-np.eye(n,dtype=np.int64)*S*S
    gi=(x.T@y-y.T@x).astype(np.int64)
    g=F(norm_bound(gr,gi),S*S); assert g<F(1,2)
    rows=int(np.asarray((abs(A)+abs(B)).sum(axis=1)).max())
    assert (rows+den*int(np.abs(er).max())//S+den)*2*S*S<2**62
    dr=S*(A@qr-B@qi)-den*qr*er[None,:]
    di=S*(A@qi+B@qr)-den*qi*er[None,:]
    r=F(norm_bound(dr,di),den*S*S)
    return e,er,qr,qi,g,r

def compare(er,g,r,t):
    d=[F(int(x),S)-t for x in er]
    err=g*max(map(abs,d))+2*r; margin=min(map(abs,d))
    assert err<margin,(str(t),float(err),float(margin))
    return dict(cut=str(t),negative=sum(x<0 for x in d),zero=0,error=str(err),margin=str(margin))

def action(st,kind):
    ix={s:i for i,s in enumerate(st)}; p=[]; f=[]
    for s in st:
      out=[]; phase=0
      for j in range(18):
        if not s>>j&1:continue
        a=j%2;x=(j//2)%3;y=j//6
        if kind=='x':xx=(x+1)%3;yy=y;phase+=2*(x==2)
        elif kind=='y':xx=x;yy=(y+1)%3;phase+=2*(y==2)
        elif kind=='r':xx=(-y)%3;yy=x;phase+=a+2*(y!=0)
        else:raise ValueError(kind)
        out.append(2*(3*yy+xx)+a)
      phase+=2*sum(out[i]>out[j] for i in range(len(out)) for j in range(i+1,len(out)))
      p.append(ix[sum(1<<j for j in out)]);f.append(phase%4)
    return np.array(p),np.array(f)

def compose(a,b):
    p,f=a; q,g=b;return p[q],(g+f[q])%4

def equal(a,b):return all(np.array_equal(x,y) for x,y in zip(a,b))
def neg(a):return a[0],(a[1]+2)%4

def apply(a,x,y):
    p,f=a;u=np.empty_like(x);v=np.empty_like(y)
    u[p]=np.choose(f,(x,-y,-x,y));v[p]=np.choose(f,(y,x,-y,-x));return u,v

def corner_check():
    out={}; half=None
    cuts={(0,0,0):('-5.85','-4.92'),(0,0,1):('-5.42','-5.31'),(0,1,0):('-5.71','-5.45'),(0,1,1):('-5.56','-5.26'),(1,0,0):('-5.71','-5.45'),(1,0,1):('-5.48','-5.42'),(1,1,0):('-5.50','-5.42','-4.72'),(1,1,1):('-5.42','-5.33')}
    for bits in itertools.product(range(2),repeat=3):
      A,B,den,st=build(3,3,3,signx=(-1)**bits[0],signy=(-1)**bits[1],signphi=(-1)**bits[2])
      e,er,qr,qi,g,r=witness(A,B,den)
      c=[compare(er,g,r,F(t)) for t in cuts[bits]]
      if bits!=(1,1,0):assert [x['negative'] for x in c]==[4,4]
      else:
        assert [x['negative'] for x in c]==[2,6,6]
        X,Y,R=[action(st,k) for k in ('x','y','r')]; identity=(np.arange(len(st)),np.zeros(len(st),dtype=int))
        for Z in (X,Y):assert equal(compose(Z,compose(Z,Z)),neg(identity))
        assert equal(compose(X,Y),compose(Y,X))
        assert equal(compose(R,X),compose(Y,R))
        assert equal(compose(R,Y),compose(neg(compose(X,X)),R))
        a=A.toarray();b=B.toarray()
        for p,f in (X,Y,R):
          alpha=(f[:,None]-f[None,:])%4
          assert np.array_equal(a[np.ix_(p,p)],np.choose(alpha,(a,-b,-a,b)))
          assert np.array_equal(b[np.ix_(p,p)],np.choose(alpha,(b,a,-b,-a)))
        found=None
        for j in range(2,6):
          for Z in (neg(X),neg(Y)):
            v,w=qr[:,j],qi[:,j]; v1,w1=apply(Z,v,w);v2,w2=apply(Z,v1,w1)
            u=2*v-v1-v2; z=2*w-w1-w2
            if not np.any(u) and not np.any(z):continue
            ur,ui=apply(Z,u,z);urr,uii=apply(Z,ur,ui)
            assert not np.any(u+ur+urr) and not np.any(z+ui+uii)
            av=A@u-B@z; bv=A@z+B@u
            numerator=sum(int(a)*int(b)+int(c)*int(d) for a,b,c,d in zip(u,av,z,bv))
            norm=sum(int(a)**2+int(b)**2 for a,b in zip(u,z))
            if F(numerator,den*norm)<F('-5.42'):
              found={'rayleigh':str(F(numerator,den*norm)),'nontrivial_sector':True};break
          if found:break
        assert found is not None
        half={'exact_symmetry':True,'witness':found,'counts':[2,6,6],'rank6_gap_lower':'7/10','middle_fourfold':True}
      out[str(bits)]={'cuts':c,'gram':str(g),'residual':str(r),'diagnostic_first_seven':e[:7].tolist()}
      print('T3 corner',bits,[x['negative'] for x in c],flush=True)
    return out,half

def convex_envelope(lo,hi,N):
    cand=[(lo[N],hi[N])]
    for a in range(N):
      for b in range(N+1,len(lo)):
        w=F(b-N,b-a);cand.append((w*lo[a]+(1-w)*lo[b],w*hi[a]+(1-w)*hi[b]))
    return min(a for a,b in cand),min(b for a,b in cand)

def tile_check():
    out={}
    for h in (F(-1,4),F(0),F(1,4)):
      lo=[];hi=[];cert=[]
      for n in range(13):
        A,B,den,_=build(3,2,n,periodic=(False,False),field=h)
        e,er,qr,qi,g,r=witness(A,B,den)
        a=F(math.floor(float(e[0])*100)-1,100);b=a+F(3,100)
        ca=compare(er,g,r,a);cb=compare(er,g,r,b);assert ca['negative']==0 and cb['negative']>=1
        lo.append(a);hi.append(b);cert.append({'N':n,'lower':ca,'upper':cb,'dimension':len(e)})
      l,u=convex_envelope(lo,hi,2); E=F(5,6)
      out[str(h)]={'charge_certificates':cert,'convex_tile_energy_per_site':[str(l/6),str(u/6)],'thermodynamic_energy_density_enclosure':[str(l/6-E),str(u/6+4*E)]}
      print('tile',h,'convex per site',float(l/6),float(u/6),flush=True)
    return out

def lift_check():
    out=[]
    for sx,sp in itertools.product((1,-1),repeat=2):
      A,B,den,_=build(3,2,1,periodic=(True,False),signx=sx,signphi=sp,mobius=True)
      C,D,_,_=build(3,2,1,periodic=(True,False),signx=-sx,signphi=sp,mobius=True)
      a,b=A.toarray(),B.toarray();c,d=C.toarray(),D.toarray()
      assert all(np.all(v%2==0) for v in (a+c,a-c,b+d,b-d))
      a0,a1=(a+c)//2,(a-c)//2;b0,b1=(b+d)//2,(b-d)//2
      LA=np.block([[a0,a1],[a1,a0]]);LB=np.block([[b0,b1],[b1,b0]])
      I=np.eye(len(a),dtype=np.int64);plus=np.vstack([I,I]);minus=np.vstack([I,-I])
      assert np.array_equal(LA@plus,plus@a) and np.array_equal(LB@plus,plus@b)
      assert np.array_equal(LA@minus,minus@c) and np.array_equal(LB@minus,minus@d)
      out.append({'seam_sign':sx,'defect_sign':sp,'even_odd_lift_exact':True})
    return out

if __name__=='__main__':
    c,h=corner_check();t=tile_check();l=lift_check()
    exponent=F(15,1000)**2/(4*3*F(1,1000)**2)
    K=math.comb(18,3)*math.comb(15,3)
    assert sum(exponent**j/F(math.factorial(j)) for j in range(51))>100*K
    data={'status':'PASS','corner_certificates':c,'half_half_flux':h,'open_tile_energy_certificates':t,'mobius_lift':l,'gaussian':{'sigma':'1/1000','diameter_strict_bound':'15/1000','failure_probability_upper':'1/100','exponent':str(exponent),'K':K},'scope':'Finite exact certificates; no thermodynamic FCI or susceptibility claimed.'}
    (ROOT/'results/R19_interfaces.json').write_text(json.dumps(data,indent=2)+'\n')
    print('PASS R19 exact checks',flush=True)

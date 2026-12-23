"""Certified ground-branch identification for frozen V4 radial modes.
No floating-point input to verification; decimals only for display."""
from core_cert_v4 import F, add, scale, mul, der, bern, piece
from pathlib import Path
from math import isqrt
import json
P=Path(__file__).resolve().parent
D=10**18
def up(x):
 x=F(x);return F(-(-x.numerator*D//x.denominator),D)
def dn(x):return -up(-x)
def su(x):
 x=F(x);return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def power(p,n):
 r=[F(1)]
 for _ in range(n):r=mul(r,p)
 return r
def integ(p):return sum(a/F(i+1) for i,a in enumerate(p))
def wall(p):
 assert sum(p)==0
 s=F(0);q=[]
 for a in p[:-1]:s+=a;q.append(s)
 return q
def bound(p):return max(map(abs,bern(p)))
def read(R):
 c=next(c for c in json.load(open(P/'core_certificates_v4.json')) if c['R']==R)
 ms=[e['mode'] for e in json.load(open(P/'mode_certificates_v4.json')) if e['R']==R]
 eps=F(next(e for e in json.load(open(P/'core_cert_results_v4.json')) if e['R']==R)['epsilon'])
 for m in ms:
  for key,l in [('a',m['l']),('b',m['l']+2)]:m[key][-1][2]=str(-F(l+1,R*R)*F(m[key][-1][1]))
 return c,ms,eps

def verify(c,m,eps):
 ss=list(map(F,c['nodes']));hs=[list(map(F,x)) for x in c['jets']];aa=[list(map(F,x)) for x in m['a']];bb=[[-F(y) for y in x] for x in m['b']];l=m['l'];j=l+2;k=F(m['k']);om=F(m['omega']);delta=F(0);res2=F(0);ray=F(0);mass=[F(0),F(0)];masshi=mass.copy();cp=F(0);ratio=[F(0),F(0)];cells=[];sup=F(0)
 for i,(L,H) in enumerate(zip(ss,ss[1:])):
  d=H-L;s=[L,d];h=piece(L,H,hs[i],hs[i+1]);a=piece(L,H,aa[i],aa[i+1]);b=piece(L,H,bb[i],bb[i+1]);h2=mul(h,h);p2=mul(s,h2);last=i==len(ss)-2
  diag=add(scale(p2,2),[k*k-1]);ra=add(scale(mul(s,der(der(a))),-4/d**2),scale(der(a),-4*F(l+1)/d),mul(add(diag,[-om]),a),scale(mul(mul(s,p2),b),-1));rb=add(scale(mul(s,der(der(b))),-4/d**2),scale(der(b),-4*F(j+1)/d),mul(add(diag,[om]),b),scale(mul(h2,a),-1))
  af,bf,raf,rbf=(wall(a),wall(b),wall(ra),wall(rb)) if last else (a,b,ra,rb)
  alo,blo=min(bern(af)),min(bern(bf));assert alo>0 and blo>0
  ahi,bhi=bound(af),bound(bf);pmax,hmax=bound(p2),bound(h2)
  r1=H*pmax*bhi/alo;r2=hmax*ahi/blo
  delta=max(delta,up(max(bound(raf)/alo+eps*(2*pmax+r1),bound(rbf)/blo+eps*(2*pmax+r2))))
  ratio[0]=max(ratio[0],up((1+eps)*r1));ratio[1]=max(ratio[1],up((1+eps)*r2))
  cp+=dn((1-eps)*d/2*integ(mul(power(s,l+1),mul(p2,mul(a,b)))))
  va,vb=power(s,l),power(s,j);vals=[]
  for t,(v,p,e,pmin,pmax0) in enumerate([(va,a,l,alo,ahi),(vb,b,j,blo,bhi)]):
   x=d/2*integ(mul(v,mul(p,p)));lo,hi=dn(x),up(x);mass[t]+=lo;masshi[t]+=hi
   if i==0:extra=up(d*(pmax0/pmin)**2/(4*(e+1)));fac=None
   elif last:extra=up((H/L)**e*(pmax0/pmin)**2*d*d/(24*L));fac=None
   else:extra=None;fac=up(d/(2*L**(e+1)*pmin*pmin))
   vals.append((hi,fac,extra))
  cells.append(vals)
  res2+=up(d/2*(integ(mul(va,mul(ra,ra)))+integ(mul(vb,mul(rb,rb)))))
  ray+=d/2*(integ(mul(va,mul(a,ra)))+integ(mul(vb,mul(b,rb))))
  sup=max(sup,up(H**l*ahi*ahi+H**j*bhi*bhi))
 C=[]
 for t in range(2):
  pre=F(0);post=masshi[t];v=F(0)
  for vals in cells:
   hi,fac,extra=vals[t];pre+=hi
   v+=extra if extra is not None else up(fac*pre*post/mass[t]);post-=hi
  C.append(v)
 tau=up(masshi[0]*masshi[1]/sum(mass));ct=up(max(C)+tau/cp*(ratio[0]*C[0]+ratio[1]*C[1]+1));gap=dn(1/ct-delta)
 N0,N1=sum(mass),sum(masshi);J0,J1=mass[0]-masshi[1],masshi[0]-mass[1];assert J0>0
 res=up(su(res2/N0)+3*eps);qlo=dn(min(ray/N0,ray/N1)-3*eps);qhi=up(max(ray/N0,ray/N1)+3*eps);jm=dn(J0/N1)
 # direct comparison A(om) >= -delta. Improved lower bound by Schur complement using z-perp gap.
 c0=k*k if l==0 else F(4,c['R']**2)
 dlo=om*delta/(c0+delta)
 if gap>0:
  d=F(1,10**8)
  while d<gap/2:
   if qlo+d*jm>(res+d)**2/(gap-d):dlo=min(dlo,d);break
   d*=2
 lo=dn(om-dlo);hi=up(om+max(F(0),qhi/jm))
 return dict(R=c['R'],l=l,k=k,omega=om,lo=lo,hi=hi,delta=delta,C0=C[0],C1=C[1],gap=gap,res=res,raylo=qlo,rayhi=qhi,normlo=N0,normhi=N1,Jlo=J0,Jhi=J1,jmin=jm,sup2=sup)
if __name__=='__main__':
 out=[]
 for R in (20,):
  c,ms,eps=read(R)
  for m in ms:
   a=verify(c,m,eps);out.append(a);print({k:float(v) for k,v in a.items()},flush=True)
 (P/'gap_v6.json').write_text(json.dumps([{k:str(v) for k,v in a.items()} for a in out],indent=2)+'\n')

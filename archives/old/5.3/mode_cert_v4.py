"""Continuum eigenpair residual certificate. Rational verification; numerical candidate only.
Two angular indices l and j=l+2; U=r^l A(r^2), V=r^j B(r^2).
"""
import pathlib,json,sys,csv
from fractions import Fraction as F
from core_cert_v4 import add,mul,scale,der,bern,piece,verify
P=pathlib.Path(__file__).resolve().parent

def verify_mode(core,mode):
 R=F(core['R']);ss=list(map(F,core['nodes']));hs=[list(map(F,x)) for x in core['jets']]; aa=[list(map(F,x)) for x in mode['a']];bb=[list(map(F,x)) for x in mode['b']];l=mode['l'];j=l+2;k=F(mode['k']);omega=F(mode['omega']);assert len(ss)==len(aa)==len(bb) and aa[-1][0]==bb[-1][0]==0
 core_result=verify(core);err=F(core_result['f_squared_sup_error']);res_sq=F(0);norm_sq=F(0);D=10**20
 def up(x):return F(-(-x.numerator*D//x.denominator),D)
 def dn(x):return F(x.numerator*D//x.denominator,D)
 def integ(p):return sum(a/F(i+1) for i,a in enumerate(p))
 def power(p,n):
  v=[F(1)]
  for _ in range(n):v=mul(v,p)
  return v
 for i in range(len(ss)-1):
  left,right=ss[i:i+2];d=right-left;s=[left,d];h=piece(left,right,hs[i],hs[i+1]);a=piece(left,right,aa[i],aa[i+1]);b=piece(left,right,bb[i],bb[i+1]);h2=mul(h,h);p2=mul(s,h2)
  diag=add(scale(p2,2),[k*k-1]);ra=add(scale(mul(s,der(der(a))),-4/d**2),scale(der(a),-4*F(l+1)/d),mul(add(diag,[-omega]),a),mul(mul(s,p2),b));rb=add(scale(mul(s,der(der(b))),-4/d**2),scale(der(b),-4*F(j+1)/d),mul(add(diag,[omega]),b),mul(h2,a))
  # exact integration polynomial squares (not quadrature)
  va=power(s,l);vb=power(s,j)
  res_sq+=up(d/2*(integ(mul(va,mul(ra,ra)))+integ(mul(vb,mul(rb,rb)))))
  norm_sq+=dn(d/2*(integ(mul(va,mul(a,a)))+integ(mul(vb,mul(b,b)))))
 assert norm_sq>0
 # rigorous sqrt upper via integer square root, exact rational.
 from math import isqrt
 v=res_sq/norm_sq
 rr=F(isqrt((v.numerator*D*D)//v.denominator)+1,D)+3*err
 c0=k*k if l==0 else k*k+4/R**2
 eta=rr/c0
 out={'R':int(R),'sector':-l-1,'k':str(k),'omega_trial':str(omega),'residual_over_norm_upper':float(rr),'eta_upper':float(eta),'eta_exact':str(eta),'residual_over_norm_exact':str(rr)}
 if eta<1:
  lo=omega/(1+eta);hi=omega/(1-eta)
  out.update({'lo':float(dn(lo)),'hi':float(up(hi)),'lo_exact':str(lo),'hi_exact':str(hi)})
 return out

def candidate(core,k,l,target):
 import numpy as np
 from scipy.integrate import solve_bvp
 from scipy.sparse import diags,bmat
 from scipy.sparse.linalg import eigs
 R=core['R'];j=l+2
 # core values directly from rational certificate, evaluated in float for candidate generation
 ss=np.array([float(F(x)) for x in core['nodes']]);hs=[list(map(F,x)) for x in core['jets']];co=np.array([[float(z) for z in piece(F(core['nodes'][i]),F(core['nodes'][i+1]),hs[i],hs[i+1])] for i in range(len(ss)-1)])
 def hv(s):
  ind=np.clip(np.searchsorted(ss,s,side='right')-1,0,len(ss)-2);t=(s-ss[ind])/(ss[ind+1]-ss[ind]);return sum(co[ind,q]*t**q for q in range(6))
 N=int(R/.04);dr=R/N;r=(np.arange(N)+.5)*dr;w=r*dr;sw=np.sqrt(w);faces=np.arange(1,N)*dr;off=-faces/(dr*np.sqrt(w[:-1]*w[1:]));main=(np.arange(N)*dr+np.arange(1,N+1)*dr)/(dr*w);main[-1]+=R/(dr*w[-1]);f2=r*r*hv(r*r)**2
 def H(l):return diags([off,main+l*l/r**2,off],[-1,0,1],format='csc')
 B=diags(f2,format='csc');D=diags(2*f2-1+k*k,format='csc');L=bmat([[H(l)+D,B],[-B,-H(j)-D]],format='csc');vals,vecs=eigs(L,k=6,sigma=target,tol=1e-11,v0=np.linspace(.1,1,2*N));idx=min(range(len(vals)),key=lambda i:abs(vals[i]-target));om=float(vals[idx].real);v=vecs[:,idx].real;u=v[:N]/sw/r**l;v=v[N:]/sw/r**j;v/=u[0];u/=u[0]
 # x variable r; a,b represent U/r^l, V/r^j. impose regularity at x=0 using singular term
 # use small r0 to avoid redundant singular boundary conditions.
 x=np.unique(np.r_[1e-5,np.geomspace(1e-4,R,800),np.linspace(.01,R,800)])
 def rhs(x,a,b,omega):
  h=hv(x*x);f2=x*x*h*h;d=2*f2-1+k*k
  return (d-omega)*a+x*x*f2*b,(d+omega)*b+h*h*a
 def fun(x,y,p):
  A,B=rhs(x,y[0],y[2],p[0]);return np.vstack((y[1],A-(2*l+1)*y[1]/x,y[3],B-(2*j+1)*y[3]/x))
 def bc(a,b,p):
  A,B=rhs(x[0],a[0],a[2],p[0]);return np.array([a[0]-1,a[1]-x[0]*A/(2*l+2),a[3]-x[0]*B/(2*j+2),b[0],b[2]])
 from scipy.interpolate import CubicSpline
 ua=CubicSpline(np.r_[0,r,R],np.r_[u[0],u,0],bc_type=((1,0),'not-a-knot'));vb=CubicSpline(np.r_[0,r,R],np.r_[v[0],v,0],bc_type=((1,0),'not-a-knot'));guess=np.vstack((ua(x),ua(x,1),vb(x),vb(x,1)))
 sol=solve_bvp(fun,bc,x,guess,p=[om],tol=1e-8,max_nodes=20000)
 if not sol.success: raise RuntimeError(sol.message)
 omega=float(sol.p[0]);out={'l':l,'k':str(F(str(k))),'omega':str(F(str(omega))),'a':[],'b':[]}
 def q(x):return F(format(float(x),'.16g'))
 for i,s in enumerate(ss):
  r0=max(1e-5,s**.5);a,ap,b,bp=sol.sol(r0)
  h=hv(s);A,B=rhs(s**.5,a,b,omega)
  if i==0:
   # analytic regular derivatives at s=0. second derivative from coefficient expansion.
   a1=A/(4*(l+1));b1=B/(4*(j+1));h1=-h/8
   a2=((k*k-1-omega)*a1+2*h*h*a)/(4*(l+2))
   b2=((k*k-1+omega)*b1+2*h*h*b+h*h*a1+2*h*h1*a)/(4*(j+2))
  else:
   a1=ap/(2*r0);b1=bp/(2*r0);a2=(A-4*(l+1)*a1)/(4*s);b2=(B-4*(j+1)*b1)/(4*s)
  if i==len(ss)-1:a=b=0.
  out['a'].append(list(map(str,map(q,[a,a1,a2]))));out['b'].append(list(map(str,map(q,[b,b1,b2]))))
 return out

if __name__=='__main__':
 cores=json.loads((P/'core_certificates_v4.json').read_text()); modes=[]; results=[];tab=list(csv.DictReader((P/'bdg_v2.csv').open()))
 if '--generate' in sys.argv:
  for core in cores:
   R=core['R'];row=next(x for x in tab if int(x['R'])==R and float(x['h'])==.05)
   for l,k,target in [(0,float(row['k_res']),float(row['omega_K'])),(1,0.,float(row['omega_A']))]:
    try:
     m=candidate(core,k,l,target);result=verify_mode(core,m);modes.append({'R':R,'mode':m});results.append(result);print(result,flush=True)
    except Exception as e: print('FAILED',R,l,repr(e),flush=True)
  (P/'mode_certificates_v4.json').write_text(json.dumps(modes,separators=(',',':'))+'\n')
 else:
  for entry in json.loads((P/'mode_certificates_v4.json').read_text()):
   result=verify_mode(next(c for c in cores if c['R']==entry['R']),entry['mode']);results.append(result);print(result,flush=True)
 (P/'mode_cert_results_v4.json').write_text(json.dumps(results,indent=2)+'\n')

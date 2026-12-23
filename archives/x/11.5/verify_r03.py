"""Local numerical proposals; interval and integer certificates, no external solver."""
import json, math, platform, itertools
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import minimize, root
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from mpmath import iv
import mpmath
iv.dps=55
Q=iv.mpf(199)/200; D=iv.mpf(9)/10; P=iv.pi/2
q=.995; d=.9; p0=np.pi/2; DEN=10**15

def calc(x):
 n=len(x); a=x.sum(); t=np.tan(x); u=-2*np.log(np.cos(x)); tail=np.exp(np.r_[np.cumsum(u[::-1])[::-1][1:],0]); w=q**(np.arange(n)-n)/d
 v=w*t*t*tail; F=v.sum(); grad=2*t*(np.cumsum(v)+w*tail); s=np.sin(a)**2; f=F/s; gf=(grad-f*np.sin(2*a))/s
 g=u.sum()-2*np.log(np.sin(a))-np.log(2*d*q**n); gg=2*t-2/np.tan(a)
 return f,gf,g,gg

def propose(n):
 x=np.full(n,p0/(n+1))
 r=minimize(lambda x:calc(x)[:2],x,jac=True,method='SLSQP',bounds=[(1e-8,.6)]*n,constraints=[{'type':'ineq','fun':lambda x:-calc(x)[2],'jac':lambda x:-calc(x)[3]},{'type':'ineq','fun':lambda x:p0-x.sum(),'jac':lambda x:-np.ones(n)},{'type':'ineq','fun':lambda x:x.sum()-p0/2,'jac':lambda x:np.ones(n)}],options={'ftol':2e-13,'maxiter':300})
 x=r.x; f,gf,g,gg=calc(x); lam=max(0.,-np.dot(gf,gg)/np.dot(gg,gg))
 def eq(z):
  f,gf,g,gg=calc(z[:-1]); return np.r_[gf+z[-1]*gg,g]
 r2=root(eq,np.r_[x,lam],tol=1e-11)
 if min(r2.x[:-1])>0 and r2.x[:-1].sum()<p0 and r2.x[-1]>=0 and np.linalg.norm(eq(r2.x),np.inf)<1e-9:x=r2.x[:-1];lam=r2.x[-1]
 f=calc(x)[0]; return {'angles':[int(round(y*DEN)) for y in x],'cost_lower':math.floor((f-2e-9)*DEN),'multiplier':max(0,int(round(lam*np.sin(x.sum())**2*DEN))),'numeric_cost':f,'numeric_g':calc(x)[2]}

def cert(n,row):
 x=[iv.mpf(int(v))/DEN for v in row['angles']]; a=sum(x,iv.mpf(0)); c=iv.mpf(int(row['cost_lower']))/DEN; l=iv.mpf(int(row['multiplier']))/DEN
 assert all(v.a>0 for v in x) and a.a>(P/2).b and a.b<P.a and l.a>=0 and c.a>0
 t=[iv.tan(v) for v in x]; tail=[iv.mpf(1)]*n; prod=iv.mpf(1)
 for j in reversed(range(n)):tail[j]=prod;prod*=1+t[j]**2
 assert iv.ln(prod).b<iv.mpf('.5')
 w=[Q**(j-n)/D*tail[j] for j in range(n)]; F=iv.mpf(0);grad=[]
 for j in range(n):F+=w[j]*t[j]**2;grad.append(2*t[j]*(F+w[j]))
 s=iv.sin(a)**2; g=iv.ln(prod)-iv.ln(s)-iv.ln(2*D*Q**n); h=F-(c+iv.mpf("2e-9"))*s+l*g
 dh=[v-(c+iv.mpf("2e-9"))*iv.sin(2*a)+l*(2*tj-2/iv.tan(a)) for v,tj in zip(grad,t)]
 lower=(h-iv.pi*max(abs(v).b for v in dh)+iv.mpf("1e-9")).a
 return lower,c,F/s,D*Q**n*s/prod,F*D*Q**n/prod

def control():
 assert (D*Q**118).b<iv.mpf('.5') and iv.ln(2*D*Q**18).b<iv.mpf('.5')
 excluded=[];rows={};lows={}
 for n in range(18,118):
  if (D*Q**n*iv.cos(P/(n+1))**(2*(n+1))).b<iv.mpf('.5'):excluded.append(n);continue
  row=propose(n);lb,c,_,_,_=cert(n,row)
  if not lb>0:print('certificate failure',n,row['numeric_cost'],row['numeric_g'],lb,flush=True);raise RuntimeError(n)
  rows[str(n)]=row;lows[n]=c.a
 win=min(rows,key=lambda n:rows[n]['numeric_cost']);n=int(win);row=rows[win];upper=dict(row);upper['angles']=[int(v)+10000 for v in row['angles']]
 _,_,cost,S,A=cert(n,upper);assert S.a>iv.mpf('.5')
 other=min([iv.mpf(1)/(17*D)]+[v for k,v in lows.items() if k!=n]);assert other>cost.b
 gap=(cost.b-lows[n]).b;assert gap<iv.mpf('3e-9')
 res={'winning_N':n,'cost_lower':str(lows[n]),'cost_upper':str(cost.b),'gap_upper':str(gap),'registered_success':str(S),'absorption':str(A),'total_angle':sum(upper['angles'])/DEN,'other_count_gap_lower':str((other-cost.b).a),'excluded_counts':excluded,'certificate_count':len(rows),'candidate_cost_float':float(cost.mid),'candidate_S_float':float(S.mid),'candidate_A_float':float(A.mid)}
 Path('r03_unambiguous_certificates.json').write_text(json.dumps({'denominator':DEN,'rows':rows,'winning_N':n,'upper':upper,'excluded':excluded},separators=(',',':'))+'\n');print('CONTROL',json.dumps(res),flush=True);return res

# (curl curl - epsilon) E = f on dimensionless T^3, epsilon coefficients /8.
EPS={(0,0,0):(40,4),(1,0,0):(3,0),(-1,0,0):(3,0),(0,1,0):(2,0),(0,-1,0):(2,0),(0,0,1):(1,0),(0,0,-1):(1,0),(1,1,0):(1,0),(-1,-1,0):(1,0)}
SRC=(1,0,0);POL=1;SCALE=2**44

def residual_certificate(coeff):
 residual={}
 def acc(m,a,r,i):
  v=residual.setdefault((m,a),[0,0]);v[0]+=r;v[1]+=i
 for m,vec in coeff.items():
  k2=sum(v*v for v in m)
  for a in range(3):
   for b,(re,im) in enumerate(vec):
    v=8*((k2 if a==b else 0)-m[a]*m[b]);acc(m,a,v*re,v*im)
  for k,(er,ei) in EPS.items():
   dest=tuple(m[a]+k[a] for a in range(3))
   for a,(re,im) in enumerate(vec):acc(dest,a,-er*re+ei*im,-er*im-ei*re)
 acc(SRC,POL,-8*SCALE,0);sumsq=sum(r*r+i*i for r,i in residual.values());v=math.isqrt(sumsq);ceil=v+(v*v<sumsq)
 return sumsq,2*ceil,8*SCALE

def maxwell(K):
 modes=list(itertools.product(range(-K,K+1),repeat=3));idx={m:i for i,m in enumerate(modes)};rr=[];cc=[];vv=[]
 def add(i,j,v):rr.append(i);cc.append(j);vv.append(v)
 for m,i in idx.items():
  k2=sum(v*v for v in m)
  for a in range(3):
   for b in range(3):
    v=(k2 if a==b else 0)-m[a]*m[b]
    if v:add(3*i+a,3*i+b,v)
  for k,(er,ei) in EPS.items():
   j=idx.get(tuple(m[a]-k[a] for a in range(3)))
   if j is not None:
    for a in range(3):add(3*i+a,3*j+a,-complex(er,ei)/8)
 mat=coo_matrix((vv,(rr,cc)),shape=(3*len(modes),)*2).tocsc();f=np.zeros(3*len(modes),complex);f[3*idx[SRC]+POL]=1;u=spsolve(mat,f).reshape(-1,3)
 coeff={m:[(int(round(v.real*SCALE)),int(round(v.imag*SCALE))) for v in u[i]] for i,m in enumerate(modes)}
 ss,num,den=residual_certificate(coeff)
 norm_floor=math.isqrt(sum(r*r+i*i for vec in coeff.values() for r,i in vec))
 rel_den=8*norm_floor-num
 out={'K':K,'complex_dofs':len(modes)*3,'exact_residual_squared_numerator':str(ss),'residual_denominator':den,'continuum_error_upper_numerator':num,'continuum_error_upper_denominator':den,'continuum_error_upper':num/den,'solution_norm_approx':float(np.linalg.norm(u)),'relative_error_upper_exact_fraction':[num,rel_den] if rel_den>0 else None,'relative_error_upper':num/rel_den if rel_den>0 else None}
 Path(f'r03_maxwell_K{K}_dyadic.json').write_text(json.dumps({'denominator':SCALE,'coefficients':[[*m,*[v for pair in vec for v in pair]] for m,vec in coeff.items()]},separators=(',',':'))+'\n');print('MAXWELL',json.dumps(out),flush=True);return out

def full_response():
 n=4;modes=list(np.ndindex(n,n,n));j={m:i for i,m in enumerate(modes)};N=len(modes);grad=[]
 for a in range(3):
  Dm=-np.eye(N)
  for i,m in enumerate(modes):
   dest=list(m);dest[a]=(dest[a]+1)%n;Dm[i,j[tuple(dest)]]=1
  grad.append(Dm)
 dx,dy,dz=grad;O=np.zeros_like(dx);C=np.block([[O,-dz,dy],[dz,O,-dx],[-dy,dx,O]])
 B=C.T@C-(2+.5j)*np.eye(3*N);G=np.linalg.inv(B);x=np.tile(2.5+.5*np.cos(2*np.pi*np.asarray(modes)[:,0]/n),3);X=np.diag(x)
 R=np.linalg.solve(B-X,np.eye(3*N));T=X@(np.eye(3*N)+R@X);Xr=np.linalg.solve((np.eye(3*N)+G@T).T,T.T).T
 out={'dimension':3*N,'born_norm_diagnostic':float(np.linalg.norm(G@X,2)),'relative_inverse_error':float(np.linalg.norm(Xr-X)/np.linalg.norm(X)),'forward_relative_residual':float(np.linalg.norm((B-X)@R-np.eye(3*N))/np.sqrt(3*N)),'stability_upper_from_damping':49.0}
 assert out['born_norm_diagnostic']>1 and out['relative_inverse_error']<1e-10;print('RESPONSE',json.dumps(out),flush=True);return out
def robust_illustration():
 w=json.loads(Path('r03_unambiguous_certificates.json').read_text());x=[iv.mpf(v)/DEN+iv.mpf('.001')/96 for v in w['upper']['angles']];a=sum(x,iv.mpf(0));qlo=iv.mpf('.994999');dlo=iv.mpf('.8999');sur=iv.mpf(1);A=iv.mpf(0)
 for y in x:A+=sur*iv.sin(y)**2;sur*=qlo*iv.cos(y)**2
 S=dlo*sur*iv.sin(a)**2
 assert S.a>iv.mpf('.50018816') and (A/S).b<iv.mpf('.02622020')
 return {'q_min':.994999,'d_min':.8999,'added_total_angle':.001,'success_lower':str(S.a),'cost_upper':str((A/S).b),'absorption_at_min_q':str(A)}

if __name__=='__main__':
 res={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'mpmath':mpmath.__version__},'unambiguous_control':control(),'maxwell':[maxwell(k) for k in (1,2,3,4,5,6)],'full_response':full_response(),'robust_illustration':robust_illustration()}
 Path('r03_results.json').write_text(json.dumps(res,indent=2)+'\n');print('PASS')

"""R12 independent finite-CAR, replica, reflected marginals and resampling tests.
Run: OPENBLAS_NUM_THREADS=1 python code/verify_r12.py
All numerical checks are floating point, except integer sector bookkeeping.
"""
import numpy as np
from scipy.linalg import expm,eigvalsh
from scipy.special import logsumexp
from itertools import combinations,product
from numpy.polynomial.hermite import hermgauss
from pathlib import Path
import json,math
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261126)

def ring(n,t):
 K=np.diag(rng.uniform(-.5,.5,n)).astype(complex)
 for x in range(n):
  y=(x+1)%n; z=-t*(.65+.5*rng.random())*np.exp(1j*rng.uniform(-2,2))
  K[x,y]+=z;K[y,x]+=z.conjugate()
 return K

def sector(Ku,Kd,p=None,q=None):
 n=len(Ku); bits=lambda r:[sum(1<<j for j in s) for s in combinations(range(n),r)] if r is not None else list(range(2**n))
 states=[a|(b<<n) for a in bits(p) for b in bits(q)];ind={a:i for i,a in enumerate(states)}
 occ=np.array([[(a>>i)&1 for i in range(2*n)] for a in states]);H=np.zeros((len(states),len(states)),complex)
 for l,a in enumerate(states):
  for off,K in [(0,Ku),(n,Kd)]:
   for i,j in zip(*np.nonzero(K)):
    ii,jj=off+i,off+j
    if not a>>jj&1:continue
    b=a^(1<<jj)
    if b>>ii&1:continue
    sign=(-1)**((a&((1<<jj)-1)).bit_count()+(b&((1<<ii)-1)).bit_count())
    H[ind[b|(1<<ii)],l]+=sign*K[i,j]
 assert np.max(abs(H-H.conj().T))<1e-12
 return H,occ[:,:n],occ[:,n:]

def setup(Ku,Kd,U,p,q,center=True):
 n=len(U);u=abs(U);H,up,dn=sector(Ku,Kd,p,q)
 spin=np.where(U>=0,-1.,1.);shift=np.where(U>=0,0.,-1.)
 A=up+dn*spin+shift
 b0=(int(p>n/2) if p is not None else 0);b1=(int(q>n/2) if q is not None else 0)
 a0=b0+spin*b1+shift if center and p is not None and q is not None else np.zeros(n)
 B=A-a0;V=((up-.5)*(dn-.5))@U;V0=V+.5*(B*B)@u
 const=np.sum(u/4-u*a0*shift+.5*u*a0*a0);vup=-u*a0;vdn=-u*a0*spin
 assert np.max(abs(V0-(const+up@vup+dn@vdn)))<1e-11
 return H,up,dn,B,V,V0,const,vup,vdn,spin,shift-a0

def transfer_trace(E,d,M):
 e=np.sqrt(d);S=e[:,None]*E*e[None,:];ev=eigvalsh(S)
 if ev[0]<=0: raise ValueError(f'ill-conditioned transfer {ev[0]}')
 return float(logsumexp(M*np.log(ev)))

def determinant_trace(Ku,Kd,U,p,q,phi,beta,params):
 H,up,dn,B,V,V0,const,vup,vdn,spin,shift=params
 M,n=phi.shape;tau=beta/M;z=np.sqrt(tau*abs(U))*phi
 f=np.exp(-beta*const+np.sum(z*shift));out=[]
 for K,v,field,k in [(Ku,vup,z,p),(Kd,vdn,z*spin,q)]:
  E=expm(-tau*K);T=np.eye(n,dtype=complex)
  for zz in field:T=(E*np.exp(-tau*v+zz)[None,:])@T
  out.append(np.linalg.det(np.eye(n)+T) if k is None else np.poly(-T)[k])
 return f*out[0]*out[1]

def test_replica():
 out=[];n=4;beta=.72;U=np.array([7.,-8.,9.,-6.]);Ku=ring(n,1.7);Kd=ring(n,1.3)
 for p,q in [(0,0),(4,4),(4,1),(3,1),(1,1),(1,3)]:
  params=setup(Ku,Kd,U,p,q);H,up,dn,B,V,V0,*_=params;k=min(p,n-p)+min(q,n-q);R=float(np.max((B*B)@abs(U)))
  assert R<=2*max(abs(U))*k+1e-12
  for M in [1,3,7,15]:
   tau=beta/M;E=expm(-tau*H);G=transfer_trace(E,np.exp(-tau*V),M)
   B2=B[:,None,:]+B[None,:,:];d2=np.exp(-tau*(V0[:,None]+V0[None,:])+.5*tau*(B2*B2)@abs(U)).ravel()
   ratio=math.exp(transfer_trace(np.kron(E,E.conj()),d2,M)-2*G)
   assert ratio>=1-1e-8 and ratio<=math.exp(beta*R)*(1+1e-10)
   phi=rng.normal(size=(M,n));X=np.eye(len(H),dtype=complex)
   for f in phi:X=(E*np.exp(-tau*V0+B@(np.sqrt(tau*abs(U))*f))[None,:])@X
   d=determinant_trace(Ku,Kd,U,p,q,phi,beta,params);err=float(abs(d-np.trace(X))/max(1,abs(np.trace(X))))
   assert err<5e-8,(p,q,M,err)
   out.append({'p':p,'q':q,'M':M,'defects':k,'R':R,'second_moment_ratio':ratio,'bound':math.exp(beta*R),'det_relative_error':err})
 return {'beta_Umax':float(beta*max(abs(U))),'total_beta_U':float(beta*sum(abs(U))),'cases':out,'max_det_error':max(x['det_relative_error'] for x in out)}

def test_reflection():
 n=2;beta=.8;U=np.array([2.1,1.7]);Ku=ring(n,.75);Kd=ring(n,.92);params=setup(Ku,Kd,U,None,None,False);H,up,dn,B,V,V0,*_=params;out=[]
 for M in [1,3,4,6,9]:
  tau=beta/M;Eh=expm(-tau*H/2);C=Eh@np.diag(np.exp(-tau*V))@Eh
  # one retained field
  f=rng.normal(size=n);d=np.exp(-tau*V0+B@(np.sqrt(tau*U)*f));P=Eh@np.linalg.matrix_power(C,M-1)@Eh;S=Eh@np.diag(d)@Eh
  w=np.trace(S@np.linalg.matrix_power(C,M-1));w1=d@np.diag(P);err=float(abs(w-w1)/abs(w));assert w1.real>0 and err<1e-12
  row={'M':M,'one_error':err,'one_weight':float(w.real)}
  if M%2==0:
   r=(M-2)//2;g=rng.normal(size=n);dg=np.exp(-tau*V0+B@(np.sqrt(tau*U)*g));P=Eh@np.linalg.matrix_power(C,r)@Eh;Sg=Eh@np.diag(dg)@Eh
   v=np.trace(S@np.linalg.matrix_power(C,r)@Sg@np.linalg.matrix_power(C,r));v1=d@abs(P)**2@dg;err2=float(abs(v-v1)/abs(v));assert v1>0 and err2<1e-12
   row.update(two_error=err2,two_weight=float(v1))
   if M==4:
    h,gw=hermgauss(7);h=h*np.sqrt(2);gw/=np.sqrt(np.pi);s=0j
    for ii in product(range(7),repeat=4):
     ph=np.array([f,h[list(ii[:2])],g,h[list(ii[2:])]])
     s+=math.prod(gw[list(ii)])*determinant_trace(Ku,Kd,U,None,None,ph,beta,params)
    row['independent_gauss_hermite_relative_error']=float(abs(s-v1)/v1);assert row['independent_gauss_hermite_relative_error']<2e-6
  out.append(row)
 return out

def test_dilute():
 n=3;beta=.7;U=np.array([6.,7.,8.]);Ku=ring(n,1.2);Kd=ring(n,1.4);a=2.9
 Ku+=(a/beta-eigvalsh(Ku)[0])*np.eye(n);Kd+=(a/beta-eigvalsh(Kd)[0])*np.eye(n)
 H,up,dn=sector(Ku,Kd);V=(up*dn)@U;out=[]
 for M in [1,4,12]:
  vals=[]
  for k in range(2*n+1):
   ids=np.where(up.sum(1)+dn.sum(1)==k)[0];G=math.exp(transfer_trace(expm(-beta*H[np.ix_(ids,ids)]/M),np.exp(-beta*V[ids]/M),M));bound=math.comb(2*n,k)*math.exp(-a*k);assert G<=bound+1e-10;vals.append(G)
  lam=2*n*math.exp(-a);tails=[sum(vals[k+1:]) for k in range(2*n+1)];bounds=[math.exp(math.e*lam-k) for k in range(2*n+1)];assert all(t<=b+1e-12 for t,b in zip(tails,bounds));out.append({'M':M,'partition':sum(vals),'sector_weights':vals,'tail_after_two':tails[2],'tail_bound_after_two':bounds[2]})
 return {'a':a,'lambda':lam,'beta_Umax':float(beta*max(U)),'by_M':out}

def test_sir():
 # Exact positive one-retained-slice target; use actual one-body HS determinants
 # for all signed/complex completions, vectorized over independent proposals.
 n=2;M=4;beta=.7;U=np.array([1.3,1.8]);Ku=ring(n,.65);Kd=ring(n,.52);p=q=1
 params=setup(Ku,Kd,U,p,q);H,up,dn,B,V,V0,const,vup,vdn,spin,shift=params
 tau=beta/M;Eh=expm(-tau*H/2);C=Eh@np.diag(np.exp(-tau*V))@Eh
 P=Eh@np.linalg.matrix_power(C,M-1)@Eh;pr=np.exp(-tau*V)*P.diagonal().real;Z=pr.sum();pr/=Z;means=np.sqrt(tau*U)*B;mu=pr@means;var=1+pr@(means*means)-mu*mu
 Eu=expm(-tau*Ku);Ed=expm(-tau*Kd);R=2500;S=48;K=16;draws=[];negative=0
 for _ in range(R//100):
  A=rng.normal(size=(100,S,n));phi=rng.normal(size=(100,S,K,M,n));phi[:,:,:,0,:]=A[:,:,None,:];z=phi*np.sqrt(tau*U);X=np.broadcast_to(np.eye(n),(100,S,K,n,n)).copy().astype(complex);Y=X.copy()
  for l in range(M):
   X=(Eu*np.exp(-tau*vup+z[:,:,:,l,:])[...,None,:])@X
   Y=(Ed*np.exp(-tau*vdn+z[:,:,:,l,:]*spin)[...,None,:])@Y
  F=np.trace(X,axis1=-2,axis2=-1)*np.trace(Y,axis1=-2,axis2=-1)*np.exp(-beta*const+np.sum(z*shift,axis=(-1,-2)))
  est=F.mean(axis=2).real;negative+=int(np.sum(est<0));Hh=np.maximum(est,0)
  for j in range(100):
   a=Hh[j];idx=rng.choice(S,p=a/a.sum()) if a.sum()>0 else 0;draws.append(A[j,idx])
 draws=np.array(draws);emp=draws.mean(0);se=np.sqrt(var/R);assert np.all(abs(emp-mu)<5*se+.12)
 return {'runs':R,'outer_proposals':S,'inner_completions':K,'exact_mean':mu.tolist(),'empirical_mean':emp.tolist(),'exact_sd':np.sqrt(var).tolist(),'empirical_sd':draws.std(0).tolist(),'negative_estimates':negative,'reference_Z':float(Z),'note':'Finite-budget empirical test; theorem bound is conservative and is not inferred from this test.'}

def torus_check():
 n=27;pts=list(product(range(3),repeat=3));ix={x:i for i,x in enumerate(pts)};Ku=np.diag(rng.normal(0,.2,n)).astype(complex)
 for x in pts:
  for j,t in enumerate([1.3,1.1,.9]):
   y=list(x);y[j]=(y[j]+1)%3;a,b=ix[x],ix[tuple(y)];z=-t*np.exp(1j*rng.uniform(-.7,.7))*(-1 if j==0 and x[j]==2 else 1);Ku[a,b]+=z;Ku[b,a]+=z.conjugate()
 U=np.linspace(6,10,n);beta=.9;M=5;p=q=2;E=expm(-beta*Ku/M);phi=rng.normal(size=(M,n));d=np.sqrt(beta*U/M)*phi
 X=np.eye(n,dtype=complex)
 for f in d:X=(E*np.exp(f)[None,:])@X
 # Attractive density channel; equal spin sectors are a determinant coefficient modulus square.
 f=np.poly(-X)[p];g=np.exp(1j*rng.uniform(-np.pi,np.pi,n));E2=g[:,None]*E*g.conj()[None,:];Y=np.eye(n,dtype=complex)
 for h in d:Y=(E2*np.exp(h)[None,:])@Y
 fg=np.poly(-Y)[p];err=float(abs(f-fg)/abs(f));assert err<1e-10
 return {'sites':n,'p':p,'q':q,'M':M,'all_sites_interacting':True,'beta_Umax':float(beta*max(U)),'beta_sum_U':float(beta*sum(U)),'sector_bound_log':float(2*beta*max(U)*(p+q)),'coefficient_gauge_relative_error':err,'abs_square':float(abs(f)**2)}
if __name__=='__main__':
 out={}
 for name,fn in [('sector_replica',test_replica),('reflection',test_reflection),('dilute',test_dilute),('nested_sir',test_sir),('torus',torus_check)]:
  out[name]=fn();print(name,json.dumps(out[name]),flush=True)
 (ROOT/'results'/'verify_r12.json').write_text(json.dumps(out,indent=2)+'\n')

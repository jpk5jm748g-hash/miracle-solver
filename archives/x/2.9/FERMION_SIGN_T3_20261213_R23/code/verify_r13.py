"""R13: CAR/Slater determinant and exact Gaussian channel checks, fixed seed."""
import numpy as np, json, math
from scipy.linalg import expm
from itertools import combinations
from numpy.polynomial.hermite import hermgauss
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(2026112613)
def sector(K,p):
 n=len(K); ss=list(combinations(range(n),p)); states=[sum(1<<j for j in s) for s in ss]; ix={x:i for i,x in enumerate(states)}; H=np.zeros((len(ss),len(ss)),complex)
 for j,z in enumerate(states):
  for y in range(n):
   if not z>>y&1: continue
   t=z^(1<<y)
   for x in range(n):
    if t>>x&1: continue
    H[ix[t|(1<<x)],j]+=K[x,y]*(-1)**((z&((1<<y)-1)).bit_count()+(t&((1<<x)-1)).bit_count())
 return H,np.array([[int(x in s) for x in range(n)] for s in ss]),ss

def frame(n,p): return np.linalg.qr(rng.normal(size=(n,p))+1j*rng.normal(size=(n,p)))[0]
def vec(Q,ss): return np.array([np.linalg.det(Q[list(s),:]) for s in ss])
def endpoints(n,p,q,su,sd):
 Q=[frame(n,p),frame(n,q)]; R=[frame(n,p),frame(n,q)]
 return Q,R,np.kron(vec(Q[0],su),vec(Q[1],sd)),np.kron(vec(R[0],su),vec(R[1],sd))
def rel(a,b): return float(abs(a-b)/max(abs(b),1e-300))
def setup(n,p,q,M,beta=.8):
 Ks=[]
 for i in range(2):
  X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); Ks.append((X+X.conj().T)*.28)
 U=rng.uniform(1.4,3,n); Hu,u,su=sector(Ks[0],p);Hd,v,sd=sector(Ks[1],q); H=np.kron(Hu,np.eye(len(v)))+np.kron(np.eye(len(u)),Hd)
 up=np.repeat(u,len(v),axis=0);dn=np.tile(v,(len(u),1)); b=(up-dn)*np.sqrt(U); V=((up-.5)*(dn-.5))@U; tau=beta/M; E=expm(-tau*H/2); D=np.exp(-tau*V); B=(E*D)@E; G=np.exp(tau*b@b.T)
 def cp(X): return E@((D[:,None]*D[None,:]*G)*(E@X@E))@E
 def S(z): return (E*np.exp(-tau*sum(U)/4+np.sqrt(tau)*b@z))@E
 def C(z): return E*np.exp(-tau*sum(U)/8+np.sqrt(tau)*b@z/2)
 return Ks,U,H,su,sd,tau,B,cp,S,C,float(np.max(np.sum(b*b,axis=1)))
def tests():
 rows=[]
 for n,p,q in [(3,1,2),(4,2,1),(4,2,2)]:
  for M in [1,2,3,4,7,8]:
   K,U,H,su,sd,tau,B,cp,S,C,Rmax=setup(n,p,q,M);r=M//2;Z=np.trace(np.linalg.matrix_power(B,M)).real;d=len(B)
   X=np.eye(d) if M%2==0 else B.copy()
   for _ in range(r): X=cp(X)
   ratio=np.trace(X).real/Z; bound=np.exp(r*tau*Rmax); assert 1-1e-10<=ratio<=bound*(1+1e-10)
   Q,R,a,b=endpoints(n,p,q,su,sd);A=np.eye(d,dtype=complex);T=[np.eye(n,dtype=complex) for _ in range(2)];e=[expm(-tau*k/2) for k in K];L=max(1,r)
   for z in rng.normal(size=(L,n)):
    A=S(z)@A
    for i,sgn in enumerate((1,-1)): T[i]=((e[i]*np.exp(sgn*np.sqrt(tau*U)*z))@e[i])@T[i]
   av=np.vdot(a,A@b);det=np.exp(-L*tau*sum(U)/4)*np.prod([np.linalg.det(Q[i].conj().T@T[i]@R[i]) for i in range(2)]);err=abs(av-det)/max(1,abs(av));assert err<2e-12
   z=rng.normal(size=n); c=C(z); l=np.linalg.matrix_power(B,(M-1)//2 if M%2 else (M-2)//2)
   if M%2: A0=l@c;tr=np.trace(S(z)@np.linalg.matrix_power(B,M-1))
   else:
    zz=rng.normal(size=n); A0=c.conj().T@l@C(zz);tr=np.trace(S(z)@l@S(zz)@l)
   terr=rel(np.linalg.norm(A0,'fro')**2,tr);assert terr<2e-12
   # Exact retained Gaussian norm-square mean and noisy bridge bound.
   if M%2:
    X=B.copy()
    for _ in range((M-1)//2):X=cp(X)
    ret_ratio=np.trace(X).real/Z
   else:
    X=B.copy()
    for _ in range((M-2)//2):X=cp(X)
    ret_ratio=np.trace(B@X).real/Z
   assert 1-1e-10<=ret_ratio<=np.exp(((M-1)//2 if M%2 else (M-2)//2)*tau*Rmax)*(1+1e-10)
   rows.append(dict(n=n,p=p,q=q,M=M,Z=Z,noise_ratio=float(ratio),noise_bound=float(bound),det_error=float(err),reflection_error=terr,retained_ratio=float(ret_ratio)))
 return rows

def moments():
 rows=[]
 for n,p in [(4,2),(6,3),(8,4)]:
  d=math.comb(n,p);c=(p+1)*(n-p+1)/(n+1);w=np.array([d*abs(np.linalg.det(frame(n,p)[:p]))**2 for _ in range(12000)]);z=w*w;se=z.std(ddof=1)/np.sqrt(len(z));assert abs(z.mean()-c)<7*se+.015
  rows.append(dict(n=n,p=p,samples=len(w),mean=float(w.mean()),second=float(z.mean()),theory=c,se=float(se)))
 return rows

def quadrature():
 n,p,q,M=3,1,2,3;K,U,H,su,sd,tau,B,cp,S,C,Rmax=setup(n,p,q,M,.57);d=len(B);_,_,a,b=endpoints(n,p,q,su,sd);target=np.vdot(a,B@b)
 nodes,ww=hermgauss(10);grid=np.array(np.meshgrid(nodes,nodes,nodes,indexing='ij')).reshape(3,-1).T*np.sqrt(2);w=np.prod(np.array(np.meshgrid(ww,ww,ww,indexing='ij')).reshape(3,-1).T,axis=1)/np.pi**1.5
 mean=sum(v*np.vdot(a,S(z)@b) for z,v in zip(grid,w));err=abs(mean-target)/max(1,abs(target));assert err<2e-9
 Z=np.trace(B@B@B).real;vals=[]
 for _ in range(6000):
  _,_,a,b=endpoints(n,p,q,su,sd);A=B@C(rng.normal(size=3));vals.append(d*d*abs(np.vdot(a,A@b))**2/Z)
 arr=np.array(vals);c=(1.5**2)**2;bound=c*np.exp(tau*Rmax);se=arr.std(ddof=1)/np.sqrt(len(arr));assert abs(arr.mean()-1)<7*se
 return dict(gauss_hermite_error=float(err),joint_samples=len(arr),joint_mean=float(arr.mean()),joint_mean_se=float(se),joint_second=float(np.mean(arr*arr)),joint_second_bound=float(bound))
if __name__=='__main__':
 rows=tests();out=dict(cases=rows,haar=moments(),quadrature=quadrature(),max_det_error=max(x['det_error'] for x in rows),max_reflection_error=max(x['reflection_error'] for x in rows),max_noise_ratio_over_bound=max(x['noise_ratio']/x['noise_bound'] for x in rows));(ROOT/'results'/'verify_r13.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='cases'},indent=2));print('PASS',len(rows),'cases')

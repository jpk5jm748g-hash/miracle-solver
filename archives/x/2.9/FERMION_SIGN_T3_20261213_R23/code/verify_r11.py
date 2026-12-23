"""R11 independent checks; exact rational arithmetic for the sign witness,
otherwise double precision. OPENBLAS_NUM_THREADS=1 python code/verify_r11.py"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json,math
import numpy as np
from scipy.linalg import expm,eigvalsh
from scipy.special import logsumexp
from numpy.polynomial.hermite import hermgauss
ROOT=Path(__file__).resolve().parents[1]; rng=np.random.default_rng(20261125)
def car(Ku,Kd):
 n=len(Ku);H=np.zeros((4**n,4**n),complex)
 for off,K in [(0,Ku),(n,Kd)]:
  for i,j in zip(*np.nonzero(K)):
   i,j=i+off,j+off
   for a in range(len(H)):
    if not(a>>j&1):continue
    b=a^(1<<j)
    if b>>i&1:continue
    sg=(-1)**((a&((1<<j)-1)).bit_count()+(b&((1<<i)-1)).bit_count())
    H[b|(1<<i),a]+=sg*K[i-off,j-off]
 return H
def occ(n):
 a=np.arange(4**n)[:,None];b=np.arange(n)[None,:];return (a>>b)&1,(a>>(b+n))&1
def ring(n,amps,phases):
 K=np.zeros((n,n),complex)
 for i,(t,p) in enumerate(zip(amps,phases)):
  j=(i+1)%n;K[i,j]-=t*np.exp(1j*p);K[j,i]-=t*np.exp(-1j*p)
 return K
def B(E,field):
 X=np.eye(len(E),dtype=complex)
 for f in field:X=(E*np.exp(f)[None,:])@X
 return X
def coeff(E,field):return np.poly(-B(E,field))
def logtrace(E,d,M):
 a=np.sqrt(d);ev=eigvalsh(a[:,None]*E*a[None,:]);assert ev.min()>-1e-10*ev.max();return float(logsumexp(M*np.log(np.maximum(ev,np.finfo(float).tiny))))
def rational():
 def eye():return [[Q(int(i==j))for j in range(4)]for i in range(4)]
 def mul(A,B):return [[sum(a*b for a,b in zip(row,col))for col in zip(*B)]for row in A]
 def det(A):
  from itertools import permutations
  return sum((-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4))*math.prod(A[i][p[i]]for i in range(4))for p in permutations(range(4)))
 E=[[Q(x,16)for x in row]for row in [[25,15,9,15],[15,25,15,9],[9,15,25,15],[15,9,15,25]]];sets=[{0,2},{1,2},{1,3},{2,3}];X=eye();Y=eye()
 for S in sets:
  f=[Q(4)if i in S else Q(1,4)for i in range(4)];X=mul([[E[i][j]*f[j]for j in range(4)]for i in range(4)],X);Y=mul([[E[i][j]/f[j]for j in range(4)]for i in range(4)],Y)
 d1=det([[X[i][j]+int(i==j)for j in range(4)]for i in range(4)]);d2=det([[Y[i][j]/16+int(i==j)for j in range(4)]for i in range(4)]);assert d1==Q(-77360917141889,4294967296) and d2==Q(237643854038911,1099511627776)
 pts=list(product(range(4),repeat=3));ix={p:i for i,p in enumerate(pts)};K=np.zeros((64,64))
 for x in pts:
  for j,amp in enumerate([math.log(2),.0005,.0007]):
   y=list(x);y[j]=(y[j]+1)%4;i=ix[x];k=ix[tuple(y)];K[i,k]-=amp;K[k,i]-=amp
 ph=np.zeros((4,64))
 for l,S in enumerate(sets):
  for x in range(4):ph[l,ix[(x,0,0)]]=math.log(4) if x in S else -math.log(4)
 ph+=math.log(2)/2;signs=[float(np.linalg.slogdet(np.eye(64)+B(expm(-K),sg*ph)/4)[0].real)for sg in [1,-1]];assert signs[0]*signs[1]<0
 return {'exact_up':str(d1),'exact_down':str(d2),'64_site_signs':signs}
def theta():
 beta=.83;M=3;n=4;U=np.array([1.8,2.5,2.2,3.1]);l=np.sqrt(beta*U/M);s=math.sqrt(beta/sum(1/U));c=s*s/2;v=np.tile(s/(M*l),(M,1));assert abs(np.sum(v*v)-1)<1e-14
 K=ring(n,[.48,.62,.53,.57],[.22,-.63,.35,math.pi+.15]);E=expm(-beta*K/M);a=np.arange(n+1);d=a[:,None]-a[None,:];gh,gw=hermgauss(64);gh*=math.sqrt(2);gw/=math.sqrt(math.pi);errors=[];mineig=[];rev=[]
 for b in [0.,.8*c,c,-c]:
  ker=np.exp(-c*d*d)*np.cosh(b*d);mineig.append(float(eigvalsh(ker)[0]));assert mineig[-1]>0
  for _ in range(6):
   psi=rng.normal(size=(M,n));psi-=np.sum(psi*v)*v;f=coeff(E,l*psi);fr=coeff(E,l*psi[::-1]);rev.append(float(np.max(abs(f.conj()-fr))/max(abs(f))));u=np.exp(2*c*(a-n/2)**2)*f;w=np.vdot(u,ker@u).real;assert w>0
   total=0j
   for t,g in zip(gh,gw):
    ff=coeff(E,l*(psi+t*v));total+=g*np.dot(ff,np.exp(b*a))*np.dot(ff.conj(),np.exp(-b*a))*math.exp(-n*s*t)
   errors.append(float(abs(total.real-w)/w));assert errors[-1]<2e-11
 up,dn=occ(n);H=car(K,K)+np.diag(((up-.5)*(dn-.5))@U-(.8*c/beta)*(up.sum(1)+dn.sum(1)-n));vals,vec=np.linalg.eigh(H);p=np.exp(-beta*(vals-vals.min()));p/=p.sum();charge=float(p@((abs(vec)**2).T@(up.sum(1)+dn.sum(1)-n)));assert charge>0
 return {'c':c,'mu_window':c/beta,'min_eigenvalue':min(mineig),'max_quadrature_relative_error':max(errors),'max_reverse_relative_error':max(rev),'mean_charge_exact':charge,'tested':len(errors)}
def replica():
 beta=.65;up,dn=occ(2);U=np.array([3.3,-2.1]);u=abs(U);A=np.stack([up[:,0]-dn[:,0],up[:,1]+dn[:,1]-1],axis=1);K=car(np.array([[.2,-.83*np.exp(.4j)],[-.83*np.exp(-.4j),-.31]]),np.array([[-.22,-.59*np.exp(-.3j)],[-.59*np.exp(.3j),.15]]));V=((up-.5)*(dn-.5))@U;L=beta*u.sum();out={}
 for M in [1,3,9,27]:
  tau=beta/M;E=expm(-tau*K);C=np.exp(tau/2*(A*A)@u);G=logtrace(E,C,M);A2=A[:,None,:]+A[None,:,:];C2=np.exp(tau/2*(A2*A2)@u).ravel();ratio=math.exp(logtrace(np.kron(E,E.conj()),C2,M)-2*G);err=abs(G-L/4-logtrace(E,np.exp(-tau*V),M));assert err<1e-10 and ratio<=math.exp(L)+1e-10;out[str(M)]={'ratio':ratio,'bound':math.exp(L),'trace_error':err}
 return {'L':L,'by_M':out}
def impurity():
 n=27;pts=list(product(range(3),repeat=3));ix={x:i for i,x in enumerate(pts)};K=np.diag(rng.normal(scale=.1,size=n)).astype(complex)
 for x in pts:
  for j,t in enumerate([.95,.72,.84]):
   y=list(x);y[j]=(y[j]+1)%3;i=ix[x];k=ix[tuple(y)];a=-t*np.exp(1j*rng.uniform(-.9,.9))*(-1 if j==0 and x[j]==2 else 1);K[i,k]+=a;K[k,i]+=a.conjugate()
 qs=[np.eye(n,dtype=complex)[:,0]]
 for j in range(n-1):
  z=K@qs[-1]
  for _ in range(2):
   for q in qs:z-=np.vdot(q,z)*q
  norm=np.linalg.norm(z);assert norm>1e-9;qs.append(-z/norm)
 W=np.column_stack(qs);J=W.conj().T@K@W;mask=np.abs(np.arange(n)[:,None]-np.arange(n)[None,:])>1;res=float(np.max(abs(J[mask])));assert res<1e-11 and np.max(np.diag(J,1).real)<0
 beta=.91;U=11.5;out=[]
 for M in [1,3,7,15]:
  f=np.zeros((M,n));f[:,0]=np.sqrt(beta*U/M)*rng.normal(size=M);E=expm(-beta*(K-.25*np.eye(n))/M);Et=expm(-beta*(J-.25*np.eye(n))/M)
  for sg in [-1,1]:
   a=np.linalg.slogdet(np.eye(n)+B(E,sg*f));b=np.linalg.slogdet(np.eye(n)+B(Et,sg*f));assert a[0].real>.999999 and b[0].real>.999999;out.append([abs(a[1]-b[1]),abs(a[0].imag)])
 return {'N':n,'beta_U':beta*U,'off_tridiagonal_max':res,'logdet_error':float(max(x[0]for x in out)),'phase_imaginary_max':float(max(x[1]for x in out))}
def strongblock():
 n=4;beta=.8;up,dn=occ(n);U=np.array([9.,8.,11.,10.]);v=np.array([.2,-.1,.07,-.3]);V=((up-.5)*(dn-.5))@U+(up+dn)@v;A=ring(n,[3.2,0.,2.9,0.],[.3,0.,-.27,0.]);D=ring(n,[0.,.025,0.,.027],[0.,-.6,0.,.8]);H=car(A,A.conj())+np.diag(V);T=car(D,D.conj());r=beta*np.linalg.norm(T,2);rho=r/(7/(48*math.exp(.25)));assert rho<1;ref=float(logsumexp(-beta*eigvalsh(H)));local=0.
 for i in [0,2]:
  a=A[i:i+2,i:i+2];u,d=occ(2);vv=((u-.5)*(d-.5))@U[i:i+2]+(u+d)@v[i:i+2];local+=float(logsumexp(-beta*eigvalsh(car(a,a.conj())+np.diag(vv))))
 groups={}
 for a in range(4**n):groups.setdefault((int(up[a].sum()),int(dn[a].sum())),[]).append(a)
 shift=eigvalsh(H)[0];h=5;co=np.zeros(h+1,complex)
 for ss in groups.values():
  HH=H[np.ix_(ss,ss)]-shift*np.eye(len(ss));TT=T[np.ix_(ss,ss)];d=len(ss);X=expm(np.kron(np.eye(h+1),-beta*HH)+np.kron(np.diag(np.ones(h),1),-beta*TT));co += [np.trace(X[:d,j*d:(j+1)*d])for j in range(h+1)]
 co/=co[0];logs=np.zeros(h+1,complex)
 for k in range(1,h+1):logs[k]=co[k]-sum(j*logs[j]*co[k-j]for j in range(1,k))/k
 err=abs(float(logsumexp(-beta*eigvalsh(H+T)))-ref-logs[1:].sum());tail=.5*rho**6;assert err<tail+1e-12 and max(abs(logs[1::2]))<1e-11 and abs(ref-local)<1e-11
 return {'beta_internal_max':beta*2*3.2,'beta_interface_norm':r,'reference_factorization_error':abs(ref-local),'odd_coeff_max':float(max(abs(logs[1::2]))),'log_truncation_error':float(err),'tail':tail}
def envelope():
 n=3;beta=.83;U=np.array([7.,9.,8.]);up,dn=occ(n);A=up+dn-1;V=-((up-.5)*(dn-.5))@U;Ku=ring(n,[.31,.27,.35],[.5,-.8,math.pi+.25]);K=car(Ku,Ku.conj());Ka=-abs(K);np.fill_diagonal(Ka,K.diagonal().real);C=math.exp(beta*(eigvalsh(K)[-1]-eigvalsh(Ka)[0]));out={}
 for M in [1,3,7]:
  tau=beta/M;E=expm(-tau*K);Ea=expm(-tau*Ka);T=Ea*np.exp(-tau*V)[None,:];Qp=[np.eye(len(K))]
  for _ in range(M):Qp.append(T@Qp[-1])
  acc=math.exp(logtrace(E,np.exp(-tau*V),M)-logtrace(Ea,np.exp(-tau*V),M));assert 1/C<=acc+1e-12 and acc<=1+1e-12 and np.max(abs(E)-Ea)<1e-12;start=np.diag(Qp[M]).copy();start/=start.sum();good=0;probs=[]
  for _ in range(160):
   q0=int(rng.choice(len(K),p=start));q=q0;path=[q]
   for l in range(M-1):
    p=T[:,q]*Qp[M-l-1][q0,:];p=np.maximum(p,0);p/=p.sum();q=int(rng.choice(len(K),p=p));path.append(q)
   phi=rng.normal(size=(M,n))+np.sqrt(tau*U)*A[path];X=np.eye(len(K),dtype=complex);Y=np.eye(len(K))
   for f in phi:
    d=np.exp(A@(np.sqrt(tau*U)*f));X=(E*d[None,:])@X;Y=(Ea*d[None,:])@Y
   w=np.trace(X);wa=np.trace(Y);r=float(w.real/wa);assert abs(w.imag)<1e-8*wa and -1e-12<=r<=1+1e-12;r=max(0.,min(1.,r));probs.append(r);good+=int(rng.random()<r)
  assert abs(np.mean(probs)-acc)<.1;out[str(M)]={'exact_acceptance':acc,'sample_mean_ratio':float(np.mean(probs)),'accepted_of_160':good}
 return {'beta_Umax':beta*max(U),'C_E':C,'by_M':out}
if __name__=='__main__':
 out={}
 for name,fn in [('rational',rational),('theta',theta),('replica',replica),('impurity',impurity),('strongblock',strongblock),('envelope',envelope)]:
  out[name]=fn();print(name,json.dumps(out[name]),flush=True)
 (ROOT/'results'/'verify_r11.json').write_text(json.dumps(out,indent=2)+'\n')

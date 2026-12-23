"""R2 deterministic consistency tests; analytic theorems, not floating-point, certify bounds."""
import json, math, pathlib
from itertools import combinations, combinations_with_replacement
import numpy as np
from scipy.linalg import expm, eigvalsh
from scipy.linalg import eigh_tridiagonal
from scipy.special import gammainc
P=pathlib.Path(__file__).resolve().parent
rng=np.random.default_rng(20261128)
norm=lambda a:np.linalg.norm(a,2)
# Loss-coercive field-equation surrogate (finite-dimensional, not a Maxwell mesh).
n=12
X=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); K=(X+X.conj().T)/2
X=rng.normal(size=(n,4))+1j*rng.normal(size=(n,4)); R=X@X.conj().T/8
q=np.linspace(.5,1.5,n); A=K-1j*(np.diag(q)+R)
f=rng.normal(size=n)+1j*rng.normal(size=n); h=rng.normal(size=n)+1j*rng.normal(size=n)
p=np.linalg.solve(A,f); pt=p+.015*(rng.normal(size=n)+1j*rng.normal(size=n)); residual=f-A@pt
merr=abs(np.vdot(h,p-pt)); mbound=np.linalg.norm(h/np.sqrt(q))*np.linalg.norm(residual/np.sqrt(q)); assert merr<=mbound+1e-12
response=abs(np.vdot(h,p)); rbound=np.linalg.norm(h/np.sqrt(q))*np.linalg.norm(f/np.sqrt(q)); assert response<=rbound+1e-12
# Exact rank-deficient synthesis and optimal cost; construct deliberately nonminimal split realization.
n=6;r=4;a=.35; rmax=2.
U,_=np.linalg.qr(rng.normal(size=(n,r))+1j*rng.normal(size=(n,r)))
b=np.array([.25,.55,.9,1.3]); B=(U*b)@U.conj().T; Bhalf=U*np.sqrt(b)
Z,_=np.linalg.qr(rng.normal(size=(r,r))+1j*rng.normal(size=(r,r)))
lam=np.array([-1.4,-.3,.5,1.6]); T=(Z*lam)@Z.conj().T; J=Bhalf@T@Bhalf.conj().T
G=(Bhalf@Z)*np.sqrt(a*(1+lam**2)); det=a*lam
S=lambda x:(G/(det+x+1j*a))@G.conj().T
err=norm(S(0)-(J-1j*B)); cost=float(np.sum(abs(G)**2)); cmin=a*np.trace(B+J@np.linalg.pinv(B)@J).real
assert err<1e-12 and abs(cost-cmin)<1e-12
W=Bhalf@Z; shift=.2
alt=sum(a*(1+(l-shift)**2)*np.vdot(W[:,i],W[:,i]).real/2+a*(1+(l+shift)**2)*np.vdot(W[:,i],W[:,i]).real/2 for i,l in enumerate(lam)); assert alt>cost and abs(alt-cost-a*shift**2*np.trace(B).real)<1e-12
for x in np.linspace(-.5,.5,101): assert norm(S(x)-S(0))<=abs(x)*cost/a**2+1e-12
# Exact dark spectrum for all sectors N=8 via occupation basis lowering operator.
N=8; dark=[]; max_spec_err=0.
for m in range(N+1):
    basis=list(combinations(range(N),m)); lower=list(combinations(range(N),m-1)) if m else []
    idx={v:i for i,v in enumerate(lower)}; L=np.zeros((len(lower),len(basis)))
    for c,v in enumerate(basis):
        for i in range(len(v)): L[idx[v[:i]+v[i+1:]],c]=1.
    eig=eigvalsh(L.T@L); z=m-N/2; expected=[]
    for j in range(int(abs(z)),N//2+1):
        k=N//2-j; mult=math.comb(N,k)-(math.comb(N,k-1) if k else 0); expected.extend([((j+z)*(j-z+1))]*mult)
    max_spec_err=max(max_spec_err,max(abs(eig-np.sort(expected)))); D=max(math.comb(N,m)-(math.comb(N,m-1) if m else 0),0); assert sum(abs(eig)<1e-9)==D; dark.append(D)
assert max_spec_err<1e-10
# Tavis-Cummings sector spectra, sufficient finite search using explicit coercive high-Q bound.
# H >= omega*n/2 + epsilon*m - (2b/N)J+J- >= omega*(Q-N)/2 - (2b/N)*(N+1)^2/4.
# For Q > N+b*(N+1)^2/(N*omega), energy positive, and vacuum gives 0.
# Maximal j has largest positive couplings; sign-changing photon number makes tridiagonal off-diagonal negative.
# For rigorous comparison here enumerate ALL spin irreps, not just symmetric states.
phase=[]
for N in [4,12,32]:
  for g in [.7,1.,1.35]:
    omega=eps=1.; b=g*g/omega; einf=0 if b<=eps else -(b-eps)**2/(4*b)
    qcap=math.ceil(N+b*(N+1)**2/(N*omega)); emin=0.; qmin=0
    for j2 in range(N%2,N+1,2):
      j=j2/2; m0=int(N/2-j); m1=int(N/2+j)
      for Q in range(m0,qcap+1):
        m=np.arange(m0,min(m1,Q)+1,dtype=float); z=m-N/2
        d=omega*(Q-m)+eps*m
        off=g/np.sqrt(N)*np.sqrt((Q-m[:-1])*(j-z[:-1])*(j+z[:-1]+1))
        ev=float(eigh_tridiagonal(d,off,select='i',select_range=(0,0),eigvals_only=True)[0]) if len(m)>1 else float(d[0])
        if ev<emin:emin,qmin=ev,Q
    en=emin/N; assert einf-b/N-1e-10<=en<=einf+1e-10
    phase.append({'N':N,'g':g,'energy_density':en,'limit':einf,'bracket_width':b/N,'min_sector_Q':qmin,'search_Q_max':qcap})
# Two saturated excitations retained photon/spin lattice. Sparse matrix from hard-core compression.
# Lattice: each site has one spin orbital and one photon orbital; long-range photon hopping.
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
M=2; sites=21; K=2*sites; mid=sites//2; Lradius=6; Rcut=2; t=.30
h=np.zeros((K,K))
for i in range(sites):
    h[2*i,2*i+1]=h[2*i+1,2*i]=.45
    for j in range(i+1,sites):h[2*i+1,2*j+1]=h[2*j+1,2*i+1]=.3/(j-i)**2
Ar=float(np.max(np.sum(abs(h),axis=1))); dist=abs(np.arange(K)[:,None]//2-np.arange(K)[None,:]//2); sr=float(np.max(np.sum(abs(h)*(dist>Rcut),axis=1)))
inside=abs(np.arange(K)//2-mid)<Lradius
hf=h.copy(); hf[np.logical_xor(inside[:,None],inside[None,:])]=0
basis=[x for x in combinations_with_replacement(range(K),M) if len(set(x))==M or x[0]%2==1]; ind={x:i for i,x in enumerate(basis)}
def Hcomp(h):
    rows=[];cols=[];data=[]
    for col,occ in enumerate(basis):
        for y in set(occ):
            v=list(occ); ny=v.count(y);v.remove(y)
            for x in np.flatnonzero(h[:,y]):
                if x%2==0 and x in v:continue
                nx=v.count(x); v2=tuple(sorted(v+[int(x)]));rows.append(ind[v2]);cols.append(col);data.append(h[x,y]*np.sqrt(ny*(nx+1)))
    return coo_matrix((data,(rows,cols)),shape=(len(basis),len(basis))).tocsr()
H=Hcomp(h); HF=Hcomp(hf); v=np.zeros(len(basis));v[ind[(2*mid,2*mid+1)]]=1
psi=expm_multiply(-1j*t*H,v);psif=expm_multiply(-1j*t*HF,v); terr=float(np.linalg.norm(psi-psif)); n0=math.ceil(Lradius/Rcut); tbound=2*t*M*sr+2*np.exp(M*Ar*t)*gammainc(n0,M*Ar*t);assert terr<=tbound+1e-12
# Bell optimum, exact embedded cavity dynamics, independently evaluate target overlap.
Gnorm=1.;a=.2;om=np.sqrt(Gnorm**2-a**2/4);tstar=np.pi/om; fstar=-np.exp(-a*tstar/2)
bell=np.array([1.,1.])/np.sqrt(2); e1=np.array([1.,0.]);u=e1-bell;u/=np.linalg.norm(u)
fopt=((1+fstar)/(2*np.sqrt(2))+(1-fstar)/2)**2
couple=Gnorm*u;generator=np.zeros((3,3),complex);generator[:2,2]=-1j*couple;generator[2,:2]=-1j*couple;generator[2,2]=-a
out=expm(generator*tstar)@np.array([1.,0.,0.]);factual=abs(np.vdot(bell,out[:2]))**2; assert abs(factual-fopt)<1e-12
# Gibbs tail finite modes: direct convolution for truncated distribution and analytic Chernoff.
q=np.array([.08,.12,.17]); ncut=4;s=.8
probs=np.array([1.]);
for z in q:probs=np.convolve(probs,(1-z)*z**np.arange(ncut+1))[:ncut+1]
thermal_tail=1-float(probs.sum()); thermal_bound=float(np.exp(-s*(ncut+1))*np.prod((1-q)/(1-q*np.exp(s))));assert thermal_tail<=thermal_bound+1e-14
results={'status':'all floating-point checks passed','coercive_surrogate':{'projection_error':float(merr),'error_bound':float(mbound),'response':float(response),'response_bound':float(rbound)},'optimal_bus':{'rank':r,'target_residual':float(err),'cost':cost,'analytic_minimum':float(cmin),'split_cost':float(alt)},'collective_N8':{'dark_dimensions_m0_to_8':dark,'max_spectrum_error':float(max_spec_err)},'TC_phase':phase,'retained_transport':{'m':M,'sites':sites,'state_error':terr,'bound':float(tbound),'tail_row_sum':sr,'dimension':len(basis)},'bell':{'G':Gnorm,'a':a,'t_opt':float(tstar),'fidelity_opt':float(fopt),'direct_fidelity':float(factual)},'thermal':{'tail':thermal_tail,'Chernoff':thermal_bound}}
(P/'results_r2.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))

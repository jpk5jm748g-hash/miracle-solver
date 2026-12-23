"""R07 deterministic verification; exact proofs in manuscript, floats in this file.
All parameters are synthetic unless explicitly described. No external solver."""
from pathlib import Path
import numpy as np, scipy, platform, json, math
from scipy.special import expit
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch
ROOT=Path(__file__).resolve().parents[1]
P=np.array([[0,0,0,0,0,-1],[0,0,0,1,0,0],[1,0,0,0,0,0],[0,0,0,0,1,0],[0,1,0,0,0,0],[0,0,-1,0,0,0]],complex)
I=np.eye(6); J=np.kron(np.eye(3),np.array([[0,1],[-1,0]])); H0=-I+(1-1j)*P+(1+1j)*(P@P)
# Hamiltonian-level blueprint, created before the numerical checks.
fig,ax=plt.subplots(figsize=(9,5));ax.set(xlim=(0,12),ylim=(0,7));ax.axis('off')
def box(x,y,w,h,txt,fc='#edf3f9'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.05',facecolor=fc,edgecolor='#2c4d6d',lw=1.25));ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=10)
def line(x,y,u,v,style='-'):
 ax.plot([x,u],[y,v],style,color='#49647e',lw=1.7)
box(.2,2.6,2.3,1.25,'Fermi source L\n1 orbital / 2 spins');box(9.2,4.1,2.5,1.1,'Drain R1\nspin-resolved');box(9.2,1.2,2.5,1.1,'Drain R2\nspin-resolved')
xy=[(4.3,3.25),(7.1,4.55),(7.1,1.85)]
for i,j in [(0,1),(0,2),(1,2)]:line(*xy[i],*xy[j])
for i,(x,y) in enumerate(xy):
 ax.add_patch(Circle((x,y),.30,fc='white',ec='#254c76',lw=2,zorder=3));ax.text(x,y,str(i),ha='center',va='center',zorder=4)
line(2.5,3.25,4.0,3.25);line(7.4,4.55,9.2,4.55);line(7.4,1.85,9.2,1.85)
box(3.6,5.55,4.5,.85,'Conserved Kramers pair $n_d$; oscillator $n_b$','#fbf4df');line(5.9,5.55,5.9,3.3,'--');ax.text(5.95,5.15,'scalar shift $q(n_d,n_b)$',fontsize=9,ha='center',bbox=dict(fc='white',ec='none',pad=1))
ax.text(6,.65,'Gaussian: shift uncertainty | $T^3$: periodic copies | M\u00f6bius: mirror vs twist\nSolid torus: triangular core / SU(2) Wilson loop; no physical dimensions assigned',ha='center',fontsize=9,color='#344c62')
ax.text(6,6.8,'R07 autonomous sector-resolved spin router',ha='center',fontsize=15,weight='bold');fig.savefig(ROOT/'figures/device_blueprint_r07.pdf',bbox_inches='tight');plt.close(fig)

def norm(A): return float(np.linalg.norm(A,2))
def formula(u,a):
 v=np.sqrt(1-u*u); x=u+1j*v-a; D=(x-1)*(x*x+4*x+1)
 g=32*v*v*(abs(x)**2+1)/abs(D)**2;s=64*v**3/abs(D)**2
 return g,s

def direct(u,a):
 v=np.sqrt(1-u*u);S=I-2j*v*np.linalg.solve((u+1j*v-a)*I-H0,I);T=S[2:,:2];Q=T@T.conj().T
 return S,float(np.trace(Q).real),float(np.trace(np.diag([1,-1,1,-1])@Q).real)
errs=dict(unitarity=0.,reciprocity=0.,g_formula=0.,s_formula=0.,spin_ratio=0.)
for a in [-4,-1,-.6,-.2,-.01,0,.01,.2,.6,1,4]:
 for u in np.linspace(-.9999,.9999,801):
  S,g,s=direct(u,a);gf,sf=formula(u,a);v=np.sqrt(1-u*u)
  for k,z in [('unitarity',norm(S@S.conj().T-I)),('reciprocity',norm(S-J@S.T@J.T)),('g_formula',abs(g-gf)),('s_formula',abs(s-sf)),('spin_ratio',abs(s/g-2*v/(2-2*a*u+a*a)))]:errs[k]=max(errs[k],z)
  assert sf>0 and 0<gf<=2+1e-10
assert max(errs.values())<1e-9
# True oscillator distribution, not a finite physical oscillator: omitted tail bounded analytically.
t=64.;theta=.5;mu=.8;V=1.6;U=.25;lam=.125;p=1/3;r=1/3;K=32
nn=np.repeat(np.arange(3),K+1);kk=np.tile(np.arange(K+1),3);prob=np.repeat([(1-p)**2,2*p*(1-p),p*p],K+1)*(1-r)*r**kk
a_linear=(U*nn+lam*kk)/t;a_sat=-(U*nn+lam*kk/(1+kk))/t;tail=r**(K+1)
assert abs(prob.sum()-(1-tail))<1e-14
# Analytic resource certificate from second and fourth moments.
Ea2=(U*U*8/9+2*U*lam/3+lam*lam)/(t*t)
M2=(mu**2+math.pi**2*theta**2)/(12*t*t)
M4=(mu**4/5+2*mu**2*math.pi**2*theta**2/3+7*math.pi**4*theta**4/15)/(16*t**4)
def loss(m2,m4): return (2/3*math.sqrt(m2)+4/math.sqrt(3)*math.sqrt(Ea2))**2+16*m4
L=1-loss(M2,M4);Plo=1-(M2+Ea2+M4)/L
# Uniform over all pairs of load chemical potentials in [-V,V].
m2s=(V*V+math.pi**2*theta**2/3)/(4*t*t);m4s=(V**4+2*V*V*math.pi**2*theta**2+7*math.pi**4*theta**4/15)/(16*t**4)
epsT=loss(m2s,m4s);epsP=(math.sqrt(m2s)+math.sqrt(Ea2))**2+m4s;epsb=epsT+epsP/2;epsc=epsP/2
x0=2/math.sqrt(3)-1;kopt=3-2*epsb;xup=math.sqrt(1+1/kopt)-1
eta_up=xup*(1-kopt*xup)/((1-epsb)*(1+xup));eta_lo=x0*(1-3*x0-epsb*(1-x0)-epsc*(1+3*x0))/(1+x0+epsc*(1-x0))
rows=[]
for name,aa in [('linear_positive',a_linear),('saturating_negative',a_sat)]:
 def gs(E):
  g,s=formula(E/(2*t),aa);return float(prob@g),float(prob@s)
 def integ(func):return quad(func,-2*t,2*t,epsabs=1e-10,epsrel=1e-10,limit=250)[0]
 def w(E):return expit((mu-E)/theta)-expit((-mu-E)/theta)
 G=integ(lambda E:w(E)*gs(E)[0]);S=integ(lambda E:w(E)*gs(E)[1]);assert G/(4*mu)>=L-1e-10 and S/(G+4*mu*tail)>=Plo-1e-10
 def load(d):
  def cur(E):
   g,s=gs(E);b=(g+s)/4;c=(g-s)/4;l,pp,m=expit((np.array([V,d,-d])-E)/theta)
   return 2*(b*(l-pp)+c*(m-pp)),2*(b*(pp-m)+c*(l-m))
  jp=integ(lambda E:cur(E)[0]);jm=integ(lambda E:cur(E)[1]);pin=V*(jp+jm);pout=d*(jp-jm)
  # h*currents and h*powers; B=4t. Finite-band entropy inequality.
  diss_lower=theta/(2*4*t)*(3*(jp+jm)**2+(jp-jm)**2)
  assert pin-pout>=diss_lower-1e-10
  return dict(delta=d,efficiency=pout/pin,power_in_times_h=pin,power_out_times_h=pout,entropy_power_bound_times_h=diss_lower)
 opt=minimize_scalar(lambda d:-load(d)['efficiency'],bounds=(0,V),method='bounded',options={'xatol':1e-9});o=load(float(opt.x));assert eta_lo-1e-9<=o['efficiency']<=eta_up+1e-9
 rows.append(dict(model=name,throughput=G/(4*mu),polarization=S/G,spin_integral=S,charge_integral=G,omitted_probability=tail,quadrature_load_candidate=o,at_ideal_ratio=load(V*x0)))
# Bound states: identical chains can be unitarily decoupled. Test finite chain spectra
# only as a diagnostic; exact bound-state count uses |eigenvalue|>1.
lam0=np.linalg.eigvalsh(H0);expected=np.repeat([-2-math.sqrt(3),-2+math.sqrt(3),1.],2);assert np.max(abs(lam0-expected))<1e-14
bound_rows=[]
for a in [-.6,-.2,-.01,0,.01,.2,.6,2.0]:
 bvals=lam0+a;ev=[]
 for l in bvals[::2]:
  if abs(l)>1+1e-12:ev.append(float(l+1/l))
 bound_rows.append(dict(a=a,distinct_bound_energies_over_t=ev))
 assert (len(ev)==1) if -.6<=a<=0 else True
# Full contact and optical stability estimates, independent random matrix tests.
rng=np.random.default_rng(20261213);max_contact=0.;max_opt=0.;max_entropy=0.
def herm(n):
 z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n));return (z+z.conj().T)/2
for _ in range(200):
 H=herm(6);Hp=H+.02*herm(6);L0=.1*herm(6);Lp=L0+.01*herm(6);W=I+.12*herm(6);Wp=W+.015*herm(6);G=W@W.conj().T;Gp=Wp@Wp.conj().T
 gamma=min(np.linalg.eigvalsh(G)[0],np.linalg.eigvalsh(Gp)[0]);M=max(norm(W),norm(Wp));dw=norm(W-Wp);db=norm(H-Hp)+norm(L0-Lp)+norm(G-Gp)/2
 def scat(H,L,W):return I-1j*W.conj().T@np.linalg.solve(.1*I-H-L+.5j*W@W.conj().T,W)
 S=scat(H,L0,W);Sp=scat(Hp,Lp,Wp);d=min(2,4*M*dw/gamma+4*M*M*db/gamma**2);max_contact=max(max_contact,norm(S-Sp)/d);assert norm(S-Sp)<=d+1e-10
 # Cross-spectrum, genuinely complex finite Hermitian matrices.
 H=np.diag([0.,1.,2.,3.,4.,5.])+0.025*herm(6);Hp=H+.01*herm(6);D=herm(6);M0=herm(6);Dp=D+.01*herm(6);Mp=M0+.01*herm(6);gamma=.4;E=1.6
 def resp(H,D,M):
  e,C=np.linalg.eigh(H);psi=C[:,0];Q=I-np.outer(psi,psi.conj());v=Q@D@psi;w=Q@M@psi;A=H-(e[0]+E)*I;lor=gamma*np.linalg.inv(A@A+gamma**2*I);return float(np.vdot(v,lor@w).imag),e[1]-e[0]
 R,gap=resp(H,D,M0);Rp,_=resp(Hp,Dp,Mp);delta=norm(H-Hp);assert 2*delta<gap;eps=delta/(gap-delta);dv=norm(D-Dp)+(1+math.sqrt(2))*norm(D)*eps;dw=norm(M0-Mp)+(1+math.sqrt(2))*norm(M0)*eps
 bound=(dv*norm(Mp)+norm(D)*dw)/gamma+2*delta*norm(D)*norm(M0)/gamma**2;max_opt=max(max_opt,abs(Rp-R)/bound);assert abs(Rp-R)<=bound+1e-10
 # Pointwise entropy inequality for any unitary scatterer.
 A=rng.normal(size=(6,6))+1j*rng.normal(size=(6,6));Q,_=np.linalg.qr(A);f=expit(rng.normal(size=6));g=abs(Q)**2@f;mus=np.log(f/(1-f));diss=float(mus@(f-g));bd=2*float(np.sum((f-g)**2));assert diss>=bd-1e-12;max_entropy=max(max_entropy,bd/diss)
out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),synthetic=True,seed=20261213,grid_cases=11*801,grid_errors=errs,parameters=dict(t=t,theta=theta,mu=mu,V=V,U=U,lambda_=lam,p=p,r=r,cutoff=K),certificates=dict(Ea2=Ea2,M2=M2,M4=M4,throughput_lower=L,polarization_lower=Plo,epsb=epsb,epsc=epsc,global_load_efficiency_lower=eta_lo,global_load_efficiency_upper=eta_up),thermal=rows,bound_state_diagnostic=bound_rows,random_checks=dict(cases_each=200,contact_bound_ratio_max=max_contact,optical_bound_ratio_max=max_opt,entropy_bound_ratio_max=max_entropy))
(ROOT/'verification/r07_local.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
fig,ax=plt.subplots(1,2,figsize=(8.7,3.5),layout='constrained');u=np.linspace(-.999,.999,1001)
for a in [0,-.2,-.6,.6]:
 g,s=formula(u,a);ax[0].plot(u,g/2,label=f'a={a:g}');ax[1].plot(u,s/g,label=f'a={a:g}')
for a,y in zip(ax,['Throughput','Spin polarization']):a.set(xlabel='E/(2t)',ylabel=y,ylim=(0,1.04));a.grid(alpha=.25);a.legend(fontsize=8)
fig.savefig(ROOT/'figures/sector_spectra_r07.pdf');plt.close(fig)

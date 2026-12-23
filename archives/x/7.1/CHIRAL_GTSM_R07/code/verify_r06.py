"""R06: analytic finite-band reciprocal router and finite-temperature bath checks.
Numerical tests are floating-point; the closed formulas and error bounds are proved in manuscript.
No external solver or real material inputs. Units hbar=1, energy in model units.
"""
from pathlib import Path
import numpy as np, scipy, json, platform, math
from scipy.integrate import quad
from scipy.special import expit
from scipy.optimize import minimize_scalar
from scipy.linalg import expm, eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
P=np.array([[0,0,0,0,0,-1],[0,0,0,1,0,0],[1,0,0,0,0,0],[0,0,0,0,1,0],[0,1,0,0,0,0],[0,0,-1,0,0,0]],complex)
I=np.eye(6); J=np.kron(np.eye(3),np.array([[0,1],[-1,0]])); H0=-I+(1-1j)*P+(1+1j)*(P@P)
assert np.array_equal(P@P@P,I) and np.array_equal(P@P.conj().T,I)
assert np.array_equal(H0,H0.conj().T) and np.array_equal(H0,J@H0.conj()@J.T)
# Wilson loop: unit-normalized central orbital hopping blocks.
U01=H0[:2,2:4]/np.sqrt(2);U12=H0[2:4,4:]/np.sqrt(2);U20=H0[4:,:2]/np.sqrt(2)
Wloop=U01@U12@U20; expected=np.diag(np.exp(1j*np.array([3*np.pi/4,-3*np.pi/4])))
assert np.linalg.norm(Wloop-expected)<1e-14
# device blueprint first: three spinful sites and independent matched half-chains.
fig,ax=plt.subplots(figsize=(8,4.3)); ax.set(xlim=(-.35,10.8),ylim=(-.7,5.8)); ax.axis('off')
from matplotlib.patches import Circle, FancyBboxPatch
sites=[(3,2.6),(6.2,4),(6.2,1.2)]
for (a,b),label,off in [((0,1),'H01',.22),((0,2),'H02',-.32),((1,2),'H12',.2)]:
 x,y=sites[a];u,v=sites[b];ax.plot([x,u],[y,v],color='#395470',lw=2);ax.text((x+u)/2+.10,(y+v)/2+off,label,fontsize=10,bbox=dict(fc='white',ec='none',pad=1.5))
for k,((x,y),lab) in enumerate(zip(sites,['0','1','2'])):
 ax.add_patch(Circle((x,y),.33,fc='#e3edf7',ec='#254c76',lw=1.7,zorder=3));ax.text(x,y,lab,ha='center',va='center',weight='bold',zorder=4)
 dx=-1 if k==0 else 1
 for j in range(1,5):
  X=x+dx*(.65+.48*(j-1));ax.plot([x+dx*(.32 if j==1 else .65+.48*(j-2)),X],[y,y],color='#657889',lw=1.2);ax.add_patch(Circle((X,y),.075,fc='#657889',zorder=3))
 ax.text(x+dx*2.15,y,'...',ha='center',va='center',fontsize=15)
ax.text(.15,3.05,'Source L\n1 orbital / 2 spins',fontsize=10,ha='left');ax.text(8.3,4.2,'Drain R1',fontsize=10);ax.text(8.3,1.4,'Drain R2',fontsize=10);ax.text(8.3,2.5,'2 orbitals / 4 spins\nspin-resolved readout',fontsize=9,ha='left')
ax.text(4.65,5.35,'Matched finite-band spin router',ha='center',fontsize=15,weight='bold');ax.text(4.65,4.9,'Onsite −t; chain hopping and contact t; H=tH0 (specified in text)',ha='center',fontsize=9.5)
ax.text(4.8,-.15,'Gaussian: disorder ensemble | T³: periodic array extension\nMöbius: distinguish mirror from twist | Solid torus: closed loop / SU(2) holonomy',ha='center',fontsize=9,color='#30445a');fig.savefig(ROOT/'figures'/'device_blueprint_r06.pdf',bbox_inches='tight');plt.close(fig)
def spec(u):
    v=np.sqrt(np.maximum(0.,1-u*u)); g=8*(1+u)/(2+u)**2
    return g,g*v,v

def smat(u):
    v=np.sqrt(1-u*u); return I-2j*v*np.linalg.solve((u+1j*v)*I-H0,I)

def nrm(x):return float(np.linalg.norm(x,2))
errs=dict(unitarity=0.,TR_reciprocity=0.,g_formula=0.,s_formula=0.,P_formula=0.)
for u in np.linspace(-.999999,.999999,4001):
 S=smat(u); q=S[2:,:2]@S[2:,:2].conj().T; g=float(np.trace(q).real);s=float(np.trace(np.diag([1,-1,1,-1])@q).real);gf,sf,pf=spec(u)
 for k,v in [('unitarity',nrm(S@S.conj().T-I)),('TR_reciprocity',nrm(S-J@S.T@J.T)),('g_formula',abs(g-gf)),('s_formula',abs(s-sf)),('P_formula',abs(s/g-pf))]:errs[k]=max(errs[k],v)
assert max(errs.values())<1e-8
# The finite-temperature numerical quadrature is not interval arithmetic.
mu=.8; theta=.5; w=lambda E:expit((mu-E)/theta)-expit((-mu-E)/theta)
rows=[]
for t in [1,2,4,8,16,32,64]:
 def inte(k): return quad(lambda u:2*t*w(2*t*u)*spec(u)[k],-1,1,epsabs=1e-10,limit=300)[0]
 G,S=inte(0),inte(1); den=4*mu; q=quad(lambda E:w(E),-2*t,2*t,epsabs=1e-10)[0]
 B=min(1.5*t,mu+theta*math.log(4000)); b=B/(2*t); tail=min(1.,theta/mu*math.exp((mu-B)/theta)); eta_lo=(1-b*b/(2-b)**2)*(1-tail)
 sigma2=(mu**2+np.pi**2*theta**2)/3; m4=mu**4/5+2*mu**2*np.pi**2*theta**2/3+7*np.pi**4*theta**4/15
 x2=sigma2/(4*t*t); x4=m4/(16*t**4); eta_m=max(0.,1-x2/4-3*x4/4); p_m=max(0.,1-(x2+x4)/(2*eta_m)) if eta_m>0 else 0.
 assert G/den+1e-12>=eta_m and S/G+1e-12>=p_m
 rows.append(dict(moment_throughput_lower=eta_m,moment_P_lower=p_m,t=t,charge_integral=G,spin_integral=S,conditional_P=S/G,throughput_inband=G/(2*q),throughput_all=G/den,analytic_all_throughput_lower=eta_lo,analytic_spin_integral_normalized_lower=eta_lo*math.sqrt(1-b*b),certificate_window=B))
 assert G/den+1e-12>=eta_lo and S/den+1e-12>=eta_lo*math.sqrt(1-b*b)
# Three-group chemical spin load. Multiplicity 2 in each group; common h factor omitted.
V=1.6; theta=.5
# g=2*(b+c), s=2*(b-c). f_L,f_+,f_- with mu=(V,d,-d).
def load(t,d):
 def f(E):
  g,s,_=spec(E/(2*t));b=(g+s)/4;c=(g-s)/4
  l,p,m=expit((np.array([V,d,-d])-E)/theta)
  jp=2*(b*(l-p)+c*(m-p));jm=2*(b*(p-m)+c*(l-m));return jp,jm
 jp=quad(lambda E:f(E)[0],-2*t,2*t,epsabs=1e-10,limit=300)[0];jm=quad(lambda E:f(E)[1],-2*t,2*t,epsabs=1e-10,limit=300)[0];pin=V*(jp+jm);pout=d*(jp-jm)
 return dict(t=t,delta=d,source_power_times_h=pin,spin_load_power_times_h=pout,efficiency=pout/pin)
idealx=2/math.sqrt(3)-1; idealeta=7-4*math.sqrt(3)
loads=[]
for t in [1,2,4,8,16,32,64]:
 z=minimize_scalar(lambda d:-load(t,d)['efficiency'],bounds=(0,V/3),method='bounded',options={'xatol':1e-9}); row=load(t,float(z.x));loads.append(row)
 assert row['source_power_times_h']>0 and row['spin_load_power_times_h']>0 and row['efficiency']<1
# Exact thermal bath discretization test, quadratic resonant level: actual Fermi covariance.
# E in [-1,1], flat spectral form factor g(E)=0.2/sqrt(2), norm 0.2. Two baths.
def dot(N,T):
 E=-1+(np.arange(N)+.5)*2/N; H=np.diag(np.r_[.17,E,E]).astype(complex); g=.2/math.sqrt(N); H[0,1:]=g;H[1:,0]=g
 f=np.r_[.3,expit((.4-E)/.5),expit((-.4-E)/.5)]
 e,U=eigh(H);v=(U[0,:]*np.exp(-1j*e*T))@U.conj().T
 return float(np.sum(abs(v)**2*f))
# Discretization theorem: delta=1/N, total norm G=.4; beta=2, hbar=1.
# State trace bound 4 G delta (beta*T + T*T): conservative field bound delta*(beta+2t).
bath=[]
for N in [4,8,16,32,64,128]:
 for T in [.5,1,2]:
  a=dot(N,T); b=dot(256,T);bound=min(2.,4*.4*(1/N+1/256)*(2*T+T*T));bath.append(dict(bins=N,time=T,occupation=a,reference256=b,observed_difference=abs(a-b),pair_trace_bound=bound));assert abs(a-b)<=bound+1e-12
# Oscillator Dyson bound: initial vacuum, spin-dependent bounded coupling and noncommuting H.
# A single two-state electronic sector suffices to test the lemma; no many-body stationary claim.
def osc(N,t):
 b=np.diag(np.sqrt(np.arange(1,N+1)),1);sx=np.array([[0,1],[1,0]]);sz=np.diag([1,-1]);H=np.kron(.23*sx,np.eye(N+1))+np.kron(np.eye(2),np.diag(.7*np.arange(N+1)))+np.kron(.25*sz,b+b.T);psi=expm(-1j*H*t)[:,0].reshape(2,N+1);return psi@psi.conj().T
# A tail for terms k >= N+1, valid if ratio x/sqrt(N+2)<1.
def oscbound(N,t):
 x=.5*t;k=N+1;r=x/math.sqrt(k+1);return min(2.,4*math.exp(k*math.log(x)-.5*math.lgamma(k+1))/(1-r)) if r<1 else 2.
oscs=[]
for N in [2,4,8,12]:
 for T in [.5,1,2]:
  e=np.linalg.eigvalsh(osc(N,T)-osc(40,T));d=float(sum(abs(e)));bound=min(2.,oscbound(N,T)+oscbound(40,T));oscs.append(dict(cutoff=N,time=T,reduced_trace_distance=d,pair_trace_bound=bound));assert d<=bound+1e-12
out=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,synthetic=True,grid=4001,wilson_loop_eigenphases_rad=[3*np.pi/4,-3*np.pi/4],wilson_loop_formula_residual=float(np.linalg.norm(Wloop-expected)),errors=errs,temperature_energy=theta,source_mu=mu,finite_band=rows,spin_load=dict(V=V,ideal_delta_over_V=idealx,ideal_efficiency=idealeta,numerical_optima=loads),bath_discretization=bath,oscillator_cutoff=oscs)
(ROOT/'verification'/'r06_local.json').write_text(json.dumps(out,indent=2)+'\n')
# Figure for the exact shape and Fermi-weighted limit.
fig,ax=plt.subplots(1,2,figsize=(9,3.5),layout='constrained');u=np.linspace(-1,1,701);g,s,p=spec(u)
ax[0].plot(u,g/2,label='Throughput');ax[0].plot(u,p,label='Polarization');ax[0].plot(u,s/2,label='Spin numerator / 2',ls='--');ax[0].set(xlabel='Energy / (2t)',ylabel='Dimensionless',ylim=(0,1.05));ax[0].legend(fontsize=8);ax[0].grid(alpha=.25)
ax[1].semilogx([r['t'] for r in rows],[r['conditional_P'] for r in rows],'o-',label='Thermal polarization');ax[1].semilogx([r['t'] for r in rows],[r['throughput_all'] for r in rows],'s-',label='Thermal throughput');ax[1].set(xlabel='Chain hopping t',ylabel='Dimensionless',ylim=(0,1.05));ax[1].legend(fontsize=8);ax[1].grid(alpha=.25);fig.savefig(ROOT/'figures'/'finite_band_r06.pdf');plt.close(fig)
print(json.dumps({k:v for k,v in out.items() if k not in ('bath_discretization','oscillator_cutoff')},indent=2));print('bath cases',len(bath),'oscillator cases',len(oscs))

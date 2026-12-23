"""V3 rational minimax certificate, finite pump channel, capacity and design budgets.
Exact fractions certify the minimax enclosure; other calculations are floating point.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import poisson
from scipy.constants import h,c,k,epsilon_0,hbar
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[1]; old=json.loads((P/'data/results.json').read_text()); v2=json.loads((P/'data/results_v2.json').read_text())
a=10.; z=.99; eps=F(1,20000); q=F(1,4)
# f(x,v)=(1+x)[(1+(eps-x)*v)^2+x*(1+eps)^2*v^2]
def f(x,v): return (1+x)*((1+(eps-x)*v)**2+x*(1+eps)**2*v*v)
def df(x,v): return 2*(1+x)*((eps-x)*(1+(eps-x)*v)+x*(1+eps)**2*v)
def poly(v):
 d0=(1+eps*v)**2; d1=-2*v*(1+eps*v)+(1+eps)**2*v*v; d2=v*v
 return d0,d0+d1,d1+d2,d2

def max_float(v):
 p=np.array(poly(v),float); roots=np.roots([3*p[3],2*p[2],p[1]]); pts=[0.,float(q)]+[float(r.real) for r in roots if abs(r.imag)<1e-10 and 0<r.real<float(q)]; vals=[np.polynomial.polynomial.polyval(x,p) for x in pts]; return max(vals),pts,vals
opt=minimize_scalar(lambda v:max_float(v)[0],bounds=(.5,1.2),method='bounded',options={'xatol':1e-15}); v0=F(round(opt.x*10**12),10**12)
# Lower bound via two global supporting tangents in v. x1 is a fixed rational sample near the interior maximum.
_,pts,_=max_float(float(v0)); xi=[x for x in pts if 0<x<float(q)]; x1=F(round(min(xi)*10**12),10**12); x2=q
l1,l2=f(x1,v0),f(x2,v0); s1,s2=df(x1,v0),df(x2,v0); assert s1<0<s2
L=(s2*l1-s1*l2)/(s2-s1) # global min of max of two tangents on R
# Upper bound at v0 by interpolation remainder on exact rational grid.
p=poly(v0); M=2*abs(p[2])+6*abs(p[3])*q; n=4096; dx=q/n
U=max(f(i*dx,v0) for i in range(n+1))+M*dx*dx/8
assert L<=U
zrat=F(99,100); elo=zrat*zrat/U; ehi=zrat*zrat/L; assert ehi-elo<F(1,10**7)
# rational decimal brackets, outward rounded
D=10**12
def down(x): return str(float(F(x.numerator*D//x.denominator,D)))
def up(x): return str(float(F(-(-x.numerator*D//x.denominator),D)))
nb=old['bath_occupation']; g=a/math.sqrt(2*float(v0)); nadd=(1-z)/z*nb + float(eps)*(1+float(q))/(z*(g/a)**2)*nb
Nmax=z*z*nadd; fid=(float(elo)/(1+Nmax)**2)/(1+Nmax)
# Lossless exact Chebyshev optimum, compare other architectures.
rows=[]
for W in [1,5,10,20]:
 x=(W/a)**2; u=1+3*x/4; t=1/(1+x**3/(16*u*u)); ep=float(eps)
 conservative=1/(1/t+(1+x)*(2*ep*u+ep*ep*(1+x))/(u*u))
 rows.append(dict(full_band_MHz=2*W,g_MHz=a*np.sqrt(u/2),lossless_internal=t,finite_loss_external_lower=z*z*conservative,direct_external=z*z*4*(1+x/2)/(2+x/2)**2,network_external_upper=z*z*(-np.expm1(-2*np.pi*a/W))))
# Capacity, independent entropic evaluation.
def ent(x): return (math.log1p(x)+x*math.log1p(1/x))/math.log(2) if x>0 else 0.
e=old['external_eta']; N=old['output_noise']; nth=N/(1-e); tau=e-N; G=e/tau
lower=math.log2(e/(1-e))-ent(nth); plob=-math.log2(1-e)-nth*math.log2(e)-ent(nth); upper=min(plob,math.log2(tau/(1-tau)))
cap=[]
for r in v2['finite_energy_capacity']:
 E=r['E']; Ep=G*E+G-1; ue=max(0,ent(tau*Ep)-ent((1-tau)*Ep)); cap.append(dict(E=E,lower=r['lower'],upper=min(ue,r['upper'],upper),twisted_energy_upper=ue))
# Quantized pump (single-rail). Exact Poisson truncation controls eta and c tails by P and Cauchy-Schwarz.
pumps=[]
for mu in [100,5000,11250,1e6]:
 lo=max(0,int(poisson.ppf(1e-13,mu))); hi=int(poisson.isf(1e-13,mu)); n=np.arange(lo,hi+1); p=poisson.pmf(n,mu); s=np.sin(np.pi/2*np.sqrt(n/mu)); eta=float(p@s**2); coh=float(p@(np.sqrt(n/mu)*s)); tail=float(poisson.cdf(lo-1,mu)+poisson.sf(hi,mu)); tail_c=math.sqrt(tail) # E[n/mu]=1
 e0=1-np.pi**2/(4*mu); c0=1-1/(2*mu)-np.pi**2/8*np.sqrt(3/mu**2+1/mu**3); fe=(1+eta+2*coh)/4
 assert eta+1e-8>=e0 and coh+1e-8>=c0
 pumps.append(dict(mean_pump_photons=mu,eta=eta,coherence=coh,entanglement_fidelity=fe,analytic_eta_lower=e0,analytic_coherence_lower=c0,analytic_FE_lower=(1+e0+2*c0)/4,poisson_omitted_mass=tail,coherence_tail_bound=tail_c))
# Single-port log sum rule: integrate exact rational reflection of direct converter, compare roots.
j=math.sqrt(10**2+5**2/2); roots_z=np.roots([1,0,j*j-a*a]); # (s+a)^2+j²-2a(s+a)=s²+j²-a²
roots_p=np.roots([1,2*a,a*a+j*j]); bound=2*np.pi*(2*a-2*sum(max(0,r.real) for r in roots_z));
def integrand(w):
 r=((1j*w)**2+j*j-a*a)/((1j*w+a)**2+j*j); return -2*np.log(abs(r))
intnum=2*quad(integrand,0,np.inf,points=None,epsabs=1e-7,limit=500)[0]
assert abs(intnum-bound)<1e-5
# Scalar EO overlap requirement (not a real mode solver): peak zpf field and effective volume.
fo=c/1550e-9; fm=5e9; fp=fo-fm; nopt=2.14; r33=30e-12; er=28.; j_hz=math.sqrt(10**2+5**2/2)*1e6; kap_i=2*np.pi*20e6*.01
materials=[]
for cold in [1e-9,1e-8,1e-7,1e-6]:
 gmin=j_hz*math.sqrt(h*fp*kap_i/cold); Ez=2*gmin/(fo*nopt*nopt*r33); V=hbar*2*np.pi*fm/(2*epsilon_0*er*Ez*Ez)
 materials.append(dict(cold_budget_W=cold,g0_min_Hz=gmin,required_peak_E_V_m=Ez,Veff_max_m3=V,Veff_max_um3=V*1e18))
pump_1khz=h*fp*kap_i*(j_hz/1e3)**2
out=dict(rational_minimax=dict(v_candidate=str(v0),x_interior=str(x1),F_lower_exact=str(L),F_upper_exact=str(U),eta_lower_exact=str(elo),eta_upper_exact=str(ehi),eta_lower_decimal=down(elo),eta_upper_decimal=up(ehi),gap=float(ehi-elo),g_MHz=g,noise_upper=nadd,reference_E1_fidelity_lower=fid,grid_intervals=4096),band_comparison=rows,capacity=dict(eta=e,N=N,n_env=nth,lower=lower,upper=upper,gap=upper-lower,finite_energy=cap),quantized_pump=pumps,log_sum=dict(numerical_integral_MHz=intnum,analytic_integral_MHz=bound),EO_scalar_overlap=dict(n=nopt,r33_m_per_V=r33,epsilon_relative=er,requirements=materials,absorbed_W_at_g0_1kHz=pump_1khz))
(P/'data/results_v3.json').write_text(json.dumps(out,indent=2,default=lambda x:x.tolist())+'\n')
w=np.linspace(-12,12,2001); x=(w/a)**2; u=1/float(v0); ep=float(eps); e3=z*z*u*u/((1+x)*((u+ep-x)**2+x*(1+ep)**2)); e2=z*z*4*a*a*j*j/((a*a+j*j-w*w)**2+4*a*a*w*w)
fig,ax=plt.subplots(figsize=(6.5,3.7),layout='constrained'); ax.plot(w,e3*100,label='V3 finite-loss three-mode minimax'); ax.plot(w,e2*100,label='V2 direct minimax'); ax.axvspan(-5,5,alpha=.12); ax.axhline(float(elo)*100,ls='--',label='V3 certified lower bound'); ax.set(xlabel='Detuning (MHz)',ylabel='External photon conversion (%)',ylim=(90,98.2)); ax.legend(fontsize=8,loc='lower center'); ax.grid(alpha=.25); fig.savefig(P/'figures/v3_minimax.pdf'); plt.close(fig)
print(json.dumps(out,indent=2,default=lambda x:x.tolist()))

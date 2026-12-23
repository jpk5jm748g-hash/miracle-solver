"""Reproduce numerical benchmarks and figures (Python 3; NumPy/SciPy/Matplotlib).
All dynamical rates are angular frequencies (rad/s); displayed frequencies in Hz.
No fitted experimental data. Assertions test identities numerically, not interval proofs.
"""
from pathlib import Path
import json, csv
import numpy as np
from scipy.constants import h,k,c
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.optimize import brentq
from scipy.integrate import quad, simpson
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, FancyArrowPatch
ROOT=Path(__file__).resolve().parents[1]
F=ROOT/'figures'; D=ROOT/'data'; F.mkdir(exist_ok=True); D.mkdir(exist_ok=True)
tw=2*np.pi
fm=5e9; fo=c/1550e-9; T=.1
kap=tw*20e6; gam=tw*1e3; z=.99; g=kap/(2*np.sqrt(2)); a=kap/2; b=gam/2
nb=1/np.expm1(h*fm/(k*T)); nm=nb
# order m,o,b; ports m-ext,m-int,o-ext,o-int,b
L=np.array([[np.sqrt(z*kap),np.sqrt((1-z)*kap),0,0,0], [0,0,np.sqrt(z*kap),np.sqrt((1-z)*kap),0],[0,0,0,0,np.sqrt(gam)]])
H=np.array([[0,0,g],[0,0,g],[g,g,0]],complex); A=L@L.T/2+1j*H
n=np.array([0,nm,0,0,nb]); I=np.eye(5); J=np.diag([1]*5+[-1]*5)
def passive(w):
 return I-L.T@np.linalg.solve(A-1j*w*np.eye(3),L)
def eta(w): return abs(passive(w)[2,0])**2
def closed(w):
 am=kap/2-1j*w; ab=gam/2-1j*w
 return (z*kap*g*g)**2/abs(am*(am*ab+2*g*g))**2
def metrics(w):
 s=passive(w); e=abs(s[2,0])**2; N=float(np.sum(abs(s[2,:])**2*n)); return e,N/e,N
# Full red-detuned quadratic model in pump frame (not a fit).
Hd=H+tw*fm*np.eye(3); B=H.copy(); K=L@L.T/2
Ad=np.block([[K+1j*Hd,1j*B],[-1j*B.conj(),K-1j*Hd.conj()]])
Ld=np.block([[L,np.zeros_like(L)],[np.zeros_like(L),L]])
def active(w): return np.eye(10)-Ld.T@np.linalg.solve(Ad-1j*w*np.eye(6),Ld)
def active_metrics(w):
 s=active(w); u=s[2,:5]; v=s[2,5:]; e=abs(u[0])**2; N=float(np.sum(abs(u)**2*n+abs(v)**2*(n+1))); return e,N/e,N,float(np.sum(abs(v)**2*(n+1)))
C=4*g*g/(kap*gam)
e0,na0,N0=metrics(0); e_int=4*C*C/(1+2*C)**2
assert abs(e0-z*z*e_int)<1e-13
assert abs(na0-((1-z)/z*nm+nb/(z*C)))<1e-13
w_half=brentq(lambda w:eta(w)-e0/2,0,10*kap); bw=2*w_half/tw
wgrid=np.linspace(-3*kap,3*kap,1201)
unit=max(np.linalg.norm(passive(w)@passive(w).conj().T-I,2) for w in wgrid)
analytic=max(abs(eta(w)-closed(w)) for w in wgrid)
active_j=max(np.linalg.norm(active(tw*fm+w)@J@active(tw*fm+w).conj().T-J,2) for w in wgrid[::4])
assert unit<1e-10 and analytic<1e-12 and active_j<1e-9
assert np.min(np.linalg.eigvals(Ad).real)>0
# H2 integral via observability Gramian (positive stable A).
Q=L[:,2:3]@L[:,2:3].T
W=solve_continuous_lyapunov(A.conj().T,Q)
area=float((L[:,0].T@W@L[:,0]).real)
assert np.linalg.norm(A.conj().T@W+W@A-Q)/kap<1e-12
assert e0*(2*w_half)/(4*np.pi)<=area<=z*z*kap*(1+1e-10)
# Direct EO optimum external rates and analytic bounds: independent spot checks.
for rr in [.01,.3,1,10,100]:
 r=np.sqrt(1+4*rr**2); x=y=r
 direct=16*rr**2*x*y/(((1+x)*(1+y)+4*rr**2)**2)
 assert abs(direct-(r-1)/(r+1))<1e-13
# Ideal third-order Butterworth (gamma=0, g=a/sqrt(2))
ideal=max(abs((a**6/abs((a-1j*w)*((a-1j*w)*(-1j*w)+a*a))**2)-1/(1+(w/a)**6)) for w in wgrid)
assert ideal<1e-12
# Direct-plus-mediated loop: exact center matching independent of mechanical loss.
# Sweep both symmetric and asymmetric endpoints, unequal escape fractions and couplings.
loop_error=0.; loop_unitarity=0.
for am,ao in [(a,a),(a,2*a),(a/3,2*a)]:
 for bb in [a*1e-6,a*.01,a,100*a]:
  for gm in [a*.1,a,a*3]:
   go=gm*np.sqrt(ao/am); jd=-1j*np.sqrt(am*ao)
   for zm,zo in [(1.,1.),(.99,.96)]:
    ll=np.array([[np.sqrt(2*am*zm),np.sqrt(2*am*(1-zm)),0,0,0],[0,0,np.sqrt(2*ao*zo),np.sqrt(2*ao*(1-zo)),0],[0,0,0,0,np.sqrt(2*bb)]])
    hh=np.array([[0,jd.conjugate(),gm],[jd,0,go],[gm,go,0]])
    ss=np.eye(5)-ll.T@np.linalg.solve(ll@ll.T/2+1j*hh,ll)
    loop_error=max(loop_error,abs(abs(ss[2,0])**2-zm*zo),abs(ss[2,4]),abs(ss[2,2]-(1-zo)))
    loop_unitarity=max(loop_unitarity,np.linalg.norm(ss@ss.conj().T-np.eye(5),2))
assert loop_error<1e-10 and loop_unitarity<1e-10
# channel fidelity and capacity bounds

def entropy(n): return (n+1)*np.log2(n+1)-n*np.log2(n) if n>0 else 0.
def bounds(e,N):
 if e<=0:return 0.,0.
 if e>=1: return np.inf,np.inf
 env=N/(1-e); lam=e/(1+N)
 return max(0.,np.log2(e/(1-e))-entropy(env)),max(0.,np.log2(lam/(1-lam)))
G=1+N0; lam=e0/G; env=N0/(1-e0)
F1=(lam+(1-lam)*(G-1))/G**2
Fe=(1/G+F1+2*np.sqrt(lam)/G**1.5)/4
r=.5; aa=np.cosh(2*r)/2; bb=e0*aa+(1-e0)/2+N0; cc=np.sqrt(e0)*np.sinh(2*r)/2
nu=(aa+bb-np.sqrt((aa-bb)**2+4*cc**2))/2
lo,hi=bounds(e0,N0)
rate_lo=quad(lambda x:bounds(*[metrics(x*a)[i] for i in (0,2)])[0],0,5,epsabs=1e-7,limit=200)[0]*a/np.pi
rate_hi=quad(lambda x:bounds(*[metrics(x*a)[i] for i in (0,2)])[1],0,5,epsabs=1e-7,limit=200)[0]*a/np.pi
# At |x|>=5, eta below 1/2 by monotonicity (all polynomial coefficients nonnegative).
assert eta(5*a)<.5
# Conservative independent tolerance box, RWA only.
cl=C*.99**2/(1.01*1.05); ch=C*1.01**2/(.99*.95); zl=.985
emin=zl**2*4*cl**2/(1+2*ch)**2
# sharper: min eta over rectangle occurs at a corner (unimodal in either argument).
emin_corner=zl**2*min(4*x*y/(1+x+y)**2 for x in [cl,ch] for y in [cl,ch]); nmax=(1-zl)/zl*nm+nb/(zl*cl)
# full model comparison at pump-sideband frequency, not a Gaussian attenuator certificate
act=active_metrics(tw*fm)
# RWA pump-mode resonant drive example
pnum=(g/(tw*100e3))**2; pp=h*(fo-fm)*pnum*kap/(4*z); pabs=h*(fo-fm)*pnum*(1-z)*kap
# design starting geometries
R=50e-6; ng=2.2; fsr=c/(2*np.pi*R*ng); cap=100e-15; induct=1/((tw*fm)**2*cap)
# Single-excitation independent evolution, check conservation with integrated lost flux.
t=np.linspace(0,30/a,4001); u=np.array([expm(-A*tt)@np.array([1,0,0]) for tt in t]); pop=np.sum(abs(u)**2,axis=1)
flux=np.sum(abs(u@L)**2,axis=1); integ=simpson(flux,x=t)
assert abs(pop[-1]+integ-1)<1e-8
out=dict(f_m_Hz=fm,f_o_Hz=fo,T_K=T,kappa_Hz=kap/tw,gamma_Hz=gam/tw,G_Hz=g/tw,cooperativity=C,escape=z,bath_occupation=nb,internal_eta=e_int,external_eta=e0,bandwidth_Hz=bw,eta_bandwidth_Hz=e0*bw,input_added_noise=na0,output_noise=N0,thermal_env=env,one_photon_fidelity=F1,qubit_entanglement_fidelity=Fe,TMSV_r=r,TMSV_PT_min=nu,capacity_lower_bits_per_mode=lo,capacity_upper_bits_per_mode=hi,independent_frequency_rate_lower_qps=rate_lo,independent_frequency_rate_upper_sum_qps=rate_hi,H2_area_Hz=area,unitarity_residual=unit,formula_residual=analytic,Bogoliubov_J_residual=active_j,active_min_decay_Hz=float(np.min(np.linalg.eigvals(Ad).real)/tw),active_conversion=act[0],active_input_noise=act[1],active_output_noise=act[2],active_spontaneous_and_stimulated_conjugate_noise=act[3],ideal_filter_error=ideal,loop_center_max_error=loop_error,loop_unitarity_residual=loop_unitarity,loop_direct_coupling_Hz=a/tw,loop_ideal_terminal_eta=1.0,loop_nominal_terminal_eta=z*z,loop_nominal_input_noise=(1-z)/z*nm,tolerance_eta_conservative=emin,tolerance_eta_corner=emin_corner,tolerance_noise_upper=nmax,pump_photons=pnum,pump_at_chip_W=pp,pump_intrinsic_loss_W=pabs,ring_radius_m=R,ring_FSR_Hz=fsr,LC_C_F=cap,LC_L_H=induct,one_excitation_ledger_error=abs(pop[-1]+integ-1))
(D/'results.json').write_text(json.dumps(out,indent=2)+'\n')
with (D/'spectrum.csv').open('w') as f:
 wr=csv.writer(f); wr.writerow(['offset_Hz','eta','input_added_noise','output_noise','capacity_lower','capacity_upper']);
 for w in wgrid:
  e,na,N=metrics(w); wr.writerow([w/tw,e,na,N,*bounds(e,N)])
plt.rcParams.update({'font.size':10,'axes.grid':True,'grid.alpha':.22,'figure.dpi':150})
fig,ax=plt.subplots(2,1,figsize=(6.6,5.5),sharex=True,layout='constrained'); x=wgrid/tw/1e6
es=np.array([metrics(w) for w in wgrid]); ax[0].plot(x,es[:,0],label='Full passive model',lw=2); ax[0].plot(x,z*z/(1+(wgrid/a)**6),'--',label='Lossless-mediator filter'); ax[0].axhline(e0/2,color='0.5',ls=':'); ax[0].set_ylabel('Photon efficiency'); ax[0].legend(); ax[1].semilogy(x,es[:,1],label='Input-referred noise'); ax[1].semilogy(x,es[:,2],label='Output noise'); ax[1].set_xlabel('Detuning (MHz)'); ax[1].set_ylabel('Noise photons / mode'); ax[1].legend(); fig.savefig(F/'spectrum.pdf'); plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,3.4),layout='constrained'); x=np.linspace(.001,.999,600); tot=2*C; cm=x*tot; co=(1-x)*tot; e=z*z*4*cm*co/(1+tot)**2; noise=(1-z)/z*nm+nb/(z*cm); ax.plot(x,e,lw=2,label='External efficiency'); ax.set_xlabel('Microwave fraction of total cooperativity'); ax.set_ylabel('Efficiency'); ax2=ax.twinx(); ax2.semilogy(x,noise,'C1',label='Input-referred noise'); ax2.set_ylabel('Noise photons'); ax2.grid(False); ax.axvline(.5,ls=':',color='.3'); ax.legend(loc='upper left'); ax2.legend(loc='upper right'); fig.savefig(F/'tradeoff.pdf'); plt.close(fig)
# Editable vector design schematic, dimensioned illustrative layout, not a mask.
fig,ax=plt.subplots(figsize=(7.1,4.4),layout='constrained'); ax.set_xlim(0,12);ax.set_ylim(0,7);ax.set_aspect('equal');ax.axis('off')
ax.add_patch(Rectangle((.25,.45),11.5,6.05,fc='#f4f6f8',ec='#8293a1',lw=1.2)); ax.text(.5,6.15,'Cryogenic chip + optical coupling plane',fontsize=11,weight='bold')
# microwave LC and piezo region
ax.add_patch(Rectangle((1.0,2.3),2.3,2.5,fc='white',ec='#364f6b',lw=1.6)); ax.text(2.15,4.35,'5 GHz LC',ha='center',weight='bold'); ax.text(2.15,3.7,'C = 100 fF\nL = 10.13 nH',ha='center',va='center'); ax.plot([.35,1],[3.3,3.3],lw=2,color='#364f6b'); ax.text(.5,2.85,'50 $\\Omega$',fontsize=8)
ax.add_patch(Rectangle((4.05,2.85),2.0,1.4,fc='#ffe3b4',ec='#8a5b21',lw=1.5)); ax.text(5.05,3.55,'5 GHz\npiezo / phonon',ha='center',va='center',fontsize=9)
ax.add_patch(FancyArrowPatch((3.3,3.55),(4.05,3.55),arrowstyle='<->',mutation_scale=12,color='#364f6b')); ax.text(3.68,3.86,'$G_m$',ha='center',fontsize=9)
for center in [(7.7,3.55),(9.4,3.55)]:
 ax.add_patch(Circle(center,.78,fill=False,ec='#007f83',lw=4)); ax.add_patch(Circle(center,.58,fill=False,ec='#007f83',lw=.7));
ax.add_patch(FancyArrowPatch((6.05,3.55),(6.88,3.55),arrowstyle='<->',mutation_scale=12,color='#8a5b21')); ax.text(6.47,3.86,'$G_o$',ha='center',fontsize=9)
ax.text(8.55,4.65,'Coupled optical rings',ha='center',weight='bold');ax.text(8.55,2.45,'R = 50 $\\mu$m; doublet 5 GHz',ha='center',fontsize=9);ax.plot([6.5,11.4],[5.05,5.05],color='#007f83',lw=2);ax.text(6.55,5.37,'Pump in',fontsize=9);ax.text(10.1,5.37,'Optical out',fontsize=9);ax.plot([7.7,7.7],[4.35,5.05],ls=':',color='#007f83');ax.plot([9.4,9.4],[4.35,5.05],ls=':',color='#007f83')
ax.text(.55,.82,'Plan view, not to scale. Couplings and gaps require Maxwell / elastic eigenmode extraction.',fontsize=8.5);fig.savefig(F/'resonator_design.pdf');fig.savefig(F/'resonator_design.svg');plt.close(fig)
print(json.dumps(out,indent=2))

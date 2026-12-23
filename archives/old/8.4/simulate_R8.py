"""Exact finite directed passive scattering network, not a full-vector Maxwell chip solver.
All phases and loss are explicit; external solver calibration is loaded from modes_R8.json.
"""
import numpy as np, json, csv, math, sys, argparse
from pathlib import Path
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve
from numpy.linalg import eigvalsh
parser=argparse.ArgumentParser();parser.add_argument('--gap',type=float);parser.add_argument('--screen',action='store_true');args=parser.parse_args()
p=Path(__file__).parent; D=json.loads((p/'design_R8.json').read_text()); c=299792.458
N=D['nx']; M=D['ny']; nsite=N*M; m=D['site_longitudinal_order']; R=D['bend_radius_um']; lam=D['wavelength_um']; ng=D['nominal_group_index']; width=D['core_width_um']; rng=np.random.default_rng(D['disorder']['seed'])
modefile=p/'modes_R8.json'; calibrated=modefile.exists()
if calibrated:
 rows=json.loads(modefile.read_text()); high=max(r['resolution'] for r in rows); cand=[r for r in rows if r['resolution']==high]
else:
 # Explicit fallback, not a solver output. Used only if external solve unavailable.
 cand=[dict(resolution=0,gap_um=g,neff_mean=2.42,kappa_rad_per_um=k) for g,k in zip([.2,.3,.4],[.065,.039,.022])]
for r in cand:
 r['Lsite_um']=m*lam/r['neff_mean']; r['straight_um']=(r['Lsite_um']-2*np.pi*R)/4; r['K']=np.sin(r['kappa_rad_per_um']*r['straight_um'])**2
valid=[r for r in cand if .03<=r['K']<=.35]; chosen=min(valid or cand,key=lambda r:abs(r['K']-.12)) if args.gap is None else min(cand,key=lambda r:abs(r['gap_um']-args.gap)); ne=chosen['neff_mean']; ls=chosen['Lsite_um']; lg=lam/ne; ll=(m+.5)*lg; straight=chosen['straight_um']; g=chosen['gap_um']; theta=chosen['kappa_rad_per_um']*straight; fsr=c/(ng*ls); pitch=2*(2*R+straight+width+g)
# Site ring coupler order E,N,W,S. Link opposite circulation; horizontal left->right upper arc.
def sidx(x,y,d): return 4*(y*N+x)+d
links=[]
for y in range(M):
 for x in range(N):
  if x+1<N:links.append((sidx(x,y,0),sidx(x+1,y,2),((y%4+2)%4-2)*np.pi/2,x,y,'H'))
  if y+1<M:links.append((sidx(x,y,1),sidx(x,y+1,3),0.,x,y,'V'))
nlink=len(links); n=4*nsite+2*nlink; port=[sidx(0,0,2),sidx(N-1,0,0)]
# P has exactly one incoming segment from each outgoing internal node.
src=[]; dst=[]; plen=[]; pphase=[]; psite=[]; plink=[]
for i in range(nsite):
 for k in range(4):
  src.append(4*i+k);dst.append(4*i+(k+1)%4);plen.append(ls/4);pphase.append(2*np.pi*m/4);psite.append(i);plink.append(-1)
for j,(_,_,ph,*_) in enumerate(links):
 q=4*nsite+2*j;delta=ph/(2*np.pi)*lg
 for a,b,l,phase in [(q,q+1,ll/2+delta,np.pi*(m+.5)+ph),(q+1,q,ll/2-delta,np.pi*(m+.5)-ph)]:
  src.append(a);dst.append(b);plen.append(l);pphase.append(phase);psite.append(-1);plink.append(j)
src=np.array(src);dst=np.array(dst);plen=np.array(plen);pphase=np.array(pphase);psite=np.array(psite);plink=np.array(plink)
# Incoming phase of each ring node, with all unconnected ring sites straight-through.
sp=np.maximum(psite,0);lp=np.maximum(plink,0)

def solve(fGHz,loss, busK, site_error=None,link_error=None,coupler_error=None,flip=False):
 if site_error is None:site_error=np.zeros(nsite)
 if link_error is None:link_error=np.zeros(nlink)
 if coupler_error is None:coupler_error=np.zeros(2*nlink)
 ph=pphase +2*np.pi*fGHz*ng*plen/c+np.where(psite>=0,site_error[sp]/4,link_error[lp]/2)
 P=coo_matrix((10**(-loss*plen/(20*1e4))*np.exp(1j*ph),(dst,src)),shape=(n,n)).tocsc()
 # Cii and input couplings from reciprocal, symmetric local unitary 2x2 directional couplers.
 diag=np.ones(n,dtype=complex); ii=[];jj=[];vv=[]; ext=np.zeros((n,2),complex); ee=np.zeros((2,2),complex)
 for j,(a,b,*_) in enumerate(links):
  for z,site in enumerate([a,b]):
   k=4*nsite+2*j+z; th=theta*(1+coupler_error[2*j+z]); r=np.cos(th); t=1j*np.sin(th);diag[site]=diag[k]=r;ii.extend([site,k]);jj.extend([k,site]);vv.extend([t,t])
 for j,a in enumerate(port):
  th=np.arcsin(np.sqrt(busK));diag[a]=np.cos(th);ee[j,j]=np.cos(th);ext[a,j]=1j*np.sin(th)
 C=coo_matrix((np.r_[diag,vv],(np.r_[np.arange(n),ii],np.r_[np.arange(n),jj])),shape=(n,n)).tocsc()
 A=eye(n,format='csc')-C@P
 b=spsolve(A,ext); a=P@b; S=ee+ext.T@a
 res=np.linalg.norm(A@b-ext)
 # power lost in all directed internal propagation segments
 lost=np.sum((1-10**(-loss*plen/(10*1e4)))[:,None]*abs(b[src,:])**2,axis=0)
 err=np.max(abs(np.sum(abs(S)**2,axis=0)+lost-1))
 # site integrated intensity, used only as ring-network edge diagnostic
 powers=np.sum(abs(b[:4*nsite,0].reshape(nsite,4))**2,axis=1).reshape(M,N)
 edge=np.ones((M,N),bool);edge[1:-1,1:-1]=False
 return S,powers,float(err),float(res),float(powers[edge].sum()/max(powers.sum(),1e-30))

# Hofstadter reduced model (not an invariant certification of exact network).
def hof(kx,ky):
 h=np.diag(2*np.cos(kx+2*np.pi*np.arange(4)*.25)).astype(complex)
 for j in range(3):h[j,j+1]=h[j+1,j]=1
 h[3,0]=np.exp(1j*ky);h[0,3]=np.exp(-1j*ky)
 return h
q=61; V=np.empty((q,q,4),complex);eigen=np.empty((q,q,4));
for i in range(q):
 for j in range(q):
  e,v=np.linalg.eigh(hof(2*np.pi*i/q,2*np.pi*j/q));V[i,j]=v[:,0];eigen[i,j]=e
u=np.sum(V.conj()*np.roll(V,-1,axis=0),axis=-1);v=np.sum(V.conj()*np.roll(V,-1,axis=1),axis=-1);u/=abs(u);v/=abs(v)
chern=float(np.angle(u*np.roll(v,-1,axis=0)*np.roll(u,-1,axis=1).conj()*v.conj()).sum()/(2*np.pi))
# Sweep the frequency near site resonance, in units of estimated FSR, and three physical bus-gap candidates.
# Optimize three adjacent frequency samples in the nominal lossy model; preserve all data and test independent disorder.
freq=np.linspace(-.18*fsr,.18*fsr,481); busKs=[float(np.sin(r['kappa_rad_per_um']*straight)**2) for r in cand];loss=2.; records=[]; best=None; maxbalance=0;maxres=0;maxunit=0;minpass=0
for K in busKs:
 a=[]
 for f in freq:
  S,pow,bal,res,edge=solve(f,loss,K);a.append((f,abs(S[1,0])**2,abs(S[0,0])**2,edge));maxbalance=max(maxbalance,bal);maxres=max(maxres,res);minpass=min(minpass,float(eigvalsh(np.eye(2)-S.conj().T@S)[0]))
 a=np.array(a);records.extend([[K,*r] for r in a]);
 # Require edge localization >=0.70 at all three adjacent samples to prevent selecting a bulk resonance.
 for i in range(1,len(a)-1):
  window=a[i-1:i+2];score=window[:,1].min()
  if window[:,3].min()>=.70 and (best is None or score>best[0]):best=(float(score),K,float(a[i,0]),i)
if best is None:
 # No edge-qualified point -> record failure, choose best throughput diagnostic only.
 best=max((min([r[2] for r in records if r[0]==K and abs(r[1]-f)<1e-8]),K,f,0) for K in busKs for f in freq)
 qualified=False
else: qualified=True
_,K,f0,ind=best
S,power,bal,res,edge=solve(f0,loss,K)
if args.screen:
 result=dict(internal_gap_um=g,bus_gap_um=min(cand,key=lambda r:abs(float(np.sin(r['kappa_rad_per_um']*straight)**2)-K))['gap_um'],K=K,center_GHz=f0,qualified=qualified,score=best[0],eta=float(abs(S[1,0])**2),edge_fraction=edge,loss=float(1-np.sum(abs(S[:,0])**2)),internal_K=float(chosen['K']))
 (p/f'screen_{g:.1f}_R8.json').write_text(json.dumps(result,indent=2));
 with (p/f'screen_{g:.1f}_R8.csv').open('w') as h:
  w=csv.writer(h);w.writerow(['bus_K','offset_GHz','cross_power','through_power','edge_fraction']);w.writerows(records)
 print(json.dumps(result),flush=True);sys.exit(0)
# lossless network unitarity at 81 non-identical sample frequencies, plus power balance in all sweeps
for f in np.linspace(-.17*fsr,.17*fsr,81):
 S0,_,b0,r0,_=solve(f,0,K);maxunit=max(maxunit,float(np.linalg.norm(S0.conj().T@S0-np.eye(2),2)));maxbalance=max(maxbalance,b0);maxres=max(maxres,r0)
assert maxunit<1e-8 and maxbalance<1e-8 and minpass>-1e-8
# Fixed design loss sweep + contiguous 3 dB bandwidth on dense frequency grid near selected point.
flocal=np.linspace(f0-5,f0+5,401);sweep=[];samps=[]
for l in D['power_attenuation_cases_db_cm']:
 for f in flocal:
  Ss,_,bb,rr,ee=solve(f,l,K);sweep.append([l,f,abs(Ss[1,0])**2,ee]);maxbalance=max(maxbalance,bb)
 s0,_,bb,rr,ee=solve(f0,l,K);samps.append(dict(loss_db_cm=l,eta=float(abs(s0[1,0])**2),edge_fraction=ee))
nom=np.array([r for r in sweep if r[0]==2]);eta=float(abs(S[1,0])**2);i=200;left=right=i
while left>0 and nom[left-1,2]>=eta/2:left-=1
while right<len(nom)-1 and nom[right+1,2]>=eta/2:right+=1
bw=float(nom[right,1]-nom[left,1]);
# Two independently perturbed rails; worst conditional phase alignment fixed at nominal.
# Use Gaussian intensity spectrum at RMS 0.10 GHz, evaluate diagonal rail channel with frequency tracing.
# 21-node Gauss-Hermite quadrature, numerical not rigorous integration.
from numpy.polynomial.hermite import hermgauss
xs,ws=hermgauss(21);ws=ws/np.sqrt(np.pi); offs=np.sqrt(2)*.10*xs
results=[]; mc=[]
for sig in D['disorder']['site_phase_rms_rad']:
 vals=[]
 for trial in range(D['disorder']['samples']):
  rails=[]
  for r in range(2):
   se=rng.normal(0,sig,nsite);le=rng.normal(0,.02,nlink);ce=rng.normal(0,.03,2*nlink)
   rails.append(np.array([solve(f0+df,loss,K,se,le,ce)[0][1,0] for df in offs]))
  a,b=rails; A=float(ws@abs(a)**2);B=float(ws@abs(b)**2); C=complex(ws@(a*b.conj()));
  # Reference-inclusive worst state fidelity = min_{p in [0,1]} p^2 A+(1-p)^2B+2p(1-p) Re C
  d=A+B-2*C.real; x=np.clip((B-C.real)/d,0,1) if d>1e-14 else 0.;F=float(x*x*A+(1-x)**2*B+2*x*(1-x)*C.real)
  P=min(A,B); V=abs(C)/np.sqrt(max(A*B,1e-60));vals.append([P,F,V]);mc.append([sig,trial,P,F,V])
 vals=np.array(vals);results.append(dict(site_phase_sigma=sig,samples=len(vals),survival_min=float(vals[:,0].min()),survival_p05=float(np.quantile(vals[:,0],.05)),survival_median=float(np.median(vals[:,0])),fidelity_min=float(vals[:,1].min()),fidelity_p05=float(np.quantile(vals[:,1],.05)),fidelity_median=float(np.median(vals[:,1])),coherence_median=float(np.median(vals[:,2]))))
# Exact circuit assumptions: no input/output couplers or detectors included in cross-port probability.
H=D['heater'];v=H['supply_v'];rh=H['resistance_ohm'];rs=H['series_ohm'];Vh=v*rh/(rh+rs);pmax=Vh**2/rh; phmax=np.pi*pmax/H['phase_pi_power_w']; maxphaseLSB=np.pi/H['phase_pi_power_w']*(2*v*rh/(rh+rs)**2)*v/(2**H['dac_bits']-1)
# Circuit node count: two heaters per link and one per site.
summary=dict(scope='finite passive ring scattering model; assumed loss and group index; not full chip Maxwell/PDK',mode_calibration=calibrated,coupler_candidates=cand,chosen=chosen,nsite=nsite,nlink=nlink,n_internal=n,pitch_um=pitch,lambda_g_um=lg,Lsite_um=ls,Llink_um=ll,straight_um=straight,FSR_GHz=fsr,weak_coupling_model_chern=chern,weak_coupling_first_gap=float(eigen[:,:,1].min()-eigen[:,:,0].max()),network=dict(edge_qualified=qualified,optimized_bus_power=K,bus_gap_um=min(cand,key=lambda r:abs(float(np.sin(r['kappa_rad_per_um']*straight)**2)-K))['gap_um'],center_offset_GHz=f0,eta=eta,edge_fraction=edge,through=float(abs(S[0,0])**2),loss=float(1-np.sum(abs(S[:,0])**2)),sample_window_min=best[0],bandwidth_3db_sample_lower_GHz=bw,bandwidth_censored=left==0 or right==len(nom)-1,max_lossless_unitarity_residual=maxunit,max_power_balance_residual=maxbalance,max_linear_solve_residual=maxres,min_passivity_eigenvalue=minpass),loss_sweep=samps,monte_carlo=results,heater=dict(voltage_heater_v=Vh,power_heater_w=pmax,supply_power_per_channel_w=v*v/(rh+rs),phase_range_rad=phmax,max_phase_lsb_rad=maxphaseLSB,thermal_tau_s=H['thermal_resistance_k_w']*H['thermal_capacitance_j_k'],one_rail_max_supply_power_w=H['channels_per_rail']*v*v/(rh+rs),dual_rail_max_supply_power_w=2*H['channels_per_rail']*v*v/(rh+rs)),layout_note='Mask is design draft: effective index from straight pair mean; bend/coupler common phase, tapers, backscattering and substrate need calibration')
(p/'simulation_R8.json').write_text(json.dumps(summary,indent=2)+'\n');np.savez_compressed(p/'fields_R8.npz',site_power=power,frequencies=freq)
for name,head,arr in [('sweep_R8.csv',['bus_K','offset_GHz','cross_power','through_power','edge_fraction'],records),('loss_sweep_R8.csv',['loss_dB_cm','offset_GHz','cross_power','edge_fraction'],sweep),('disorder_R8.csv',['site_phase_sigma','trial','survival_min','fidelity_min','coherence'],mc)]:
 with (p/name).open('w') as h:w=csv.writer(h);w.writerow(head);w.writerows(arr)
print(json.dumps(summary,indent=2),flush=True)

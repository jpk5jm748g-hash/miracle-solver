"""Exact finite directed passive scattering network, not a full-vector Maxwell chip solver.
All phases and loss are explicit; external solver calibration is loaded from modes_R8.json.
"""
import numpy as np, json, csv, math, sys, argparse
from pathlib import Path
from scipy.sparse import coo_matrix, eye
from scipy.sparse.linalg import spsolve
from numpy.linalg import eigvalsh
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
valid=[r for r in cand if .03<=r['K']<=.35]; selected=json.loads((p/'design_screen_R8.json').read_text())['selected']['internal_gap_um']; chosen=min(cand,key=lambda r:abs(r['gap_um']-selected)); ne=chosen['neff_mean']; ls=chosen['Lsite_um']; lg=lam/ne; ll=(m+.5)*lg; straight=chosen['straight_um']; g=chosen['gap_um']; theta=chosen['kappa_rad_per_um']*straight; fsr=c/(ng*ls); pitch=2*(2*R+straight+width+g)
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

def solve(fGHz,loss, busK, site_error=None,link_error=None,coupler_error=None,segment_phase_error=None):
 if site_error is None:site_error=np.zeros(nsite)
 if link_error is None:link_error=np.zeros(nlink)
 if coupler_error is None:coupler_error=np.zeros(2*nlink)
 ph=pphase +2*np.pi*fGHz*ng*plen/c+np.where(psite>=0,site_error[sp]/4,link_error[lp]/2)
 if segment_phase_error is not None: ph=ph+np.asarray(segment_phase_error)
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


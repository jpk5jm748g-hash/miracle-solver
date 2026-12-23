"""Reduced axisymmetric numerical screening; not a fabrication certificate."""
import json, numpy as np
from pathlib import Path
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
import fields_v10 as f
P=Path(__file__).resolve().parents[1]; D=json.loads((P/'data/design_v11.json').read_text()); g=D['geometry_um']; o=D['operation']; m=D['materials']; f.geo=g;f.mat=m;f.op=o;f.R=g['ring_radius'];f.w=g['ring_width'];f.t=g['LN_thickness'];f.s=g['oxide_top'];f.ew=g['electrode_width'];f.met=g['metal_thickness'];f.fm=o['f_m_Hz'];f.fo=299792458/o['lambda_o_m']
def heat(dx,pad,kv,Bv):
 r,z,dr,dz,vol,core=f.grid(dx,pad,-f.t/2-g['oxide_bottom'],f.t/2+f.s+f.met)
 nz,nr=r.shape;via=(r-f.R>=g['inner_via_offset_min'])&(r-f.R<=g['inner_via_offset_max'])&(z<-f.t/2)
 K=np.where(core,o['k_LN_T3_W_m_K4'],o['k_oxide_T3_W_m_K4'])/4;K=np.where(via,kv/4,K)
 A,*_=f.conductance(r,dr,dz,K,K);B=np.where(via[0,:],Bv,o['B_W_m2_K4']);area=2*np.pi*r[0,:]*dr*1e-12;gb=area/(1/B+dz*1e-6/(2*K[0,:]));dg=np.zeros(r.size);dg[:nr]=gb;A=A+diags(dg);src=np.zeros(r.shape);src[core]=.5*vol[core]/vol[core].sum();src=src.ravel();u=spsolve(A,src);R=float(u.max());
 assert np.all(u>=0) and abs(np.dot(gb,u[:nr])-.5)<1e-8
 return dict(dx_um=dx,pad_um=pad,k3_via=kv,B_via=Bv,R4_K4_W=R,P_limit_W=(o['T_limit_K']**4-o['bath_K']**4)/R,heat_balance_residual=abs(np.dot(gb,u[:nr])-.5)/.5,relative_equation_residual=float(np.linalg.norm(A@u-src,1)/.5)),(r,z,u.reshape(r.shape))
if __name__=='__main__':
 es=[];hs=[]
 for dx,pad in [(.1,4),(.05,4),(.05,5)]:
  e,ef=f.electro(dx,pad);es.append(e);print('ELECTRO',e,flush=True)
 for kv in o['via_k3_sweep']:
  for B in o['via_B_sweep']:
   q,th=heat(.1,8,kv,B);hs.append(q);print('HEAT',q,flush=True)
 for dx in [.05,.025]:
  for kv,B in [(.1,1e6),(100.,1e8)]:
   q,th=heat(dx,8,kv,B);hs.append(q);print('REFINEMENT',q,flush=True)
 (P/'data/fields_v11.json').write_text(json.dumps({'electrostatic':es,'thermal':hs,'scope':'axisymmetric finite volume; scalar optical overlap; hypothetical vias'},indent=2))
 import matplotlib.pyplot as plt
 fig,axs=plt.subplots(1,2,figsize=(9,3.6),constrained_layout=True);r,z,_,Ez,psi=ef
 im=axs[0].pcolormesh(r-f.R,z,abs(Ez),shading='auto',rasterized=True);fig.colorbar(im,ax=axs[0],label='V/m');axs[0].set_title('Zero-point axial field (scalar RF)');r,z,u=th;im=axs[1].pcolormesh(r-f.R,z,1000*(o['bath_K']**4+hs[-1]['P_limit_W']*u)**.25,shading='auto',rasterized=True);fig.colorbar(im,ax=axs[1],label='mK');axs[1].set_title('Hypothetical best via, 100 mK peak');
 for ax in axs:ax.set_xlabel('radial offset (um)');ax.set_ylabel('z (um)')
 fig.savefig(P/'figures/fields_v11.pdf');plt.close(fig)

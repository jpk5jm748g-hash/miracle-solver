"""3D quasi-static active-pad fixture; grounded closed outer boundary, dielectric slab.
Finite-difference conductance energy on grid. Not a full-wave chip or fabrication-qualified extraction.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, json, csv, time
from pathlib import Path
P=Path(__file__).resolve().parent;eps0=8.8541878128e-12
# all coordinates micrometers; pads ordered source, bus, battery.
def run(h,ext=0):
 lo=np.array([-ext,-ext,0]);hi=np.array([336+ext,144+ext,24+ext]);n=((hi-lo)/h).astype(int)+1
 assert np.all((hi-lo)%h==0)
 shape=tuple(n);axes=[np.linspace(lo[i],hi[i],n[i]) for i in range(3)];x,y,z=np.meshgrid(*axes,indexing='ij',sparse=True)
 idx=np.arange(np.prod(n),dtype=np.int32).reshape(shape);lab=np.full(shape,-1,dtype=np.int8)
 lab[0,:,:]=lab[-1,:,:]=0;lab[:,0,:]=lab[:,-1,:]=0;lab[:,:,0]=lab[:,:,-1]=0
 # coplanar thin conductor patches at z=4; source-bus-battery
 for j,c in enumerate([72,168,264],1):
  mask=(abs(x-c)<=40)&(abs(y-72)<=40)&(z==4)
  lab[mask]=j
 # weighted graph Laplacian: epsilon_r at link midpoint; horizontal interface average.
 edge_i=[];edge_j=[];weights=[]
 for a in range(3):
  u=[slice(None)]*3;v=[slice(None)]*3;u[a]=slice(0,-1);v[a]=slice(1,None);u=tuple(u);v=tuple(v)
  zz=np.broadcast_to(z,shape);mid=(zz[u]+zz[v])/2
  er=np.where(mid<4,3.9,np.where(mid>4,1.,2.45));w=(er*h).ravel()
  edge_i.append(idx[u].ravel());edge_j.append(idx[v].ravel());weights.append(w)
 i=np.concatenate(edge_i);j=np.concatenate(edge_j);w=np.concatenate(weights)
 K=sp.coo_matrix((np.r_[w,w,-w,-w],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(idx.size,idx.size)).tocsr()
 flat=lab.ravel();free=np.flatnonzero(flat<0);fixed=np.flatnonzero(flat>=0);A=K[free][:,free].tocsr();B=K[free][:,fixed];M=sp.diags(1/A.diagonal());V=np.zeros((idx.size,3));info=[]
 # dimensionless grid conductance in micrometer units; lambda lower bound by all exterior Dirichlet box
 lam=h*sum(4*np.sin(np.pi/(2*(nn-1)))**2 for nn in n)
 residuals=[]
 for p in range(3):
  V[flat==p+1,p]=1;rhs=-B@V[fixed,p];iters=[0]
  def cb(u):iters[0]+=1
  vv,flag=spla.cg(A,rhs,rtol=2e-11,atol=0,M=M,maxiter=3000,callback=cb);assert flag==0
  V[free,p]=vv;res=np.linalg.norm(A@vv-rhs);residuals.append(res);info.append(dict(iterations=iters[0],residual=res,relative_residual=res/np.linalg.norm(rhs)))
 C=V.T@(K@V)*eps0*1e-6*1e15 # fF
 Ccharge=np.array([(K@V)[flat==p+1].sum(axis=0) for p in range(3)])*eps0*1e-6*1e15
 # exact discrete minimizer energy difference PSD and bounded via residual Gram / lambda
 discr_err=np.sum(np.array(residuals)**2)/lam*eps0*1e-6*1e15
 assert np.linalg.eigvalsh(C).min()>0 and np.max(C-np.diag(np.diag(C)))<1e-7
 assert np.max(abs(C-Ccharge))<1e-6
 # harmonic small-coupling estimate for nominal 5 GHz nodes, not nonlinear extraction
 ci=np.linalg.inv(C);g=5e3/2*ci/np.sqrt(np.outer(np.diag(ci),np.diag(ci)))
 return dict(grid_um=h,extension_um=ext,shape=n.tolist(),nodes=int(idx.size),free=int(len(free)),C_fF=C.tolist(),eigenvalues_fF=np.linalg.eigvalsh(C).tolist(),charge_energy_discrepancy_fF=float(np.max(abs(C-Ccharge))),discrete_algebra_error_estimate_fF=float(discr_err),convergence=info,approx_coupling_MHz=g.tolist())
r=[]
for h,ext in [(4,0),(2,0),(2,16)]:
 t=time.monotonic();q=run(h,ext);r.append(q);print(json.dumps(q,indent=2),flush=True);print('elapsed',time.monotonic()-t,flush=True)
(P/'electrostatic_r09.json').write_text(json.dumps(r,indent=2)+'\n')

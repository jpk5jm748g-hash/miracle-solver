from simulate import *
from scipy.linalg import eigh
# Opposite-spin ordered product basis. Spatial swap separates singlets and triplets.
# Coulomb in the same softened, homogeneous dielectric model as run_model.py.
def ci(st,b,n=12):
 X,Y,F,K,dx,dy=st; nx,ny=X.shape; pot=-1000*(D['plunger_V']*(F[0]+F[2])+b*F[1]); H=K+sparse.diags(pot)
 ev,w=eigsh(H,k=n,sigma=pot.min()-1,which='LM',tol=1e-10,v0=np.cos(np.arange(len(pot))*.7)); order=np.argsort(ev);ev=ev[order];w=w[:,order]
 xx=np.arange(-nx+1,nx)*dx; yy=np.arange(-ny+1,ny)*dy;kern=C0/np.sqrt(xx[:,None]**2+yy[None,:]**2+D['coulomb_softening_nm']**2)
 pairs=[(a,c) for a in range(n) for c in range(a,n)]; inds={p:i for i,p in enumerate(pairs)}; rho=np.array([w[:,a]*w[:,c] for a,c in pairs]); conv=np.array([fftconvolve(r.reshape(nx,ny),kern,mode='same').ravel() for r in rho]); cmat=rho@conv.T; ip=np.array([[inds[tuple(sorted((a,c)))] for c in range(n)] for a in range(n)]); out=[]
 for m in [2,4,6,8,10,12,16,20,24]:
  if m>n:break
  c=cmat[ip[:m,:m][:,None,:,None],ip[:m,:m][None,:,None,:]].reshape(m*m,m*m); HH=c+np.diag((ev[:m,None]+ev[None,:m]).ravel())
  ps=[];pt=[]
  for a in range(m):
   for b0 in range(a,m):
    u=np.zeros(m*m);u[a*m+b0]=1
    if a==b0:ps.append(u)
    else:
     u[b0*m+a]=1;ps.append(u/np.sqrt(2));v=u.copy();v[b0*m+a]=-1;pt.append(v/np.sqrt(2))
  es=eigh(np.array(ps)@HH@np.array(ps).T,subset_by_index=[0,1],eigvals_only=True);et=eigh(np.array(pt)@HH@np.array(pt).T,subset_by_index=[0,0] if m==2 else [0,1],eigvals_only=True)
  out.append(dict(b_V=float(b),n_orbitals=m,singlet_meV=float(es[0]),triplet_meV=float(et[0]),exchange_meV=float(et[0]-es[0]),singlet_gap_meV=float(es[1]-es[0])))
 return out
if __name__=='__main__':
 ff=fields(2);st=orbital_setup(3,ff);rows=[]
 for b in [-.02,0,.01,.02,.03,.04,.045,.05,.06]:
  rr=ci(st,b,16);rows+=rr;print(b,[(r['n_orbitals'],r['exchange_meV']) for r in rr],flush=True)
 # fine grid and expanded CI at peak
 rr=ci(orbital_setup(2,ff),.045,24);rows+= [dict(grid_nm=2,**r) for r in rr];print('fine peak',rr,flush=True)
 Path('ci_results.json').write_text(json.dumps(rows,indent=2))

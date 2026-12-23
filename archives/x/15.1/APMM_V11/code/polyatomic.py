#!/usr/bin/env python3
"""Two-electron, three-centre Coulomb ECG and constrained proton capture."""
from ecg import *
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.optimize import minimize_scalar
from scipy.spatial.distance import pdist

def pack(p,g):
 a,d,c=p[:,:3].T; A=np.zeros((len(p),2,2));A[:,0,0]=a+c;A[:,1,1]=d+c;A[:,0,1]=A[:,1,0]=-c
 w=p[:,3:].reshape(-1,2,2);w=np.concatenate((w,1-w.sum(-1,keepdims=True)),axis=-1)
 return A,np.stack([a,d],axis=-1)[...,None]*(w@g)
def prim3(A,b,C,d,g):
 Ai,ad=inv(A);Ci,cd=inv(C);B=A+C;Bi,bd=inv(B);v=b+d;m=Bi@v
 ds=lambda x,y:np.sum(x*y,axis=(-2,-1))
 S=np.exp(.75*(np.log(4*ad)+np.log(4*cd))-1.5*np.log(bd)+ds(v,m)-ds(b,Ai@b)-ds(d,Ci@d))
 K=3*np.einsum('...ij,...jk,...ki->...',A,C,Bi)+2*ds(A@m-b,C@m-d);V=np.zeros_like(S)
 for i in range(2):
  alpha=1/Bi[...,i,i]
  for z in g:V-=2*np.sqrt(alpha/np.pi)*boys(alpha*np.sum((m[...,i,:]-z)**2,axis=-1))
 alpha=1/(Bi[...,0,0]+Bi[...,1,1]-2*Bi[...,0,1]);V+=2*np.sqrt(alpha/np.pi)*boys(alpha*np.sum((m[...,0,:]-m[...,1,:])**2,axis=-1))
 return S,S*(K+V+np.sum(1/pdist(g)))
def raw3(p,q,g,pair=False):
 A,b=pack(p,g);C,d=pack(q,g)
 if not pair:A=A[:,None];b=b[:,None];C=C[None,:];d=d[None,:]
 s,h=prim3(A,b,C,d,g);t,k=prim3(A,b,C[...,::-1,::-1],d[...,::-1,:],g);return (s+t)/2,(h+k)/2
def candidates(seed):
 rng=np.random.default_rng(seed);out=[];pts=np.array([[1,0],[0,1],[0,0],[.5,.5],[.5,0],[0,.5],[1/3,1/3]])
 for _ in range(1700):
  a,d=np.exp(rng.uniform(np.log(.055),np.log(45),2));c=0 if rng.random()<.15 else np.exp(rng.uniform(np.log(.01),np.log(15)));w=pts[rng.integers(len(pts),size=2)]+rng.normal(0,.12,(2,2)) if rng.random()<.65 else rng.dirichlet([.65]*3,2)[:,:2];out.append([a,d,c,*w.ravel()])
 for a in [.09,.23,.55,1.4,4,15,55]:
  for d in [.09,.23,.55,1.4,4,15,55]:
   for c in [0,.15,.8,4]:
    for w in [(pts[0],pts[1]),(pts[0],pts[2]),(pts[1],pts[2]),(pts[6],pts[6])]:out.append([a,d,c,*np.array(w).ravel()])
 return np.array(out)
def choose(p,g,n):
 s,h=raw3(p,p,g,True);norm=np.sqrt(s);diag=h/s;idx=np.argmin(diag);Q=np.zeros((len(p),n));HH=Q.copy();G=np.zeros((n,n));chosen=[]
 for k in range(n):
  old=Q[idx,:k].copy();hv=HH[idx,:k].copy();rem=1-old@old;assert rem>1e-8
  ov,hn=raw3(p,p[idx:idx+1],g);ov=ov[:,0]/(norm*norm[idx]);hn=hn[:,0]/(norm*norm[idx]);Q[:,k]=(ov-Q[:,:k]@old)/np.sqrt(rem);HH[:,k]=(hn-HH[:,:k]@old)/np.sqrt(rem);G[:k,k]=G[k,:k]=(hv-G[:k,:k]@old)/np.sqrt(rem);G[k,k]=(diag[idx]-2*old@hv+old@G[:k,:k]@old)/rem;chosen.append(idx)
  e,u=la.eigh(G[:k+1,:k+1],subset_by_index=[0,0]);remall=1-np.sum(Q[:,:k+1]**2,axis=1);r=HH[:,:k+1]@u[:,0]-e[0]*(Q[:,:k+1]@u[:,0]);score=r*r/np.maximum(.1,diag-e[0])/np.maximum(remall,1e-12)**.25;score[remall<1e-7]=-np.inf;score[chosen]=-np.inf;idx=np.argmax(score)
  if k+1 in [16,32,64,96,128,192]:print('select',k+1,e[0],flush=True)
 return p[chosen]
def energy(p,g):
 s,h=raw3(p,p,g);v,u=la.eigh((s+s.T)/2);keep=v>1e-10;X=u[:,keep]/np.sqrt(v[keep]);H=X.T@h@X;return float(la.eigh((H+H.T)/2,subset_by_index=[0,0],eigvals_only=True)[0]),int(keep.sum())
def geom(r,y):return np.array([[-r/2,0,0],[r/2,0,0],[0,y,0]])
def capture(curve,N,dt_fs,T_fs):
 spl=CubicSpline(curve[:,0],curve[:,1]);x=np.linspace(curve[0,0],curve[-1,0],N+2)[1:-1];dx=x[1]-x[0];K=1/(2*1836.15267343*dx**2);V=spl(x);V-=V.min();start=5.5;end=np.sqrt(3)*1.65/2
 def drive(s):
  u=min(s/.75,1.);v=max((s-.75)/.25,0.);sm=lambda z:z*z*(3-2*z)
  return .5*.07*(1-sm(v))*(x-(start+(end-start)*sm(u)))**2
 off=np.full(N-1,-K);e,psi=eigh_tridiagonal(2*K+V+drive(0),off,select='i',select_range=(0,0));ef,uf=eigh_tridiagonal(2*K+V,off,select='i',select_range=(0,0));psi=psi[:,0].astype(complex);u0=uf[:,0];steps=int(np.ceil(T_fs/dt_fs));dt=T_fs/steps/.024188843265857;fac=dt/2;ab=np.zeros((3,N),complex);ab[0,1:]=ab[2,:-1]=-1j*fac*K;work=0.;edge=0.;gross_in=0.;gross_out=0.
 E=lambda u,d:float(np.sum(abs(u)**2*(2*K+V+d))-2*K*np.real(np.vdot(u[:-1],u[1:])))
 Ei=E(psi,drive(0));old=drive(0)
 for j in range(steps):
  mid=drive((j+.5)/steps);new=drive((j+1)/steps);w1=float(np.dot(abs(psi)**2,mid-old));work+=w1;gross_in+=max(w1,0.);gross_out+=max(-w1,0.);diag=2*K+V+mid;ab[1]=1+1j*fac*diag;b=(1-1j*fac*diag)*psi;b[1:]+=1j*fac*K*psi[:-1];b[:-1]+=1j*fac*K*psi[1:];psi=solve_banded((1,1),ab,b,check_finite=False);w2=float(np.dot(abs(psi)**2,new-mid));work+=w2;gross_in+=max(w2,0.);gross_out+=max(-w2,0.);old=new;edge=max(edge,float(np.sum(abs(psi[:5])**2)+np.sum(abs(psi[-5:])**2)))
 Ef=E(psi,old);return dict(N=N,dt_fs=T_fs/steps,T_fs=T_fs,ground_probability=float(abs(u0@psi)**2),norm_error=float(abs(np.vdot(psi,psi)-1)),work_eV=work*EH,gross_positive_work_eV=gross_in*EH,gross_negative_work_magnitude_eV=gross_out*EH,energy_change_eV=(Ef-Ei)*EH,energy_ledger_error_eV=abs(Ef-Ei-work)*EH,max_edge_mass=edge,final_excitation_eV=(Ef-ef[0])*EH)
def main():
 g=geom(1.65,np.sqrt(3)*1.65/2);p=choose(candidates(812),g,192);np.savetxt(D/'h3_basis.csv',p,delimiter=',');conv=[(n,*energy(p[:n],g)) for n in [16,32,64,96,128,192]];print('H3 convergence',conv,flush=True)
 far=choose(candidates(813),geom(1.65,5.5),48);q=np.concatenate((p,far));np.savetxt(D/'h3_path_basis.csv',q,delimiter=',');ys=np.unique(np.r_[np.linspace(.65,2.8,26),np.linspace(2.8,8.5,24),np.sqrt(3)*1.65/2]);arr=np.array([(y,*energy(q,geom(1.65,y))) for y in ys]);np.savetxt(D/'h3_path.csv',arr,delimiter=',',header='height_bohr,energy_Eh,rank',comments='');spl=CubicSpline(arr[:,0],arr[:,1]);opt=minimize_scalar(spl,bounds=(1.15,1.75),method='bounded');print('path min',opt.x,opt.fun,'far',arr[-1],flush=True)
 eq=np.array([(r,energy(q,geom(r,np.sqrt(3)*r/2))[0]) for r in np.linspace(1.45,1.85,9)]);np.savetxt(D/'h3_equilateral.csv',eq,delimiter=',',header='side_bohr,energy_Eh',comments='');op=minimize_scalar(CubicSpline(eq[:,0],eq[:,1]),bounds=(1.45,1.85),method='bounded')
 runs=[]
 for N,dt,T in [(500,.08,50),(500,.08,100),(500,.08,200),(500,.08,400),(800,.04,400),(800,.04,800),(1200,.02,800)]:
  z=capture(arr,N,dt,T);runs.append(z);print('capture',z,flush=True)
 out=dict(reference_Eh=-1.3438356250187,convergence=conv,path_min_y_bohr=opt.x,path_min_Eh=opt.fun,equilateral_min_side_bohr=op.x,equilateral_min_Eh=op.fun,far_geometry_energy_Eh=arr[-1,1],path_depth_eV=(arr[-1,1]-opt.fun)*EH,capture=runs);(D/'h3_results.json').write_text(json.dumps(out,indent=2))
 plt.figure(figsize=(6.2,3.4));xx=np.linspace(ys[0],ys[-1],500);plt.plot(xx,(spl(xx)-arr[-1,1])*EH,label='Constrained H$_3^+$ BO curve');plt.scatter(ys,(arr[:,1]-arr[-1,1])*EH,s=6);plt.axvline(opt.x,color='gray',ls='--');plt.xlabel('Third proton height (bohr)');plt.ylabel('Relative energy (eV)');plt.legend();plt.tight_layout();plt.savefig(F/'h3_path.pdf');plt.close()
if __name__=='__main__':main()

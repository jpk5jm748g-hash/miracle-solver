"""R35 direct vector P1 FE of external-port monolithic torus + bonded sleeve.
Polyhedral FEM, not certified continuum; rigid axial pads, fixed support, free clearance.
"""
import sys,json,time,argparse
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu,eigsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1];p=json.loads((root/'results/r35_design_input.json').read_text())
SHEAR=.005
L=.01;mu=1e9;rho=1000;cs=1000.;om0=2*np.pi*p['center_frequency_Hz'];z0=(om0*L/cs)**2;beta=.001;E=2.5e9;Ar=2e-6;c=np.sqrt(E/rho);Ir=np.sqrt(E*rho);ain=1e-6;loss=1e-4

def mesh(nf,np_,nb,ns):
 rad=np.r_[np.linspace(.5/nb,.5,nb),np.linspace(.5+.05/ns,.55,ns)];disk=np.array([[0.,0.]]+[(r*np.cos(2*np.pi*j/np_),r*np.sin(2*np.pi*j/np_)) for r in rad for j in range(np_)]);n=len(disk);tri=[];mat=[]
 for j in range(np_):tri.append([0,1+j,1+(j+1)%np_]);mat.append(0)
 for k in range(1,len(rad)):
  for j in range(np_):
   a,b=1+(k-1)*np_+j,1+(k-1)*np_+(j+1)%np_;cc,d=1+k*np_+j,1+k*np_+(j+1)%np_;tri.extend([[a,cc,d],[a,d,b]]);mat.extend([int(k>=nb)]*2)
 xyz=[];tet=[];mats=[]
 for j in range(nf):
  phi=2*np.pi*j/nf;r=2+disk[:,0];xyz.extend(np.c_[r*np.cos(phi),disk[:,1],r*np.sin(phi)])
  for t,k in zip(tri,mat):
   a,b,cc=sorted(t);l=j*n;h=((j+1)%nf)*n;tet.extend([[l+a,l+b,l+cc,h+cc],[l+a,l+b,h+b,h+cc],[l+a,h+a,h+b,h+cc]]);mats.extend([k]*3)
 return np.array(xyz),np.array(tet),np.array(mats),n,len(rad)

def assembly(x,t,m):
 n=len(x)*3;ks=[];ms=[];rs=[];cs=[];vs=[];gs=[]
 for lo in range(0,len(t),4000):
  tt=t[lo:lo+4000];mm=m[lo:lo+len(tt)];X=np.concatenate([np.ones((len(tt),4,1)),x[tt]],axis=2);V=np.abs(np.linalg.det(X))/6;g=np.linalg.inv(X)[:,1:,:].transpose(0,2,1);assert min(V)>1e-12
  lam=np.where(mm,SHEAR,1.);dens=np.where(mm,1.1,1.);G=np.einsum('tia,tja->tij',g,g)
  ke=lam[:,None,None,None,None]*(G[:,:,None,:,None]*np.eye(3)[None,None,:,None,:]+np.einsum('tib,tja->tiajb',g,g)+np.einsum('tia,tjb->tiajb',g,g))*V[:,None,None,None,None]
  me=(dens*V/20)[:,None,None]*np.kron(np.ones((4,4))+np.eye(4),np.eye(3))[None,:,:];dof=(3*tt[:,:,None]+np.arange(3)).reshape(len(tt),12);rs.append(np.repeat(dof,12,axis=1).ravel());cs.append(np.tile(dof,(1,12)).ravel());ks.append(ke.reshape(-1));ms.append(me.reshape(-1));vs.append(V);gs.append(g)
 r=np.concatenate(rs);cc=np.concatenate(cs);K=coo_matrix((np.concatenate(ks),(r,cc)),shape=(n,n)).tocsr();M=coo_matrix((np.concatenate(ms),(r,cc)),shape=(n,n)).tocsr();return K,M,np.concatenate(vs),np.concatenate(gs)

def constraints(nf,np_,n,nrad):
 tag=np.zeros(nf*n,int)
 for j in range(nf):
  phi=2*np.pi*j/nf
  for k in range(np_):
   psi=2*np.pi*k/np_;dp=np.abs(np.angle(np.exp(1j*(phi-np.array([np.pi/2,3*np.pi/2])))));pp=int(np.argmin(dp));ps=abs(np.angle(np.exp(1j*psi)));idx=j*n+1+(nrad-1)*np_+k
   if dp[pp]<=np.pi/12+1e-10 and ps<=np.pi/6+1e-10:tag[idx]=pp+1
   elif dp[pp]<=np.pi/6+1e-10 and ps<=np.pi/3+1e-10:tag[idx]=0
   else:tag[idx]=-1
 free=(3*np.flatnonzero(tag==0)[:,None]+np.arange(3)).ravel();ni=len(free);r=list(free);c_=list(range(ni))
 for k in [1,2]:
  nd=np.flatnonzero(tag==k);r.extend(3*nd+2);c_.extend([ni+k-1]*len(nd))
 T=coo_matrix((np.ones(len(r)),(r,c_)),shape=(3*len(tag),ni+2)).tocsr();return T,tag,ni

def prepare(size):
 start=time.time();x,t,m,n,nr=mesh(*size);K,M,V,g=assembly(x,t,m);T,tag,ni=constraints(size[0],size[1],n,nr);KC=(T.T@K@T).tocsc();MC=(T.T@M@T).tocsc();ki,mi=KC[:ni,:ni],MC[:ni,:ni];kp,mp=KC[:ni,ni:].toarray(),MC[:ni,ni:].toarray();kpp,mpp=KC[ni:,ni:].toarray(),MC[ni:,ni:].toarray()
 eig=np.sort(eigsh(ki,k=6,M=mi,sigma=0,which='LM',tol=1e-8,return_eigenvectors=False,v0=np.random.default_rng(35).normal(size=ni)));assert eig[0]>z0,(eig,z0)
 lu=splu((ki-z0*mi).tocsc());W=[lu.solve(np.c_[kp-z0*mp,mp])]
 for _ in range(5):W.append(lu.solve(mi@W[-1]))
 def resp(om,lt):
  z=(om*L/cs)**2;fac=1+1j*lt*om/om0;zz=z/fac;dz=zz-z0;B=sum(w*dz**j for j,w in enumerate(W));U=-B[:,:2]+dz*B[:,2:];r=ki@U-zz*(mi@U)+kp-zz*mp;den=max(np.linalg.norm(kp-zz*mp),1e-30);res=np.linalg.norm(r)/den
  # Iterative residual correction with the existing real shifted factorization.
  for _ in range(100):
   if res<1e-10:break
   U-=lu.solve(r.real)+1j*lu.solve(r.imag);r=ki@U-zz*(mi@U)+kp-zz*mp;res=np.linalg.norm(r)/den
  assert res<1e-8,(res,lt)
  D=fac*(kpp-zz*mpp+(kp-zz*mp).T@U);return D,U,res
 D,U,res=resp(om0,0);print('mesh',size,'nodes',len(x),'tets',len(t),'eigen',eig[0],'D',D.real.tolist(),'sec',time.time()-start,flush=True);return dict(x=x,t=t,mat=m,V=V,g=g,K=K,M=M,T=T,tag=tag,ni=ni,resp=resp,eig=eig,center=D.real,res=res,size=size)

def design(D):
 mass=max(5.,(max(np.diag(D))+.05)/z0);K=(mass*z0-np.diag(D))*mu*L;gamma=abs(D[0,1]);Z=gamma*mu*L/om0;assert gamma>0 and min(K)>0;k=om0/c;le=np.arctan(E*Ar*k/K)/k;area=Z/Ir
 return dict(mass_kg=mass*rho*L**3,mass_normalized=mass,ground_k_N_m=K.tolist(),spring_length_m=le.tolist(),lead_Z_kg_s=Z,lead_area_m2=area,lead_radius_m=np.sqrt(area/np.pi),gamma=gamma)

def measure(a,d,om,lt=0,le=0,re=0,me=0):
 D,U,res=a['resp'](om,lt);length=np.array(d['spring_length_m'])+le;k=om/c;Ks=E*Ar*k/np.tan(k*length)/(mu*L);z=(om*L/cs)**2;rad=d['lead_radius_m']+re;Zc=np.pi*rad**2*Ir;Z=om*Zc/(mu*L);Q=D+np.diag(Ks-z*d['mass_normalized']*(1+me));S=np.eye(2)-2j*Z*np.linalg.inv(Q+1j*Z*np.eye(2));eta=abs(S[1,0])**2;R=abs(S[0,0])**2;ab=1-R-eta;assert ab>=-2e-8 and eta<=1+2e-8
 pt=(np.eye(2)-S)[:,0]*ain;u=a['T']@np.r_[U@pt,pt];ue=u.reshape(-1,3)[a['t']];G=np.einsum('tia,tib->tab',ue,a['g'])/L;eps=(G+G.transpose(0,2,1))/2;tr=np.trace(eps,axis1=1,axis2=2);lam=np.where(a['mat'],SHEAR,1)*mu;sig=(2*lam[:,None,None]*eps+lam[:,None,None]*tr[:,None,None]*np.eye(3))*(1+1j*lt*om/om0);norm=np.linalg.norm(sig,axis=(1,2));spring=E*k*np.abs(pt)/np.abs(np.sin(k*length));Pin=.5*Zc*om**2*ain**2;Pabs=.5*om*lt*om/om0*mu*L*np.vdot(u,a['K']@u).real;bal=abs(ab-Pabs/Pin);assert bal<2e-7,(bal,ab,Pabs/Pin)
 return dict(f_Hz=om/(2*np.pi),eta=float(eta),reflection=float(R),absorption=float(max(0,ab)),power_W=float(Pin*eta),balance_error=float(bal),linear_residual=float(res),max_body_element_Frobenius_Pa=float(max(norm[a['mat']==0])),max_sleeve_element_Frobenius_Pa=float(max(norm[a['mat']==1])),max_spring_axial_Pa=float(max(spring)),lead_input_axial_Pa=float(Ir*om*ain*(1+np.sqrt(R))),max_pad_displacement_m=float(max(abs(pt))))

def brief(b):return {'cases':len(b),'eta_min':min(r['eta'] for r in b),'eta_max':max(r['eta'] for r in b),'power_min_W':min(r['power_W'] for r in b),**{k:max(r[k] for r in b) for k in ['balance_error','linear_residual','max_body_element_Frobenius_Pa','max_sleeve_element_Frobenius_Pa','max_spring_axial_Pa','lead_input_axial_Pa','max_pad_displacement_m']}}

def run(sizes):
 rows=[];prev=None
 for size in sizes:
  a=prepare(size);d=design(a['center']);freq=om0*np.sqrt(np.linspace(1-beta,1+beta,41));b0=[measure(a,d,w,0) for w in freq];b1=[measure(a,d,w,loss) for w in freq];corners=[measure(a,d,w,loss,le,re,me) for le in [-1e-6,1e-6] for re in [-1e-6,1e-6] for me in [-1e-4,1e-4] for w in [freq[0],om0,freq[-1]]]
  out={'mesh':list(size),'nodes':len(a['x']),'tetrahedra':len(a['t']),'internal_dof':a['ni'],'internal_eigenvalues':a['eig'].tolist(),'internal_freq_Hz':(np.sqrt(a['eig'])*cs/L/(2*np.pi)).tolist(),'center_D':a['center'].tolist(),'center_linear_residual':a['res'],'body_volume_mm3':float(sum(a['V'][a['mat']==0])*1e3),'sleeve_volume_mm3':float(sum(a['V'][a['mat']==1])*1e3),'pad_nodes':[int(np.sum(a['tag']==j)) for j in [1,2]],'design':d,'lossless_summary':brief(b0),'lossy_summary':brief(b1),'sampled_common_tolerance_summary':brief(corners),'band_lossless':b0,'band_lossy':b1,'tolerance_samples':corners}
  if prev:out['previous_mesh_design_on_this_mesh']=brief([measure(a,prev,w,loss) for w in freq])
  prev=d;rows.append(out);print('RESULT',size,d,'lossless',out['lossless_summary'],'lossy',out['lossy_summary'],flush=True)
  report={'scope':__doc__,'rows':rows,'parameters':{'z0':z0,'omega0':om0,'loss_tangent_at_center':loss,'sleeve_lame_normalized':SHEAR,'tolerance_common_length_m':1e-6,'tolerance_common_radius_m':1e-6,'relative_common_mass':1e-4},'environment':{'python':sys.version,'numpy':np.__version__,'scipy':__import__('scipy').__version__}};(root/'results/r35_fem.json').write_text(json.dumps(report,indent=2)+'\n')
  del a
 fig,axs=plt.subplots(1,2,figsize=(10,3.7))
 for row in rows:
  b=row['band_lossy'];axs[0].plot([x['f_Hz'] for x in b],[(1-x['eta'])*100 for x in b],label=f"{row['nodes']:,} nodes");axs[1].plot([x['f_Hz'] for x in b],[x['power_W']*1000 for x in b],label=f"{row['nodes']:,} nodes")
 axs[0].set_ylabel('Non-transmitted power (%)');axs[1].set_ylabel('Delivered wave power (mW)')
 for ax in axs:ax.set_xlabel('Frequency (Hz)');ax.grid(alpha=.25);ax.legend(fontsize=8)
 fig.suptitle('R35 external-port sleeve-supported torus: lossy P1 FE diagnostics');fig.tight_layout();fig.savefig(root/'figures/r35_fem_band.pdf');plt.close(fig)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--shear',type=float,default=.005);ap.add_argument('--meshes',default='24x12x2x1,48x24x2x2,72x24x3x2');args=ap.parse_args();SHEAR=args.shear;run([tuple(map(int,s.split('x'))) for s in args.meshes.split(',')])

from corrected_gate import setup,metric
from refine_gate import waveform,dt,tau,settle,ramp,idle,b_ref
from simulate import *
from scipy.linalg import eigh,svd
from scipy.special import jv
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
# Reduced basis formed from full 24-orbital correlated eigenvectors at multiple biases.
# Propagation by fourth-order commutator-free Magnus with unitary eigensolver exponentials.
# Compare different snapshot ranks and time steps; no rigorous discarded-mode bound claimed.
def project(blocks,keep):
 out=[];diags=[]
 for H,B in blocks:
  data=[]
  for v in np.linspace(.024,.057,7):
   e,w=eigh(H+(v-b_ref)*B,subset_by_index=[0,keep-1]);data.append(w)
  U,s,_=svd(np.hstack(data),full_matrices=False);n=sum(s>1e-8);U=U[:,:n];A=U.T@H@U;C=U.T@B@U;R0=H@U-U@A;R1=B@U-U@C
  err=[];res=[]
  for v in np.linspace(.025,.056,13):
   e,w=eigh(A+(v-b_ref)*C,subset_by_index=[0,0]);full=eigh(H+(v-b_ref)*B,subset_by_index=[0,0],eigvals_only=True)[0];err.append(abs(e[0]-full));res.append(np.linalg.norm((R0+(v-b_ref)*R1)@w[:,0]))
  diags.append(dict(dim=n,ground_energy_error_meV=max(err),ground_residual_meV=max(res)))
  e,w=eigh(A+(idle-b_ref)*C,subset_by_index=[0,0]);out.append((A,C,w[:,0],R0,R1))
 return out,diags

def simulate(blocks,peak,nh,sub,offset=0):
 parts,final=waveform(peak,nh,offset);h=dt/sub;vals=[];normerror=0;res_integrals=[]
 x1=.5-np.sqrt(3)/6;x2=.5+np.sqrt(3)/6;a=(3-2*np.sqrt(3))/6;bb=1-a
 for A,C,v0,R0,R1 in blocks:
  y=v0.astype(complex);resint=0.; cache={}
  def exp(y,b):
   key=round(b,13)
   if key not in cache:
    e,u=eigh(A+(b-b_ref)*C,check_finite=False,driver='evd');cache[key]=(np.exp(-1j*e*h/(2*hbar)),u)
   z,u=cache[key];return u@(z*(u.T@y))
  for vi,cmd in parts:
   for k in range(sub):
    f=lambda z:cmd+(vi-cmd)*np.exp(-(k+z)*h/tau)
    v1,v2=f(x1),f(x2);vm=f(.5)
    y=exp(y,bb*v1+a*v2);resint+=h*np.linalg.norm((R0+(vm-b_ref)*R1)@y)/hbar;y=exp(y,a*v1+bb*v2)
  vals.append(v0@y);normerror=max(normerror,abs(np.linalg.norm(y)**2-1));res_integrals.append(resint)
 return dict(peak_V=float(peak),hold_steps=nh,substeps=sub,offset_V=offset,total_ns=len(parts)*dt,final_voltage_V=final,norm_error=float(normerror),sampled_residual_integrals=res_integrals,**metric(*vals))
if __name__=='__main__':
 blocks=setup(24);vs=np.linspace(.023,.061,61);j=[]
 for b in vs:j.append(eigh(blocks[1][0]+(b-b_ref)*blocks[1][1],subset_by_index=[0,0],eigvals_only=True)[0]-eigh(blocks[0][0]+(b-b_ref)*blocks[0][1],subset_by_index=[0,0],eigvals_only=True)[0])
 J=CubicSpline(vs,j);x,w=leggauss(12);tt=(x+1)*dt/2
 def phase(p,nh):
  parts,_=waveform(p,nh);return float(sum(np.dot(w,J(c+(v-c)*np.exp(-tt/tau)))*dt/2 for v,c in parts)/hbar)
 nh=41;p=min(np.linspace(.0545,.0555,101),key=lambda p:abs(phase(p,nh)-np.pi/2));print('phase',p,phase(p,nh),flush=True)
 res=[];diagnostics=[]
 for keep in [1,3,6]:
  pr,di=project(blocks,keep);diagnostics.append(dict(keep=keep,**{'sectors':di}));print('projection',keep,di,flush=True)
  for sub in ([16] if keep<6 else [16,32,64]):
   r=simulate(pr,p,nh,sub);res.append(dict(keep=keep,**r));print('run',keep,r,flush=True)
 pr,di=project(blocks,6)
 for off in [-1e-5,1e-5]:
  r=simulate(pr,p,nh,64,off);res.append(dict(keep=6,**r));print('stress',r,flush=True)
 Path('snapshot_results.json').write_text(json.dumps(dict(diagnostics=diagnostics,results=res,scope='fixed 24 orbital CI, ground valley; sampled residual quadrature and numerical convergence only; no interval proof'),indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else x))

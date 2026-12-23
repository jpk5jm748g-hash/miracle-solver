"""R23-C: shaped local RWA pulse and shortened schedule; local optimizer and full six-qutrit density."""
import verify_r23 as v
from verify_r23 import np,la,opt,old,CAL,ROOT,J,g,h,N,T
import json,sys
from functools import lru_cache
DUR={'Z':.005,'ZZ':.010,'X':.015}
m=6;alpha=2*np.pi*CAL['alpha_MHz'];s=np.sqrt(m*m-CAL['adjacent_charge_ratios'][1]**2/2)
DUR['SWAP']=np.pi*(1-m-s)/alpha;CHI=np.pi*(1-m+s)/DUR['SWAP'];NS=16
# Midpoint samples with exact piecewise-constant implementation.
x=(np.arange(NS)+.5)/NS;env=2*np.sin(np.pi*x)**2;der=2*np.pi*np.sin(2*np.pi*x);esq=env**2

def ops(d):
 a=np.diag(np.array(CAL['adjacent_charge_ratios'][:d-1]),1);n=np.diag(np.arange(d));K=np.diag(2*np.pi*(np.array(CAL['level_frequencies_MHz'][:d])-CAL['f01_MHz']*np.arange(d)));return a,n,K

def x_h(d,phi,p,case,site):
 a,n,K=ops(d);amp,drag,stark,phase=p;tau=DUR['X'];err=1.01 if case=='stress' else 1.;det=2*np.pi*.02*(-1)**site if case=='stress' else 0.
 for i in range(NS):
  u=err*phi/(2*tau)*amp*env[i];y=err*phi/(2*tau)*drag*der[i];z=phi/tau*stark*esq[i]
  yield K+u*(a+a.T)+y*1j*(a.T-a)+(z+det)*n

@lru_cache(None)
def fit(phi):
 def res(p):
  rr=[]
  for d in [3,4]:
   U=np.eye(d,dtype=complex)
   for H in x_h(d,phi,p,'coherent',0):U=la.expm(-1j*DUR['X']/NS*H)@U
   tar=np.zeros((d,2),complex);tar[:2]=la.expm(-1j*phi*np.array([[0,1],[1,0]])/2);r=U[:,:2]-np.exp(1j*p[3])*tar;rr.extend(r.real.ravel());rr.extend(r.imag.ravel())
  return np.array(rr)
 p=opt.least_squares(res,[1.,0.,0.,0.],bounds=([.8,-.3,-.3,-.4],[1.2,.3,.3,.4]),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=120).x
 return p,float(np.linalg.norm(res(p)))

@lru_cache(None)
def ch(d,gate,phi,case,ss,kind="charge"):
 a,n,K=ops(d);I=np.eye(d);tau=DUR[gate];e0=1.01 if case=='stress' and gate in ('X','ZZ','SWAP') else 1.;dets=[2*np.pi*.02*(-1)**i if case=='stress' else 0. for i in ss]
 if gate=='X':hs=list(x_h(d,phi,fit(phi)[0],case,ss[0]));dt=tau/NS
 elif gate=='Z':hs=[K+(dets[0]-phi/tau)*n];dt=tau
 else:
  ni,nj=np.kron(n,I),np.kron(I,n);H=np.kron(K,I)+np.kron(I,K)+dets[0]*ni+dets[1]*nj
  if gate=='ZZ':H+=e0*phi/tau*(2*ni@nj-ni-nj)
  else:e=e0*np.pi/(2*tau);H+=e*(np.kron(a.T,a)+np.kron(a,a.T)-ni-nj)+e0*CHI*ni@nj
  hs=[H];dt=tau
 t1,tp=(50,75) if case=='stress' else (100,150) if case=='nominal' else (np.inf,np.inf);F=[]
 for i in range(len(ss)):
  for A,rate in [(a,1/t1),(n,2/tp)]:
   if rate:F.append(np.sqrt(rate)*(A if len(ss)==1 else np.kron(A,I) if i==0 else np.kron(I,A)))
 q=len(hs[0]);S=np.eye(q*q,dtype=complex);integ=np.zeros(q*q,complex);rd=CAL['adjacent_charge_ratios'][d-1];P=np.zeros((d,d));P[-1,-1]=1
 for i,H in enumerate(hs):
  B=np.zeros((q,q));
  if gate=='X':
   p=fit(phi)[0];u=e0*phi/(2*tau)*p[0]*env[i];y=e0*phi/(2*tau)*p[1]*der[i];B=(u*u+y*y)*rd**2*P
  if gate=='SWAP':B=(e0*np.pi/(2*tau)*rd)**2*(np.kron(P,a.T@a)+np.kron(a.T@a,P))
  L=old.lind(H,F);au=np.zeros((q*q+1,q*q+1),complex);au[:-1,:-1]=L;au[-1,:-1]=B.T.ravel();E=la.expm(dt*au);integ+=E[-1,:-1]@S;S=E[:-1,:-1]@S
 return S,integ,tau

def main():
 out={'status':'RWA shaped pulse model, not hardware','durations_us':DUR,'swap_m':m,'exchange_MHz':1/(4*DUR['SWAP']),'chi_MHz':CHI/(2*np.pi),'pulse_fits':{},'runs':[]};path=ROOT/'results/r23_pulse.json'
 for delta in [.1,.2,.4]:
  p,e=fit(-2*g*delta);out['pulse_fits'][str(delta)]={'parameters':p.tolist(),'combined_isometry_frobenius_error':e}
 print('FITS',out,flush=True);path.write_text(json.dumps(out,indent=2));v.gate_channel=ch
 for d,p,delta,case,defer in [(3,4,.2,'nominal',False),(3,4,.2,'stress',False),(3,20,.2,'nominal',False),(3,20,.2,'stress',False),(3,20,.2,'nominal',True),(3,20,.2,'stress',True),(3,20,.1,'nominal',True),(3,20,.4,'nominal',True),(4,1,.2,'nominal',False)]:
  out['runs'].append(v.run(d,p,delta,case,defer));path.write_text(json.dumps(out,indent=2))
 print('PASS numerical only',flush=True)
if __name__=='__main__':main()

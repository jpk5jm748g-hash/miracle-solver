"""R06: reproducible local probability, circuit and net-power verification.
No experimental measurements.  The separate certify_r06.py performs interval
root isolation / objective certification for the fixed benchmark.
"""
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.special import expit
from scipy.optimize import minimize, differential_evolution
from verify_r05 import model

PH,PC=expit(-.5),expit(-2.)
DELTA=PH-PC; B0=PH+PC-2*PH*PC
THETA=.02; EMAX=.2; EERR=.01; AUX=.005
G=K=1.; GM=10.; HM=5.; RAMP=2.; TBASE=.2
Z=np.array([[0,0],[0,1],[1,0],[1,1]])
J=Z[:,0,None]-Z[None,:,0]

def setup(e):
    E=THETA*np.log((1-2*e)/e); k=1-3*e
    T0=TBASE+4*np.pi/(3*GM)+np.pi/(2*HM)+2*E/RAMP
    return E,k,T0

def finiteV(m,N):
    # summation stable even near lambda=1
    return N*m['v']+2*m['C']*sum((N-l)*m['lam']**(l-1) for l in range(1,N))

def measures(x,y,e,N=100):
    m=model(PH,PC,x,y); E,k,T0=setup(e); mu=m['mu']; A=m['s']*m['pneq']; V=finiteV(m,N)
    reset=E*k*A; gross=mu; net=gross-reset-AUX; T=x/G+y/K+T0
    noise=2*e/k**2+3*e*A/k
    return dict(x=float(x),y=float(y),e=float(e),gap=E,T=T,mean=mu,activity=A,gross=gross,reset=reset,aux=AUX,net=net,net_power=net/T,gross_power=gross/T,physical_precision=(N*mu)**2/V,readout_precision=(N*mu)**2/(V+N*noise),readout_noise_per_cycle=noise,entropy_hc=1.5*mu,entropy_memory=reset/THETA)

def choose_e(x,y,Rmin,N=100):
    m=model(PH,PC,x,y); mu=m['mu']; A=m['s']*m['pneq']; V=finiteV(m,N)
    allowed=((N*mu)**2/Rmin-V)/N
    if allowed<0: return None
    b=2+3*A; z=2*allowed/(b+np.sqrt(b*b+24*allowed)); e=min(EERR,z/(1+3*z))
    emin=1/(np.exp(EMAX/THETA)+2)
    return e if e>=emin else None

def full_kernel(m,e,E,aux):
    """Joint hidden-state (working pair, blank trit) kernel and reward moments."""
    q=np.array([1-2*e,e,e]); M,B=m['M'],m['B']; P=np.zeros((12,12)); RW=np.zeros_like(P); RY=np.zeros_like(P); WW=np.zeros_like(P); YY=np.zeros_like(P); WY=np.zeros_like(P)
    for i in range(4):
      for b in range(3):
       for j in range(4):
        for l in range(4):
         for bp in range(3):
          p=M[i,j]*B[j,l]*q[bp]
          r=(b+J[i,j])%3; Y=(0,1,-1)[r]/(1-3*e)
          W=J[i,j]-E*(int(r!=0)-int(bp!=0))-aux
          t=(3*i+b,3*l+bp)
          for A,v in [(P,1),(RW,W),(RY,Y),(WW,W*W),(YY,Y*Y),(WY,W*Y)]: A[t]+=p*v
    return P,RW,RY,WW,YY,WY

def moments(P,RW,RY,WW,YY,WY,p,N):
    # independent dynamic-programming computation, retains reset boundary.
    w=y=ww=yy=wy=np.zeros_like(p); mass=p.copy()
    for _ in range(N):
      ww,yy,wy=ww@P+2*w@RW+mass@WW, yy@P+2*y@RY+mass@YY, wy@P+w@RY+y@RW+mass@WY
      w,y=w@P+mass@RW,y@P+mass@RY;mass=mass@P
    return dict(mean_work=float(w.sum()),mean_readout=float(y.sum()),var_work=float(ww.sum()-w.sum()**2),var_readout=float(yy.sum()-y.sum()**2),cov_work_readout=float(wy.sum()-w.sum()*y.sum()))

def circuit_check():
    """Explicit 12x12 marking and exchange, 36x36 reset SWAP for diagonal input."""
    rng=np.random.default_rng(61212); worst=0.
    for _ in range(30):
        e=float(rng.uniform(.001,.2));x=float(rng.uniform(.1,1.56));pi=rng.dirichlet(np.ones(4));q=np.array([1-2*e,e,e]);s=np.sin(x)**2
        U=np.eye(4,dtype=complex);U[1,1]=U[2,2]=np.cos(x);U[1,2]=U[2,1]=-1j*np.sin(x)
        A=np.zeros((12,12));D=np.zeros((12,12))
        for i in range(4):
         for b in range(3):
          A[3*i+(b+Z[i,0])%3,3*i+b]=1
          D[3*i+(b-Z[i,0])%3,3*i+b]=1
        V=D@np.kron(U,np.eye(3))@A
        rho=V@np.diag(np.kron(pi,q))@V.conj().T
        M=np.abs(U)**2; expected=np.zeros((4,3))
        for i in range(4):
         for j in range(4):
          for b in range(3):expected[j,(b+J[i,j])%3]+=pi[i]*M[j,i]*q[b]
        worst=max(worst,np.max(abs(np.diag(rho).reshape(4,3)-expected)))
        red=np.trace(rho.reshape(4,3,4,3),axis1=1,axis2=3)
        worst=max(worst,np.max(abs(red-np.diag(pi@M))))
        S=np.zeros((36,36));
        for j in range(4):
         for b in range(3):
          for c in range(3):S[9*j+3*c+b,9*j+3*b+c]=1
        out=S@np.kron(rho,np.diag(q))@S.T
        out_SM=np.trace(out.reshape(12,3,12,3),axis1=1,axis2=3)
        worst=max(worst,np.max(abs(out_SM-np.kron(red,np.diag(q)))))
    return float(worst)

def main():
    rng=np.random.default_rng(20261212); worst={'stationary_activity':0.,'net_mean':0.,'readout_mean':0.,'readout_variance':0.,'reset_landauer':0.,'threshold_violation':0.}
    for _ in range(160):
        x=float(rng.uniform(.15,1.56)); y=float(rng.uniform(.12,5)); e=float(rng.uniform(.002,.15)); E,k,_=setup(e);m=model(PH,PC,x,y); A=m['s']*m['pneq']; d=m['d']; N=11
        worst['stationary_activity']=max(worst['stationary_activity'],abs(m['pneq']-(B0-DELTA*(DELTA-d)/(1+m['a']))))
        P,RW,RY,WW,YY,WY=full_kernel(m,e,E,AUX); q=np.array([1-2*e,e,e]); p=np.kron(m['pi'],q); out=moments(P,RW,RY,WW,YY,WY,p,N)
        worst['net_mean']=max(worst['net_mean'],abs(out['mean_work']-N*(m['mu']-E*k*A-AUX)))
        worst['readout_mean']=max(worst['readout_mean'],abs(out['mean_readout']-N*m['mu']))
        worst['readout_variance']=max(worst['readout_variance'],abs(out['var_readout']-(finiteV(m,N)+N*(2*e/k**2+3*e*A/k))))
        r=np.array([1-2*e-k*A,e+k*(A+m['mu'])/2,e+k*(A-m['mu'])/2]); H=lambda a:-a@np.log(a); KL=r@np.log(r/q)
        worst['reset_landauer']=max(worst['reset_landauer'],abs(E*k*A/THETA-(H(r)-H(q)+KL)))
        worst['threshold_violation']=max(worst['threshold_violation'],max(0,m['mu']/A-DELTA/B0))
    circuit=circuit_check(); assert max(worst.values())<1e-9 and circuit<1e-12,(worst,circuit)
    sol=minimize(lambda z:-measures(*z,EERR)['net_power'],[1.45,2.47],bounds=[(.001,np.pi/2),(.001,15)],method='L-BFGS-B',options={'ftol':1e-15,'gtol':1e-12});bench=measures(*sol.x,EERR)
    m=model(PH,PC,*sol.x);E,k,_=setup(EERR);P,RW,RY,WW,YY,WY=full_kernel(m,EERR,E,AUX);bench['joint_100']=moments(P,RW,RY,WW,YY,WY,np.kron(m['pi'],[1-2*EERR,EERR,EERR]),100)
    # constrained numerical illustrations, NOT global certificates; exact reduction given in text.
    front=[]
    for Rmin in (12.,16.,20.):
        def obj(z):
            e=choose_e(*z,Rmin)
            return 10. if e is None else -measures(*z,e)['net_power']
        sol2=differential_evolution(obj,[(.2,np.pi/2),(.15,12)],seed=12,tol=1e-9,maxiter=250,popsize=10,polish=True)
        e=choose_e(*sol2.x,Rmin);front.append(dict(target=Rmin,result=None if e is None else measures(*sol2.x,e)))
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),random_cases=160,circuit_cases=30,residuals=worst,circuit_max_residual=circuit,benchmark=bench,precision_frontier_numerical=front,positive_threshold_lambda=(DELTA-AUX)/B0)
    Path(__file__).with_name('results_r06.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()

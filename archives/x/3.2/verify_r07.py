"""R07 reusable register, exact finite collision model; floating audits only."""
from pathlib import Path
import json, platform
import numpy as np
import scipy
from scipy.optimize import minimize
from verify_r05 import model
from verify_r06 import PH,PC,THETA,EMAX,AUX,finiteV

DELTA=.02
E_MIN=1/(np.exp(EMAX/THETA)+2)
WMAX=np.arcsin(np.sqrt((DELTA-2*E_MIN)/(1-2*E_MIN)))
X=np.array([0,0,1,1]); J=X[:,None]-X[None,:]
ONE=np.ones(4)

def geometric(m,l):
    V=(m['M']*np.exp(2j*np.pi*J/3))@m['B']
    return (2/3)*(1-((1-l)*m['pi']@V@np.linalg.solve(np.eye(4)-l*V,ONE)).real)

def a2(m):
    pi,B,s=m['pi'],m['B'],m['s']; A=s*m['pneq']
    return 2*A-s*s*(pi[2]*(B[1,2]+2*B[1,1])+pi[1]*(B[2,1]+2*B[2,2]))

def kernel(m,e,l,E):
    q=np.array([1-2*e,e,e]); K=l*np.eye(3)+(1-l)*q
    P=np.zeros((12,12)); A=np.zeros((4,12,12)); AA=np.zeros_like(A)
    # rewards: true current, signed trit, work after gap ramps and aux, bath heat
    for i in range(4):
      for b in range(3):
       for j in range(4):
        r=(b+J[i,j])%3
        for k in range(4):
         for bp in range(3):
          p=m['M'][i,j]*m['B'][j,k]*K[r,bp]
          h=E*(int(r!=0)-int(bp!=0))
          z=np.array([J[i,j],(0,1,-1)[r],J[i,j]-h-AUX,h])
          t=(3*i+b,3*k+bp);P[t]+=p;A[:,t[0],t[1]]+=p*z;AA[:,t[0],t[1]]+=p*z*z
    return P,A,AA

def stat(P):
    n=len(P);return np.linalg.solve(np.eye(n)-P.T+np.ones((n,n)),np.ones(n))

def mom(P,A,AA,p,N):
    m=np.zeros((len(A),len(P)));v=m.copy();p=p.copy()
    for _ in range(N):
        v=v@P+2*np.einsum('ki,kij->kj',m,A)+np.einsum('i,kij->kj',p,AA)
        m=m@P+np.einsum('i,kij->kj',p,A);p=p@P
    z=m.sum(axis=1);v=v.sum(axis=1)-z*z;return z,v

def calc(x,y,w,details=False):
    l=np.sin(w)**2;e=(DELTA-l)/(2*(1-l));E=THETA*np.log((1-2*e)/e);m=model(PH,PC,x,y);k=1-3*e
    ag=geometric(m,l);heat=E*k*(1-l)*ag;T=x+y+.2+4*np.pi/30+E+(np.pi/2-w)/5
    net=m['mu']-heat-AUX;power=net/T
    if not details:return power
    P,A,AA=kernel(m,e,l,E);p=stat(P);z,v=mom(P,A,AA,p,100)
    return dict(x=x,y=y,w=w,retention=l,e=e,gap=E,T=T,mean_current=m['mu'],memory_heat=heat,net_work=net,power=power,entropy_hcm=1.5*m['mu']+heat/THETA,blank_error_worst=2*e+l*(1-2*e),A_geom=ag,A1=m['s']*m['pneq'],A2=a2(m),finite_100=dict(mean=z.tolist(),variance=v.tolist(),true_precision=z[0]**2/v[0],readout_precision=z[1]**2/v[1],net_work_precision=z[2]**2/v[2]),energy_capacity=dict(hot_cells=1,cold_cells=1,memory_cells=1,phase_cells=1),stationarity_residual=float(np.max(abs(p@P-p))))

def swap(d):
    S=np.zeros((d*d,d*d));
    for i in range(d):
      for j in range(d):S[j*d+i,i*d+j]=1
    return S

def quantum_check(rng):
    # Explicit partial SWAP of register with Gibbs cell, for pair-correlated diagonal input.
    err=0.;energy=0.;phaseerr=0.
    for _ in range(40):
        e=rng.uniform(.001,.25);q=np.array([1-2*e,e,e]);l=rng.uniform(0,.95);p=rng.dirichlet(np.ones(12));E=THETA*np.log(q[0]/q[1])
        U=np.kron(np.eye(4),np.sqrt(l)*np.eye(9)-1j*np.sqrt(1-l)*swap(3));rho=np.diag(np.kron(p,q));out=U@rho@U.conj().T
        red=np.trace(out.reshape(12,3,12,3),axis1=1,axis2=3)
        expected=l*p+(1-l)*np.kron(p.reshape(4,3).sum(axis=1),q);err=max(err,np.max(abs(red-np.diag(expected))))
        H=np.kron(np.eye(4),np.kron(np.diag([0,E,E]),np.eye(3))+np.kron(np.eye(3),np.diag([0,E,E])))
        energy=max(energy,abs(np.trace((out-rho)@H)))
        # thermal phase cell: maximally mixed degenerate qutrit, controlled phase from it.
        a=rng.normal(size=(12,12))+1j*rng.normal(size=(12,12));state=a@a.conj().T;state/=np.trace(state)
        phases=np.exp(2j*np.pi*np.outer(np.arange(12)%3,np.arange(3))/3).ravel();t=np.kron(state,np.eye(3)/3);t=phases[:,None]*t*phases.conj()[None,:]
        reduced=np.trace(t.reshape(12,3,12,3),axis1=1,axis2=3);expected=state*((np.arange(12)%3)[:,None]==(np.arange(12)%3)[None,:]);phaseerr=max(phaseerr,np.max(abs(reduced-expected)))
    return dict(partial_swap=float(err),energy_conservation=float(energy),phase_dephasing=float(phaseerr))

def main():
    rng=np.random.default_rng(71212);err={k:0. for k in ['pair_marginal','geometric_heat','current_mean','current_variance','probability','moment_enclosure','readout_error_bound','two_step_activity']}
    for _ in range(200):
        x=rng.uniform(.12,1.56);y=rng.uniform(.12,5);e=rng.uniform(.001,.2);l=rng.uniform(0,.97);m=model(PH,PC,x,y);E=THETA*np.log((1-2*e)/e);P,A,AA=kernel(m,e,l,E);p=stat(P);N=12;z,v=mom(P,A,AA,p,N);ag=geometric(m,l);Q=E*(1-3*e)*(1-l)*ag
        err['pair_marginal']=max(err['pair_marginal'],max(abs(p.reshape(4,3).sum(axis=1)-m['pi'])))
        err['geometric_heat']=max(err['geometric_heat'],abs(z[3]/N-Q));err['current_mean']=max(err['current_mean'],abs(z[0]/N-m['mu']));err['current_variance']=max(err['current_variance'],abs(v[0]-finiteV(m,N)));err['probability']=max(err['probability'],max(abs(P.sum(axis=1)-1)))
        lo=(1-l)*(m['s']*m['pneq']+l*a2(m));err['moment_enclosure']=max(err['moment_enclosure'],max(lo-ag,ag-lo-l*l,0))
        err['readout_error_bound']=max(err['readout_error_bound'],max(0,p.reshape(4,3)[:,1:].sum()-(2*e+l*(1-2*e))))
        V=(m['M']*np.exp(2j*np.pi*J/3))@m['B'];err['two_step_activity']=max(err['two_step_activity'],abs(a2(m)-(2/3)*(1-(m['pi']@V@V@ONE).real)))
    qerr=quantum_check(rng);assert max(err.values())<1e-9 and max(qerr.values())<1e-12,(err,qerr)
    sol=minimize(lambda z:-calc(*z),[1.45,2.47,.008],bounds=[(.1,np.pi/2),(.1,8),(0,WMAX)],method='Nelder-Mead',options={'xatol':1e-11,'fatol':1e-15});b=calc(*sol.x,True)
    old=calc(1.45161456,2.47212563,0,True)
    result=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),random_cases=200,quantum_cases=40,residuals=err,quantum_residuals=qerr,benchmark=b,full_reset_reference=old,power_relative_gain=b['power']/old['power']-1,refresh_angle_cap=WMAX,disclaimer='Floating-point diagnostics, not global proof. Signed-trit precision is that of raw outcomes, not an unbiased estimator of physical current. External record memory is not included.')
    Path(__file__).with_name('results_r07.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()

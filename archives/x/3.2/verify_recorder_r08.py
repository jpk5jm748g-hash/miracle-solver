"""Full-rank external trit recorder, calibrated finite-block moments and resource ledger.
All results in normalized units. Explicit controlled copy at fixed gap, no ideal pure blanks.
Float tests and numerical candidate search, not a global certificate for this new architecture.
"""
import json, platform, itertools
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import minimize
from verify_r07 import model, PH, PC, stat, kernel, J, geometric, AUX, THETA, E_MIN, WMAX
from verify_r06 import finiteV
from calibrated_r07 import cal
N=100

def instrument(m,e,l):
    q=np.array([1-2*e,e,e]); E=THETA*np.log(q[0]/q[1]); M,B=m['M'],m['B']
    P=np.zeros((3,12,12))
    for i in range(4):
      for b in range(3):
       for j in range(4):
        r=(b+J[i,j])%3
        P[r,3*i+b,:]+=np.outer(B[j],(1-l)*q+l*(np.arange(3)==r)).ravel()*M[i,j]
    p=stat(P.sum(0)); one=np.ones(12)
    p1=np.einsum('i,rij,j->r',p,P,one)
    p2=np.einsum('i,rij,sjk,k->rs',p,P,P,one,optimize=True)
    p3=np.einsum('i,rij,sjk,tkl,l->rst',p,P,P,P,one,optimize=True)
    return P,p,p1,p2,p3

def metrics(z,N=N):
    x,y,e,w,u=z;l=np.sin(w)**2;m=model(PH,PC,x,y);q=np.array([1-2*e,e,e]); E=THETA*np.log(q[0]/q[1]); Er=THETA*np.log((1-2*u)/u)
    P,p,p1,p2,p3=instrument(m,e,l)
    rcal,noise,F,res=cal(m,e,l,p);F=np.array(F)
    D=(1-3*u)*np.eye(3)+u*np.ones((3,3)); Di=np.linalg.inv(D);G=Di@F@Di.T
    cv=D@(G**2)@D.T-F**2
    ac=np.einsum('aj,bj,jc->abc',D@G,D,G@D.T)-F[:,:,None]*F[None,:,:]
    # p3[a,b,c] adjacent shared output b. Outer labels use independent blank noise.
    addv=float(N*np.sum(p2*cv)+2*(N-1)*np.sum(p3*ac))
    V=finiteV(m,N)+N*noise+addv; mu=m['mu']
    Qm=E*(1-3*e)*(1-l)*geometric(m,l)
    Qr=Er*(1-3*u)*(p1[1]+p1[2]);T=x+y+.2+4*np.pi/30+E+(np.pi/2-w)/5
    # N measured increments, N+1 copies, one charged stationary warm-up cycle
    # Output reset of N+1 cells in parallel, each with cap 5; copy cap 10.
    tblock=(N+1)*(T+2*np.pi/30)+np.pi/10
    work=(N+1)*(mu-Qm-AUX-Qr)
    return dict(x=x,y=y,e=e,w=w,recorder_error_each=u,recorder_gap=Er,internal_gap=E,mean_current=mu,internal_heat=Qm,recorder_heat=Qr,marked_nonzero=float(p1[1]+p1[2]),engine_power=(mu-Qm-AUX)/T,physical_variance=finiteV(m,N),internal_calibration_noise=N*noise,external_added_variance=addv,recorded_precision=(N*mu)**2/V,recorded_variance=V,internal_precision=rcal,block_time=tblock,block_net_work=work,block_net_power=work/tblock,record_cells=N+1,blank_error=2*e+l*(1-2*e),copy_inverse_residual=float(np.max(abs(D@G@D.T-F))),raw_marginal=p1.tolist(),calibration=G.tolist(),clock_and_export_energy_margin=work)

def exact_enumeration_check(rng):
    # Compare conditional-variance identity by full enumeration on a fixed 4-trit path.
    residual=0.; quantum_residual=0.
    for _ in range(60):
        u=rng.uniform(.001,.15); D=(1-3*u)*np.eye(3)+u*np.ones((3,3));F=rng.normal(size=(3,3));Di=np.linalg.inv(D);G=Di@F@Di.T
        path=rng.integers(0,3,4); pr=0.; m1=m2=0.
        for k in itertools.product(range(3),repeat=4):
            p=np.prod([D[a,b] for a,b in zip(path,k)]);v=sum(G[k[j],k[j+1]] for j in range(3));pr+=p;m1+=p*v;m2+=p*v*v
        cv=D@(G**2)@D.T-F**2;ac=np.einsum('aj,bj,jc->abc',D@G,D,G@D.T)-F[:,:,None]*F[None,:,:]
        E=sum(F[path[j],path[j+1]] for j in range(3)); V=sum(cv[path[j],path[j+1]] for j in range(3))+2*sum(ac[path[j],path[j+1],path[j+2]] for j in range(2))
        residual=max(residual,abs(pr-1),abs(m1-E),abs(m2-m1*m1-V))
        # Explicit 9-dimensional controlled-add copy, Gibbs mixed blank.
        p=rng.dirichlet(np.ones(3));q=np.array([1-2*u,u,u]);U=np.zeros((9,9))
        for a in range(3):
            for b in range(3): U[3*a+(a+b)%3,3*a+b]=1
        z=U@np.diag(np.kron(p,q))@U.T;out=np.diag(z).reshape(3,3);Egap=.02*np.log(q[0]/q[1]);Q=Egap*(out[:,1:].sum()-2*u)
        quantum_residual=max(quantum_residual,np.max(abs(out-p[:,None]*D)),abs(Q-Egap*(1-3*u)*(1-p[0])))
    assert residual<1e-10 and quantum_residual<1e-12
    return residual,quantum_residual

def main():
    rng=np.random.default_rng(20261213);r,q=exact_enumeration_check(rng)
    def obj(z):return -metrics(z)['block_net_power']
    def prec(z):return metrics(z)['recorded_precision']-16
    def reliability(z):return .02-metrics(z)['blank_error']
    # New explicit choices: extra register bath at .02 E0, energy cap .2E0,
    # recorder noise not a fixed additional reliability target; require R>=16.
    sol=minimize(obj,[1.53,3.8,.007,.016,.0015],method='SLSQP',bounds=[(.1,np.pi/2),(.1,8),(E_MIN,.01),(0,WMAX),(E_MIN,.05)],constraints=[{'type':'ineq','fun':prec},{'type':'ineq','fun':reliability}],options={'ftol':1e-11,'maxiter':160})
    z=sol.x.copy();z[4]*=.999;z[1]+=.0001
    cand=metrics(z);assert cand['recorded_precision']>16 and cand['blank_error']<=.02000000001 and cand['block_net_power']>0
    out=dict(status='PASS',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),enumeration_cases=60,controlled_copy_cases=60,max_enumeration_residual=r,max_quantum_residual=q,optimizer_status=str(sol.message),optimizer_success=bool(sol.success),candidate=cand,disclaimer='Numerical feasible candidate, not an interval-certified global optimum. External clock/control electronics, irreversible readout/export, startup from nonstationary state, reservoir preparation beyond explicit thermal contacts remain budgeted separately. Warm-up is a stationary cycle, not initialization from an arbitrary state.')
    Path(__file__).with_name('results_recorder_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()

"""R5 independent checks: rational certificates and small floating-point examples.
Run from any directory: python verify_r5.py. No specialist/remote solver required.
"""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import math,json,platform
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parent

def record(x): return {'exact':str(x),'decimal':float(x)}

def bv():
    # Periodic longitudinal benchmark on the unit cube, two x-cells.
    # epsilon=i(1+u), s=e_x, curl E=0, E=i s/(k^2(1+u)).
    # At k=1,2, targets i*3/4 and i*3/20. Arbitrary 1D design
    # maps to m=integral (1+u)^(-1) in [1/2,1]. Exact minimax m=18/25.
    n=2; P=Q(1); q=Q(1,100); fac=P/(P+3*n*q)
    radius=P/n+q+3*n*q/P
    def loss(m): return max(abs(m-Q(3,4)),abs(m/4-Q(3,20)))
    optimum=Q(18,25); ustar=1/optimum-1; exact=loss(optimum)
    assert exact==Q(3,100) and 0<=ustar<=1
    # Triangle inequality: 5 d >= |y1* - 4 y2*|=3/20.
    assert 5*exact==abs(Q(3,4)-4*Q(3,20))
    best=None; checked=0
    for a,b in product(range(101),repeat=2):
        v,w=a*q,b*q
        if 2*abs(v-w)>P+3*n*q: continue
        v,w=fac*v,fac*w
        assert 0<=v<=1 and 0<=w<=1 and 2*abs(v-w)<=P
        m=(1/(1+v)+1/(1+w))/2
        f=loss(m)
        assert f>=exact
        checked+=1
        if best is None or f<best[0]: best=(f,v,w)
    assert best[0]-exact<Q(1,1000)
    return {'feasible_arrays':checked,'radius':record(radius),'exact_minimax':record(exact),'constant_optimal_u':record(ustar),'best_grid_mismatch':record(best[0]),'best_grid_design':[record(x) for x in best[1:]],'gap':record(best[0]-exact),'scope':'two-frequency longitudinal one-dimensional periodic Maxwell; exact rational, not the full BV optimization'}

def sin_interval(x, n=10):
    # Alternating series for 0 <= x <= 1; n terms and next term bound.
    assert 0<=x<=1
    s=sum((-1)**j*x**(2*j+1)/math.factorial(2*j+1) for j in range(n))
    nextterm=(-1)**n*x**(2*n+1)/math.factorial(2*n+1)
    return min(s,s+nextterm),max(s,s+nextterm)

def budget():
    # L=-i*u[X,.], power p=u W, 0<=u<=1, T=1 s.
    # All generators commute, fidelity sin^2(integrated u). Budget 1/2 J.
    n=5; levels=10; B=Q(1,2)
    totals={0}
    for _ in range(n): totals={a+b for a in totals for b in range(levels+1)}
    allowed=[Q(x,n*levels) for x in totals if Q(x,n*levels)<=B]
    best=max(allowed); assert best==B
    lo,hi=sin_interval(best); assert 0<=lo<=hi
    assert hi**2-lo**2<Q(1,10**20)
    return {'energy_budget_J':record(B),'grid_integrated_controls':len(totals),'max_feasible_integrated_control':record(best),'fidelity_lower':record(lo**2),'fidelity_upper':record(hi**2),'arithmetic':'exact rational alternating sine series; analytic monotonicity on [0,1/2]'}

X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1.,-1.]); I=np.eye(2)

def nonlinear():
    # Noncommuting piecewise drives, with interacting material Hamiltonian
    # absorbed into two bounded D operators; H0=0 for this explicit test.
    D1=np.kron(X,I)+.3*np.kron(Z,Z)
    D2=np.kron(Y,X)+.2*np.kron(I,Z)
    rho=np.diag([1.,0,0,0]).astype(complex)
    stages=[(.4,.8,-.3),(.6,-.2,.7)]
    exact=rho.copy(); order=12; coeff=[rho.copy()]+[np.zeros_like(rho) for _ in range(order)]
    A=0.
    for t,e1,e2 in stages:
        D=e1*D1+e2*D2
        U=expm(1j*t*D); exact=U@exact@U.conj().T
        A+=2*t*(abs(e1)*np.linalg.norm(D1,2)+abs(e2)*np.linalg.norm(D2,2))
        out=[np.zeros_like(rho) for _ in coeff]
        for j,c in enumerate(coeff):
            term=c.copy(); out[j]+=term
            for k in range(1,order-j+1):
                term=1j*t*(D@term-term@D)/k; out[j+k]+=term
        coeff=out
    rows=[]
    for p in [2,4,6,8,10,12]:
        err=float(np.linalg.norm(exact-sum(coeff[:p+1]),ord='nuc'))
        bound=math.exp(A)*A**(p+1)/math.factorial(p+1)
        assert err<=bound+1e-13
        rows.append({'order':p,'error':err,'bound':bound})
    return {'A':A,'rows':rows,'scope':'floating-point noncommuting drive test'}

def feedback():
    # Spatially constant Maxwell E on the unit torus; H=0, profile f=e_x.
    # Material H0=Z/2, D=X. Exact E+Tr(D rho) constant.
    H0=Z/2; D=X; rho0=np.array([[1,0],[0,0]],complex); E0=.7
    def deriv(t,x):
        E=x[0].real; rho=x[1:].reshape(2,2); H=H0-E*D
        drho=-1j*(H@rho-rho@H)
        dE=-np.trace(D@drho).real
        return np.r_[dE,drho.ravel()]
    sol=solve_ivp(deriv,(0,30),np.r_[E0,rho0.ravel()],rtol=2e-11,atol=2e-13,t_eval=np.linspace(0,30,301))
    assert sol.success
    energies=[]; fluxes=[]; traces=[]
    for x in sol.y.T:
        E=x[0].real; rho=x[1:].reshape(2,2)
        energies.append(E*E/2+np.trace(H0@rho).real)
        fluxes.append(E+np.trace(D@rho).real)
        traces.append(np.trace(rho).real)
    errors=[max(abs(np.asarray(y)-y[0])) for y in (energies,fluxes,traces)]
    assert max(errors)<1e-8
    return {'max_energy_drift':float(errors[0]),'max_uniform_displacement_drift':float(errors[1]),'max_trace_drift':float(errors[2]),'scope':'floating-point spatially constant test; not a PDE computation'}

def kronall(xs):
    out=np.array([[1.]],complex)
    for x in xs: out=np.kron(out,x)
    return out

def reset():
    N=3; d=2**N; gamma=2.; J=.03; drive=.08; damp=.04
    def site(o,i): return kronall([o if j==i else I for j in range(N)])
    H=sum(drive*site(X,i) for i in range(N))+sum(J*site(X,i)@site(X,i+1) for i in range(N-1))
    jumps=[math.sqrt(damp)*site(np.array([[0,1],[0,0]],complex),i) for i in range(N)]
    pauli=[[site(o,i) for o in (I,X,Y,Z)] for i in range(N)]
    def L(rho):
        out=-1j*(H@rho-rho@H)
        for ops in pauli: out+=gamma*(sum(o@rho@o for o in ops)/4-rho)
        for b in jumps:
            bb=b.conj().T@b; out+=b@rho@b.conj().T-(bb@rho+rho@bb)/2
        return out
    Lmat=np.zeros((d*d,d*d),complex)
    for i in range(d*d):
        a=np.zeros((d,d),complex); a.flat[i]=1
        Lmat[:,i]=L(a).ravel()
    ev=np.linalg.eigvals(Lmat); ev=sorted(ev,key=lambda x:x.real,reverse=True)
    C0=2*(2*drive+2*damp+2*2*2*J); lam=gamma-C0
    assert abs(ev[0])<1e-10 and -ev[1].real>=lam-1e-9
    # Verify stationary solution and deviation from maximally mixed state.
    M=Lmat.copy(); rhs=np.zeros(d*d,complex); M[0,:]=np.eye(d).ravel(); rhs[0]=1
    rho=np.linalg.solve(M,rhs).reshape(d,d)
    residual=np.linalg.norm(L(rho)); assert residual<1e-10
    assert np.linalg.eigvalsh(rho).min()>0
    return {'sites':N,'gamma':gamma,'C0_upper':C0,'mixing_rate_lower':lam,'computed_spectral_gap':float(-ev[1].real),'stationarity_residual':float(residual),'stationary_distance_from_identity_over_d':float(np.linalg.norm(rho-np.eye(d)/d,ord='nuc')),'scope':'floating-point finite-dimensional spectrum, not a proof of infinite-volume mixing'}

def bus():
    a=.2; G=1.; theta=math.pi/4; rows=[]
    for gamma in [1e-3,1e-4,1e-5,1e-6,1e-7,1e-8]:
        T=theta/G*math.sqrt(a/gamma); v=theta/T
        M=np.array([[0,-v,0],[v,0,-1j*G],[0,-1j*G,-a]],complex)
        d=expm(T*M)[0,0]; F=math.exp(-2*gamma*T)*abs(d)**2
        leading=math.pi*math.sqrt(a*gamma)/G
        assert 0<=F<=1
        rows.append({'gamma':gamma,'time':T,'fidelity':float(F),'deficit':float(1-F),'leading_deficit':leading,'ratio':float((1-F)/leading)})
    assert abs(rows[-1]['ratio']-1)<.01
    return {'a':a,'G':G,'rows':rows,'scope':'floating-point achieved dark-rotation fidelity, not a numerical global optimum'}

def main():
    res={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'remote_solver':False},'BV':bv(),'budget':budget(),'nonlinear':nonlinear(),'feedback':feedback(),'reset':reset(),'common_loss_bus':bus()}
    (ROOT/'results_r5.json').write_text(json.dumps(res,indent=2)+'\n')
    tex=[r'\begin{table}[htbp]\centering\small',r'\begin{tabular}{rrr}\toprule Order & Trace-norm error & Analytic bound\\\midrule']
    for r in res['nonlinear']['rows']: tex.append(f"{r['order']} & {r['error']:.6e} & {r['bound']:.6e} "+r'\\')
    tex += [r'\bottomrule\end{tabular}',r'\caption{Floating-point all-order response checks for two noncommuting drives. Bounds follow from Theorem \ref{nonlinear5}.}',r'\end{table}',r'\begin{table}[htbp]\centering\small',r'\begin{tabular}{rrrr}\toprule $\gamma$ & $T_*$ & Achieved $F$ & Deficit / leading term\\\midrule']
    for r in res['common_loss_bus']['rows']: tex.append(f"{r['gamma']:.0e} & {r['time']:.4f} & {r['fidelity']:.9f} & {r['ratio']:.7f} "+r'\\')
    tex += [r'\bottomrule\end{tabular}',r'\caption{Common-loss dark rotation at the leading optimal time, $G=1$, $a=0.2$. These are attained trial fidelities, not independently computed global optima.}',r'\end{table}',r'\noindent The rational longitudinal Maxwell two-frequency benchmark has exact minimum mismatch $3/100$. The feasible finite-grid upper bound is '+f"${res['BV']['best_grid_mismatch']['decimal']:.10f}$ (rounded display). "+r'The exact rational enclosure of the hard-budget qubit example is in the JSON file; both endpoints display as '+f"${res['budget']['fidelity_lower']['decimal']:.12f}$. "+r'The spatially constant nonlinear-feedback example has observed energy drift '+f"${res['feedback']['max_energy_drift']:.3e}$, "+r'and the driven three-site reset example has a spectral gap '+f"${res['reset']['computed_spectral_gap']:.9f}$ "+r'against the sufficient mixing-rate lower bound '+f"${res['reset']['mixing_rate_lower']:.4f}$. "+r'The latter two checks are floating-point, not interval enclosures.']
    (ROOT/'r5_results.tex').write_text('\n'.join(tex)+'\n')
    print(json.dumps(res,indent=2))
    print('All six R5 verification groups: PASS')
if __name__=='__main__': main()

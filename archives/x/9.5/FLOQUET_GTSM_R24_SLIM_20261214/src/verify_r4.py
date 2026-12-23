#!/usr/bin/env python3
"""R4: continuous finite-amplitude exchange-loop, exact lab and rotating-frame tests.

The analytic inequalities are proved in main.tex. These are independent,
finite-dimensional floating-point cross-checks, not theorem certificates.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm, logm
from scipy.integrate import solve_ivp, simpson

ROOT=Path(__file__).resolve().parents[1]
I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.array([[1,0],[0,-1]],complex)

def on_qubits(paulis):
    result=np.array([[1]],complex)
    for p in paulis:
        result=np.kron(result,p)
    return result

def one(n,index,mat):
    mats=[I2]*n
    mats[index]=mat
    return on_qubits(mats)

def local2(n,i,m1,k,m2):
    mats=[I2]*n
    mats[i]=m1; mats[k]=m2
    return on_qubits(mats)

def comm(A,B): return A@B-B@A

def ex(psi,A): return float(np.real(np.vdot(psi,A@psi)))

def random_state(dim,seed):
    gen=np.random.default_rng(seed)
    z=gen.normal(size=dim)+1j*gen.normal(size=dim)
    return z/np.linalg.norm(z)

def model(L=3, J=0.7, h=0.6, delta=0.2):
    assert L>=3
    n=2*L; dim=2**n
    Xq=[one(n,i,X) for i in range(n)]
    Zq=[one(n,i,Z) for i in range(n)]
    Yq=[one(n,i,Y) for i in range(n)]
    Sx=[0.5*(Xq[2*r]+Xq[2*r+1]) for r in range(L)]
    H0=complex(0)*np.eye(dim,dtype=complex)
    for r in range(L):
        H0+=J*(Sx[r]@Sx[(r+1)%L])+h*Sx[r]+delta*(Zq[2*r]@Zq[2*r+1])
    D=sum((Zq[2*r]-Zq[2*r+1])/2 for r in range(L))
    swaps=[]
    for r in range(L):
        i=2*r;k=i+1
        swaps.append(0.5*(np.eye(dim)+local2(n,i,X,k,X)+local2(n,i,Y,k,Y)+local2(n,i,Z,k,Z)))
    K=sum((np.eye(dim)-swap)/2 for swap in swaps)
    M=np.eye(dim,dtype=complex)
    for swap in swaps:M=M@swap
    Q=1j*comm(K,D)
    j=2*abs(J)+abs(h)+abs(delta)
    assert np.linalg.norm(comm(K,H0),ord=2)<2e-13
    assert np.linalg.norm(comm(H0,D),ord=2)>1e-3
    assert np.linalg.norm(M@D@M+D,ord=2)<2e-13
    assert np.linalg.norm(1j*comm(K,Q)+D,ord=2)<2e-13
    return {'H0':H0,'D':D,'Q':Q,'K':K,'M':M,'Zq':Zq,'L':L,'j':j,'n':n,'dim':dim,
            'couplings':dict(J=J,h=h,delta=delta)}

def theta(t,T):
    # The full control loop is time-palindromic and periodic in its derivative.
    x=(t/T) % 1.0
    if t>0 and abs(x)<1e-13: x=1.0
    return 4*np.pi*x if x<=0.5 else 4*np.pi*(1-x)

def f_moments(t,T,eps):
    x=t/T
    p=np.pi
    sn=np.sin(4*p*x);cs=np.cos(4*p*x)
    sgn=1 if x<=.5 else -1
    f=np.array([eps*cs,eps*sgn*sn])
    F1=eps*T*sn/(4*p);F2=eps*T*sgn*(1-cs)/(4*p)
    P1=eps*T*T*(1-cs)/(16*p*p)
    P2=eps*T*T*((x-sn/(4*p))/(4*p) if x<=.5 else (1-x+sn/(4*p))/(4*p))
    K11=.5*F1*F1;K22=.5*F2*F2
    K12=eps*eps*T*T*(x/(8*p)-np.sin(8*p*x)/(64*p*p) if x<=.5 else (1-x)/(8*p)+np.sin(8*p*x)/(64*p*p))
    K21=F1*F2-K12
    return f,np.array([F1,F2]),np.array([P1,P2]),np.array([[K11,K12],[K21,K22]])

def constant(j,eps):
    J=j+np.sqrt(2)*eps
    return (30*(1+np.pi)/np.pi**2)*eps*j*j*J+(18*(2+np.pi+np.pi**2)/np.pi**3)*eps*eps*j*J

def noise_weight(j,eps,T):
    p=np.pi
    return (2*j+9*eps*j*T/p+12*eps*j*j*T*T*(1/p**2+1/p)
            +72*eps*eps*j*T*T*(9/(32*p*p)+1/(8*p)))

def step_rot(m,psi,eps,T,rtol=6e-12,atol=7e-14,dense=False):
    H0=m['H0'];D=m['D'];Q=m['Q']
    segs=[]
    for a,b in ((0,T/2),(T/2,T)):
        def f(t,psi):
            v=f_moments(t,T,eps)[0]
            return -1j*(H0@psi+v[0]*(D@psi)+v[1]*(Q@psi))
        sol=solve_ivp(f,(a,b),psi,method='DOP853',rtol=rtol,atol=atol,dense_output=dense)
        assert sol.success,sol.message
        psi=sol.y[:,-1]
        segs.append(sol)
    return psi,segs

def lab_cycle(m,psi,eps,T):
    H0=m['H0'];D=m['D'];K=m['K']
    amp=4*np.pi/T
    return expm(-1j*(H0+eps*D-amp*K)*T/2)@expm(-1j*(H0+eps*D+amp*K)*T/2)@psi

def ibp_test(m,psi0,eps,omega=41.0):
    T=2*np.pi/omega
    final,segs=step_rot(m,psi0,eps,T,dense=True)
    H0=m['H0'];Ds=[m['D'],m['Q']]
    C=[1j*comm(D,H0) for D in Ds]
    A=[1j*comm(H0,Ca) for Ca in C]
    B=[[1j*comm(Ds[b],C[a]) for b in range(2)] for a in range(2)]
    # preassemble all commutators with the stationary basis, so integral is
    # evaluated independently of endpoint energy values.
    basis=[H0]+Ds
    matA=[[1j*comm(H,Aa) for H in basis] for Aa in A]
    matB=[[[1j*comm(H,B[a][b]) for H in basis] for b in range(2)] for a in range(2)]
    integrals=[]
    for idx,(ta,tb) in enumerate(((0,T/2),(T/2,T))):
        times=np.linspace(ta,tb,1201)
        allstates=segs[idx].sol(times).T
        vals=[]
        for t,psi in zip(times,allstates):
            f,F,P,K=f_moments(t,T,eps)
            weights=np.array([1.,*f])
            v=0.
            for a in range(2):
                v+=P[a]*sum(w*ex(psi,Ai) for w,Ai in zip(weights,matA[a]))
                for b in range(2):
                    v+=K[a,b]*sum(w*ex(psi,Bi) for w,Bi in zip(weights,matB[a][b]))
            vals.append(v)
        integrals.append(float(simpson(vals,x=times)))
    lhs=ex(final,H0)-ex(psi0,H0)
    rhs=sum(integrals)
    gap=abs(lhs-rhs)
    assert gap<5e-9,('integration identity failed',lhs,rhs,gap)
    return {'omega':omega,'exact_energy_difference':lhs,'two_primitive_integral':rhs,
            'absolute_quadrature_discrepancy':gap,'quadrature_nodes':2402}

def noise_test(m,psi0,eps,omega=37.,seed=20261116):
    L=m['L'];T=2*np.pi/omega;tf=2*T
    sigma=.03;gamma=3.1
    rng=np.random.default_rng(seed)
    ns=480
    tnodes=np.linspace(0,tf,ns+1);dt=tf/ns
    xi=np.zeros((L,ns+1));xi[:,0]=sigma*rng.standard_normal(L)
    rho=np.exp(-gamma*dt)
    for k in range(ns):xi[:,k+1]=rho*xi[:,k]+sigma*np.sqrt(1-rho*rho)*rng.standard_normal(L)
    H0=m['H0'];D=m['D'];K=m['K']
    def rhs(t,psi):
        angle_rate=4*np.pi/T if (t%T)<T/2 else -4*np.pi/T
        Hpsi=H0@psi+eps*D@psi+angle_rate*K@psi
        for r in range(L):
            Hpsi+=np.interp(t,tnodes,xi[r])* (m['Zq'][2*r]@psi)
        return -1j*Hpsi
    psi=psi0.copy();steps=[]
    # Avoid a time step spanning a piecewise constant control jump.
    for a,b in ((0,T/2),(T/2,T),(T,3*T/2),(3*T/2,2*T)):
        sol=solve_ivp(rhs,(a,b),psi,method='DOP853',rtol=4e-10,atol=1e-12,
                      max_step=dt)
        assert sol.success
        psi=sol.y[:,-1];steps.append(len(sol.t))
    E=abs(ex(psi,H0)-ex(psi0,H0))/L
    # Integral of abs(linear interpolation), exact in each interval.
    def piece(a,b):
        if a*b>=0:return .5*dt*(abs(a)+abs(b))
        return .5*dt*(a*a+b*b)/(abs(a)+abs(b))
    total=sum(piece(xi[r,k],xi[r,k+1]) for r in range(L) for k in range(ns))
    bound=constant(m['j'],eps)*T*T*tf+noise_weight(m['j'],eps,T)*total/L
    assert E<=bound+1e-10
    return {'omega':omega,'cycles':2,'noise':'stationary OU samples with piecewise-linear interpolation (pathwise test)',
            'sigma':sigma,'gamma':gamma,'seed':seed,'noise_skeleton_nodes':ns+1,
            'sample_abs_energy_density_change':E,'sample_exact_abs_noise_integral_per_rung':total/L,
            'sample_pathwise_upper':bound,'solver_segment_steps':steps}

def main():
    m=model();eps=.4;H0=m['H0'];D=m['D'];K=m['K'];L=m['L'];j=m['j']
    psi=random_state(m['dim'],20261116)
    out={'version':'R4','periodic_model':'two-channel locally swap-invariant interacting ring',
        'L':L,'n_qubits':2*L,'local_strength_j':j,'eps':eps,
        'control_max_over_omega':2.0,'H0_K_commutator_opnorm':float(np.linalg.norm(comm(H0,K),ord=2)),
        'D_H0_commutator_opnorm':float(np.linalg.norm(comm(D,H0),ord=2)),
        'energy_bound_rate_constant':constant(j,eps),'frequency_scan':[]}
    for omega in (12.,24.,48.,96.,192.,384.):
        T=2*np.pi/omega;P=ex(psi,H0)
        U=expm(-1j*(H0+eps*D-4*np.pi/T*K)*T/2)@expm(-1j*(H0+eps*D+4*np.pi/T*K)*T/2)
        row={'omega':omega,'period':T,'control_local_amplitude':4*np.pi/T,'cycles':[]}
        for n in (1,2,4):
            last=np.linalg.matrix_power(U,n)@psi
            drift=abs(ex(last,H0)-P)/L
            upper=constant(j,eps)*T*T*(n*T)
            assert drift <=upper+1e-10,(omega,n,drift,upper)
            row['cycles'].append({'n':n,'energy_density_change':drift,'proved_upper':upper})
        # Static laboratory imperfection without any control, for diagnostics only.
        bare=expm(-1j*(H0+eps*D)*T)@psi
        row['bare_one_cycle_energy_density_change']=abs(ex(bare,H0)-P)/L
        out['frequency_scan'].append(row)
    omega=41.;T=2*np.pi/omega
    rot,_=step_rot(m,psi,eps,T)
    lab=lab_cycle(m,psi,eps,T)
    out['finite_volume_floquet_log']=[]
    for om in (192.,384.,768.):
        TT=2*np.pi/om
        AA=L*(j+np.sqrt(2)*eps)*TT
        r=np.log(1.5)/AA
        assert r>1
        Uf=(expm(-1j*(H0+eps*D-4*np.pi/TT*K)*TT/2)@
            expm(-1j*(H0+eps*D+4*np.pi/TT*K)*TT/2))
        HF=1j*logm(Uf)/TT
        HF=(HF+HF.conj().T)/2
        diff=float(np.linalg.norm(HF-H0,ord=2))
        bound=np.log(2)/TT*r**-3/(1-1/r)
        assert diff <bound+1e-10,(om,diff,bound)
        out['finite_volume_floquet_log'].append({'omega':om,'global_action_upper':AA,'radius_r':r,
            'exact_log_error_opnorm':diff,'proved_bound':bound})
    out['frame_test']={'omega':omega,'lab_vs_rotating_state_norm':float(np.linalg.norm(lab-rot)),
                       'lab_and_rotating_energy_difference':abs(ex(lab,H0)-ex(rot,H0)),
                       'R_quarter_equals_M_error':float(np.linalg.norm(expm(-1j*np.pi*K)-m['M'],ord=2)),
                       'R_half_equals_identity_error':float(np.linalg.norm(expm(-1j*2*np.pi*K)-np.eye(m['dim']),ord=2)),
                       'R_period_equals_identity_error':0.}
    assert out['frame_test']['lab_vs_rotating_state_norm']<5e-10,out['frame_test']
    out['exact_primitive_identity']=ibp_test(m,psi,eps,omega=41.)
    out['noise_path_test']=noise_test(m,psi,eps,omega=37.)
    (ROOT/'results'/'verification_r4.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()

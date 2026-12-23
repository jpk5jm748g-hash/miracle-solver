"""R4 reproducibility: exact rational certificates + local floating-point checks.
No remote solver, device data, or external service. Run from the archive directory.
"""
from fractions import Fraction as Q
from pathlib import Path
import json, math, platform, sys
import numpy as np
import scipy
from scipy.linalg import expm, eigvalsh

ROOT = Path(__file__).resolve().parent

def qrecord(x):
    return {'exact': str(x), 'decimal': float(x)}

def solve_fraction(A, b):
    """Exact Gaussian elimination on a nonsingular rational matrix."""
    A = [list(row)+[rhs] for row,rhs in zip(A,b)]
    n=len(A)
    for k in range(n):
        i=next(i for i in range(k,n) if A[i][k])
        A[k],A[i]=A[i],A[k]
        a=A[k][k]; A[k]=[v/a for v in A[k]]
        for i in range(k+1,n):
            a=A[i][k]
            if a: A[i]=[u-a*v for u,v in zip(A[i],A[k])]
    x=[Q(0)]*n
    for i in range(n-1,-1,-1):
        x[i]=A[i][-1]-sum(A[i][j]*x[j] for j in range(i+1,n))
    return x

def maxwell(M):
    """1D transverse invariant sector of periodic T^3 Maxwell at k=1.
    eps=2+i+1/4(e^ix+e^-ix), f=e_y, normalized measure.
    All Fourier amplitudes, Galerkin residuals, and squared error bounds exact.
    """
    ns=list(range(-M,M+1)); N=len(ns)
    A=[[Q(0) for _ in range(2*N)] for _ in range(2*N)]
    rhs=[Q(0)]*(2*N); rhs[M]=Q(1)
    for j,n in enumerate(ns):
        A[j][j]=A[j+N][j+N]=Q(n*n-2)
        A[j][j+N]=Q(1); A[j+N][j]=Q(-1)
        for k in (j-1,j+1):
            if 0<=k<N:
                A[j][k]=A[j+N][k+N]=Q(-1,4)
    sol=solve_fraction(A,rhs)
    assert [sum(a*x for a,x in zip(row,sol)) for row in A]==rhs
    re,im=sol[:N],sol[N:]
    # r1=0, r2 nonzero only at n=+- (M+1). K^2=26.
    res2=(re[0]**2+im[0]**2+re[-1]**2+im[-1]**2)/16
    err2=26*res2
    return re[M],im[M],res2,err2

def microscopic():
    # Oscillator strength measure, units chosen for test; total s0=1.
    frequencies=[Q(2),Q(5),Q(9)]; weights=[Q(1,2),Q(3,10),Q(1,5)]
    z=Q(1); Omega=Q(5); W=Q(1)
    alpha=sum(w/(nu*nu-z*z) for w,nu in zip(weights,frequencies))
    jj=sum(w*nu*nu/(nu*nu-z*z) for w,nu in zip(weights,frequencies))
    assert jj-sum(weights)==z*z*alpha
    tail=alpha-weights[0]/(frequencies[0]**2-z*z)
    bound=sum(weights[1:])/(Omega**2-W**2)
    assert 0<=tail<=bound
    return {'alpha':qrecord(alpha),'tail':qrecord(tail),'bound':qrecord(bound),'ward_identity_exact':True}

def density_tail():
    # local Q=photon number + saturated emitter excitation, z=1/2
    z=Q(1,2); t=Q(3,2); p0=(1-z)/(1+z)
    def sum_from(n,x):
        return x**n*((n+1)**2/(1-x)+2*(n+1)*x/(1-x)**2+x*(1+x)/(1-x)**3)
    moment=p0+2*p0*sum_from(1,z*t)
    rows=[]
    for K in [4,8,16,32]:
        exact=2*p0*sum_from(K+1,z)
        bound=moment/t**K
        assert exact<=bound
        rows.append({'K':K,'tail':qrecord(exact),'bound':qrecord(bound)})
    return {'local_density':qrecord(z/(1-z)+z/(1+z)),'tilted_moment':qrecord(moment),'rows':rows}

def bus():
    a=0.2; G=1.; th=math.pi/4; constant=2*a*th**2/G**2
    rows=[]
    for T in [64,256,1024,4096,16384]:
        v=th/T
        M=np.array([[0,-v,0],[v,0,-1j*G],[0,-1j*G,-a]],complex)
        state=expm(T*M)[:,0]
        F=abs(state[0])**2; deficit=1-F
        finite_lower=2*a/G**2*max(0,F-(3*G*deficit/(2*a))**(2/3))*max(0,th-math.acos(math.sqrt(F)))**2
        assert 0<=F<=1 and T*deficit>=finite_lower-1e-9
        rows.append({'T':T,'F':F,'scaled_deficit':T*deficit,'finite_converse':finite_lower,'relative_to_limit':T*deficit/constant})
    assert abs(rows[-1]['relative_to_limit']-1)<0.002
    return {'a':a,'G':G,'leading_constant':constant,'rows':rows,'arithmetic':'floating point dense matrix exponential'}

def reset():
    # Test ONLY a finite local truncation: Q=0 or 1, with one spin and one photon state.
    # Weighted dissipative gap of reset + number conserving Hamiltonian.
    p=np.array([.5,.25,.25]); q=np.array([0,1,1]); d=3; D=d*d
    rho=np.kron(p,p); total=np.add.outer(q,q).reshape(-1)
    H=np.zeros((D,D))
    for i in range(D):
        for j in range(D):
            if total[i]==total[j]: H[i,j]=1/(1+abs(i-j))
    rates=[.7,1.1]
    def E(A,site):
        a=A.reshape(d,d,d,d)
        if site==0:
            m=sum(p[i]*a[i,:,i,:] for i in range(d))
            return np.kron(np.eye(d),m)
        m=sum(p[i]*a[:,i,:,i] for i in range(d))
        return np.kron(m,np.eye(d))
    def gen(A):
        return 1j*(H@A-A@H)+sum(g*(E(A,i)-A) for i,g in enumerate(rates))
    L=np.zeros((D*D,D*D),complex)
    for j in range(D*D):
        b=np.zeros((D,D),complex); b.flat[j]=1
        L[:,j]=gen(b).reshape(-1)
    w=np.sqrt(np.tile(rho,D)); Lw=w[:,None]*L/w[None,:]
    herm=(Lw+Lw.conj().T)/2
    eigen=eigvalsh(herm)
    staterr=np.linalg.norm(rho[:,None]*H-H*rho[None,:])
    assert abs(eigen[-1])<1e-12 and abs(eigen[-2]+min(rates))<1e-12
    assert staterr<1e-12 and np.linalg.norm(gen(np.eye(D)))<1e-12
    return {'local_dimension':d,'sites':2,'expected_gap':min(rates),'observed_weighted_dissipative_gap':float(-eigen[-2]),'stationarity_commutator_norm':float(staterr),'arithmetic':'floating point finite truncation'}

def main():
    rows=[]; prev=None
    for M in [1,2,3,4,5,6]:
        re,im,r2,e2=maxwell(M)
        if prev is not None:
            # Exact overlap test for the two complex response disks.
            diff2=(re-prev[0])**2+(im-prev[1])**2
            gap=diff2-prev[2]-e2
            assert gap<=0 or gap**2<=4*prev[2]*e2
            assert e2<prev[2]
        prev=(re,im,e2)
        rows.append({'M':M,'central_re':qrecord(re),'central_im':qrecord(im),'residual_squared':qrecord(r2),'field_error_bound_squared':qrecord(e2),'field_error_bound_display':math.sqrt(float(e2))})
    out={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'platform':platform.platform(),'remote_solver':False},'maxwell':rows,'microscopic':microscopic(),'density_tail':density_tail(),'bus':bus(),'reset':reset()}
    (ROOT/'results_r4.json').write_text(json.dumps(out,indent=2)+'\n')
    # Numerical renderings of exact rational bounds: exact values in JSON, not rounded enclosures here.
    tex=[r'\begin{table}[htbp]\centering\small',r'\begin{tabular}{rrrr}\toprule Cutoff $M$ & $\re u_0$ & $\im u_0$ & Field error bound\\\midrule']
    for row in rows:
        tex.append(f"{row['M']} & {row['central_re']['decimal']:.9f} & {row['central_im']['decimal']:.9f} & {row['field_error_bound_display']:.6e} "+r'\\')
    tex += [r'\bottomrule\end{tabular}',r'\caption{Exact rational periodic Maxwell certificate; decimal renderings of the exact bounds. The full squared enclosures are in the JSON file. The field norm includes the curl.}',r'\end{table}',r'\begin{table}[htbp]\centering\small',r'\begin{tabular}{rrr}\toprule $T$ & $F(T)$ & $T(1-F(T))$\\\midrule']
    for row in out['bus']['rows']:
        tex.append(f"{row['T']} & {row['F']:.10f} & {row['scaled_deficit']:.9f} "+r'\\')
    tex += [r'\bottomrule\end{tabular}',r'\caption{Floating-point dark-state rotation check at $G=1$, $a_0=0.2$. The exact limiting scaled deficit is $\pi^2/40\approx0.2467401100$.}',r'\end{table}']
    (ROOT/'r4_results.tex').write_text('\n'.join(tex)+'\n')
    print('R4 exact rational Maxwell, microscopic current/tail, and fugacity tail: PASS')
    print('R4 floating-point multimode converse/single-bus asymptotic and reset check: PASS')
    print(json.dumps({'maxwell_M6':rows[-1],'bus_last':out['bus']['rows'][-1],'reset':out['reset'],'environment':out['environment']},indent=2))

if __name__=='__main__': main()

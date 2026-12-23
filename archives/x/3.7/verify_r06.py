#!/usr/bin/env python3
"""R06: analytic interval bounds, exact integer Fourier shifts, finite quantum cross-checks.
No specialist solver; numerical eigensolutions are diagnostics, not proof certificates.
"""
from fractions import Fraction as Q
from itertools import product
import contextlib,io,json,math,platform
import numpy as np
from scipy.linalg import expm
import scipy
with contextlib.redirect_stdout(io.StringIO()):
    from verify_r03 import ln,disp

def thermal(e,b):
    z=b*np.asarray(e); p=np.exp(z-z.max()); return p/p.sum()
def entropy(p):
    p=np.asarray(p).real; p=p[p>1e-15]; return float(-p@np.log(p))
def opnorm(A):return float(np.linalg.norm(A,2))
def Fmat(D):
    a=np.arange(D);return np.exp(2j*np.pi*np.outer(a,a)/D)/np.sqrt(D)
def shift(D,s):
    # S_s[l,j]=D^-1 sum exp(2 pi i k (j+s-l)/D)
    F=Fmat(D); return F.conj().T@(np.exp(2j*np.pi*np.arange(D)*s/D)[:,None]*F)
# Exact integer permutation checks: exponent orthogonality implies cyclic shift.
# These test integer indices, inverse maps and no-wrap energy conservation exactly.
exact=wrap=0
for D in (8,16,32,64,128):
    for E in range(-D//4,D//4+1):
        for j in range(D):
            jp=(j+2*E)%D
            assert (jp-2*E)%D==j
            if 0<=j+2*E<D: assert -E+jp==E+j; exact+=1
            else: assert (-E+jp)-(E+j) in (-D,D);wrap+=1
# Numerical Fourier tails, all offsets including near grid boundaries. Bounds
# analytically follow from sin(pi d/D)>=2d/D; these checks are independent diagnostics.
tailchecks=0;max_normerr=0.;max_tail_slack=-float("inf");max_mean_slack=-float("inf")
for D in (8,16,32,64,128,256):
    for u in (0.,.001,.125,.25,.499,.5,.875,.999):
        for n in (0,1,D//2,D-1):
            s=n+u
            p=np.abs(np.fft.fft(np.exp(2j*np.pi*np.arange(D)*s/D))/D)**2
            d=np.abs((np.arange(D)-s+D/2)%D-D/2)
            max_normerr=max(max_normerr,abs(p.sum()-1))
            for r in range(2,D//2+1):
                err=float(p[d>=r].sum()-1/(2*(r-1)))
                max_tail_slack=max(max_tail_slack,err);assert err<1e-12;tailchecks+=1
            err=float(p@d-(1.5+.5*math.log(D)));max_mean_slack=max(max_mean_slack,err);assert err<1e-12
# Rigorous rational endpoints. b=1 energy units; ln cosh(bh)>=a0/2.
J=Q(1,20);h=Q(4,5);delta=Q(1,10);a0=4*h*h/(4+h*h);c=a0/4
# e^-x <= 1/(1+x+x^2/2), exact rational.
def expupper(x): return 1/(1+x+x*x/2)
rows=[]
for L in (8,16,32,64,128,256,512,1024):
    N=L**3;B=(3*J+h)*N;A=a0*N;r=math.floor(2*c*N/delta)
    D=1<<(math.ceil(2*B/delta)+3*r+1).bit_length();q=D.bit_length()-1
    assert r>=2 and D>=math.ceil(2*B/delta)+3*r+2
    K=delta*(D-1)+2*B;logD=ln(D)[1]
    p_bad=expupper(c*N)+expupper(delta*(r+1))
    CE=delta*(Q(3,2)+logD/2+Q(D,2*(r-1)))+K*p_bad
    epsilon=Q(1,N);workerr=CE+K*epsilon
    loss=CE+delta*(D-1)*epsilon+logD
    lower=(A-loss)/(A+workerr)
    # r_T steps per controlled binary time, pi^2<10.
    comm=12*J*h*N
    rt=math.ceil(comm*40/(3*delta*delta*epsilon))
    controlled=8*N*q*rt
    assert lower>0 and rt>=1
    rows.append(dict(L=L,N=N,D=D,q=q,r=r,bA_lower=float(A),bCE_upper=float(CE),bwork_error_upper=float(workerr),bBattery_loss_upper=float(loss),bad_probability_upper=float(p_bad),net_input_efficiency_lower=disp((lower,lower)),trotter_operator_error=float(epsilon),trotter_steps_per_bit=rt,controlled_Pauli_rotations_upper=controlled))
# Noncommuting full Hamiltonian on small even periodic rings. No rounding.
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);I=np.eye(2)
def kron(a):
    v=np.array([[1.]])
    for x in a:v=np.kron(v,x)
    return v
ring=[]
for n in (2,4,6,8):
    j0=.55;h0=.8;b=1.;de=.37; d=2**n
    edges=sorted({tuple(sorted((i,(i+1)%n))) for i in range(n)})
    HZ=sum((j0*kron([Z if k in e else I for k in range(n)]) for e in edges),np.zeros((d,d),complex))
    HX=sum((h0*kron([X if k==i else I for k in range(n)]) for i in range(n)),np.zeros((d,d),complex))
    H=HZ+HX;R=kron([Y if i%2==0 else Z for i in range(n)]);assert opnorm(R@H@R+H)<1e-12
    e,V=np.linalg.eigh(H);p=thermal(e,b);u=float(p@e);A=2*u
    D=1<<(math.ceil(4*max(abs(e))/de)+3).bit_length();F=Fmat(D);pB=thermal(np.arange(D)*de,-b);B0=np.diag(pB);RB=np.zeros((D,D),complex)
    # Compute conditional translated battery matrices in Fourier basis, using each original Gibbs eigenweight.
    Bhat=F@B0@F.conj().T;idx=np.arange(D)
    for ei,pi in zip(e,p):
        z=np.exp(2j*np.pi*idx*(2*ei/de)/D);RB+=pi*(z[:,None]*Bhat*z.conj()[None,:])
    RB=F.conj().T@RB@F;RB=(RB+RB.conj().T)/2
    prob=np.diag(RB).real;ef=float(prob@(de*idx));eb0=float(pB@(de*idx));dEB=ef-eb0
    SB=entropy(np.linalg.eigvalsh(RB));S0=entropy(pB);dFB=dEB-(SB-S0)/b;W=dEB-A;mut=SB-S0
    assert abs(prob.sum()-1)<1e-12 and np.linalg.eigvalsh(RB).min()>-1e-12 and mut>=-1e-11
    assert abs(A+W-dFB-mut/b)<1e-11
    ring.append(dict(n=n,D=D,source_exergy=A,battery_energy_change=dEB,battery_exergy_change=dFB,signed_drive_work=W,mutual_information=mut,net_input_ratio=dFB/(A+max(W,0)),source_reflection_residual=opnorm(R@H@R+H)))
# Local chain battery: thermal invalid-code weight via exact rational transfer matrix.
# Use exp(-b Delta)=9/10 and exp(-b Lambda)=D^-6 for this independent test.
chain=[];permutation_checks=0
for D in (4,8,16,32,64,128):
    n=D-1; z=Q(9,10); y=Q(1,D**6)
    end0,end1=Q(1),z
    for i in range(1,n):end0,end1=end0+end1,z*(y*end0+end1)
    Zpart=end0+end1;Zcode=sum((z**j for j in range(D)),Q(0));pbad=(Zpart-Zcode)/Zpart
    upper=Q(1,D**2)/(1-Q(1,D**4))
    assert 0<=pbad<=upper
    if D<=16:
        # Extend unary -> binary map by sparse left-composed basis transpositions.
        perm=list(range(1<<n));inv=perm.copy();swaps=0
        for m in range(D):
            a=(1<<m)-1;u=perm[a];v=m
            if u!=v:
                x,y2=inv[u],inv[v];perm[x],perm[y2]=v,u;inv[u],inv[v]=y2,x;swaps+=1
        assert swaps<=D and all(perm[(1<<m)-1]==m for m in range(D))
        assert all(inv[perm[i]]==i for i in range(1<<n));permutation_checks+=1<<n
    chain.append(dict(D=D,invalid_weight=float(pbad),analytic_upper=float(upper),local_spins=n))
# Explicit binary controlled product-formula circuit (4-spin source, 32-level register).
# Check its phase-basis blocks against the exact echo, not a fit to the final Gibbs state.
n=4;d=2**n;D=32;de=.7;q=D.bit_length()-1
HZ=sum((.3*kron([Z if k in (i,(i+1)%n) else I for k in range(n)]) for i in range(n)),np.zeros((d,d),complex))
HX=sum((.7*kron([X if k==i else I for k in range(n)]) for i in range(n)),np.zeros((d,d),complex))
H=HZ+HX;R=kron([Y if i%2==0 else Z for i in range(n)]);comm=opnorm(HZ@HX-HX@HZ)
t=[2*np.pi*(2**j)/(D*de) for j in range(q)];conv=[]
for m in (8,32,128,512):
    U=[np.linalg.matrix_power(expm(1j*tt*HZ/m)@expm(1j*tt*HX/m),m) for tt in t]
    errors=[];invol=[]
    for k in range(D):
        C=np.eye(d,dtype=complex)
        for j in range(q):
            if k>>j&1:C=U[j]@C
        W=C.conj().T@R@C
        C0=expm(1j*H*2*np.pi*k/(D*de));W0=C0.conj().T@R@C0
        errors.append(opnorm(W-W0));invol.append(opnorm(W@W-np.eye(d)))
    bound=comm*sum(tt*tt for tt in t)/m
    assert max(errors)<=bound+1e-10 and max(invol)<1e-10
    conv.append(dict(steps=m,max_operator_error=max(errors),analytic_upper=bound,max_involution_residual=max(invol)))
print(json.dumps(dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),exact_no_wrap_checks=exact,exact_wrap_checks=wrap,fourier_tail_checks=tailchecks,max_fourier_normalization_residual=max_normerr,max_tail_bound_excess=max_tail_slack,max_mean_bound_excess=max_mean_slack,large_scale_rational_bounds=rows,finite_ring_crosschecks=ring,product_formula_convergence=conv,local_chain_battery_exact=chain,encoding_permutation_checks=permutation_checks,notes='Analytic rational endpoints use exact Fraction log and exp upper bounds. Fourier, eigensolution and Trotter checks are floating diagnostics. Gate counts are mathematical upper bounds, not hardware runs.'),indent=2))

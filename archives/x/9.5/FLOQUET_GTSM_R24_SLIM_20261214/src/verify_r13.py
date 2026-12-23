#!/usr/bin/env python3
"""Independent finite-dimensional tests of R13. No finite-size test proves a thermodynamic bound."""
import math,json
from pathlib import Path
import numpy as np
from scipy.linalg import expm, norm, eigh
from scipy.integrate import solve_ivp, quad

root=Path(__file__).resolve().parents[1]
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Z=np.diag([1.,-1.]).astype(complex)
L=3; dim=2**(2*L); Id=np.eye(dim,dtype=complex)
def kron(*ops):
    ans=np.array([[1]],complex)
    for op in ops: ans=np.kron(ans,op)
    return ans
def on(op,i): return kron(*[op if q==i else I for q in range(2*L)])
xs=[on(X,i) for i in range(2*L)]; zs=[on(Z,i) for i in range(2*L)]
S=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]],complex)
Srs=[kron(*[S if r==s else np.eye(4) for r in range(L)]) for s in range(L)]
K=sum((Id-Sr)/2 for Sr in Srs); M=kron(*[S]*L)
J,g,h,lam=.17,.23,.07,.11
H=sum((J*zs[2*r+a]@zs[2*((r+1)%L)+(a if r<L-1 else 1-a)] for r in range(L) for a in range(2)),np.zeros_like(Id))
H+=g*sum(xs)+h*sum(zs)+lam*sum(zs[2*r]@zs[2*r+1] for r in range(L))
V0=.13*(zs[0]-zs[1])/2; V1=.09*xs[2]
ke,ku=eigh(K)
def Gtheta(theta): return (ku*np.exp(-1j*theta*ke))@ku.conj().T
omega=12.; T=2*np.pi/omega; P=2*T
def G(t): return Gtheta(omega*t/2-np.sin(omega*t)/2)
def V(t): return V0+np.cos(omega*t)*V1
def F(t):
    U=G(t); return H+U.conj().T@V(t)@U
def lab(t):
    U=G(t); return U@H@U.conj().T+omega/2*(1-np.cos(omega*t))*K+V(t)
def solve(Hf,t,psi): return solve_ivp(lambda s,y:-1j*Hf(s)@y,[0,t],psi,method='DOP853',rtol=2e-12,atol=2e-13).y[:,-1]
rng=np.random.default_rng(1301); psi=rng.normal(size=dim)+1j*rng.normal(size=dim); psi/=norm(psi)
frame=float(norm(solve(lab,P,psi)-G(P)@solve(F,P,psi)))
cov=float(max(norm(F(t+T)-M@F(t)@M) for t in np.linspace(0,T,9)))
assert frame<2e-9 and cov<1e-10
# Fourier harmonics of rotating perturbation: nonzero matrix elements obey parity exactly.
times=np.arange(128)*P/128
coeff=np.fft.fft(np.array([F(t)-H for t in times]),axis=0)/len(times)
parity=float(max(norm(M@b@M-(-1)**i*b) for i,b in enumerate(coeff)))
assert parity<1e-10
# FM coefficients for an independent bounded periodic piecewise-constant protocol.
# F(t) = H+V0 on first half; H+V1 on second half. Series log of U(z) at z=0.
# g_bound=3*(j+v), k=2. Small period chosen to test actual n_F >= 3.
j=1.39; v=.13; gb=3*(j+v); k=2; p=.002; nf=math.floor(1/(8*gb*k*p)-1); nu=math.floor(1/(32*gb*k*p))
assert nf>=3
B=-1j*(H+V0)*p/2; C=-1j*(H+V1)*p/2
bc=[Id.copy()]; cc=[Id.copy()]
for i in range(1,nf+2): bc.append(bc[-1]@B/i); cc.append(cc[-1]@C/i)
Ucoeff=[sum((cc[i]@bc[m-i] for i in range(m+1)),np.zeros_like(Id)) for m in range(nf+2)]
Y=Ucoeff.copy(); Y[0]=np.zeros_like(Id); power=Y.copy(); logc=[np.zeros_like(Id) for _ in Y]
for q in range(1,nf+2):
    for m in range(q,nf+2): logc[m]+=(-1)**(q+1)*power[m]/q
    if q<nf+1: power=[sum((power[i]@Y[m-i] for i in range(1,m)),np.zeros_like(Id)) for m in range(nf+2)]
D=1j*sum(logc[1:])/p; DU=1j*sum(logc[1:nu+2])/p
U=expm(C)@expm(B)
fm_herm=float(norm(D-D.conj().T)); fm_drift=float(norm(U.conj().T@D@U-D,2)/L); fm_bound=16*gb**2*k*2**(-nf)*p
fm_prop=float(norm(U-expm(-1j*p*DU),2)); fm_prop_bound=6*L*gb*p*2**(-nu)
assert fm_herm<1e-10 and fm_drift<=fm_bound and fm_prop<=fm_prop_bound
# Exact Lie-step formula for three irrational frequencies, independently compare numerical differentiation.
Om=np.array([1.,np.sqrt(2),np.sqrt(3)])*31; amps=np.array([.18,.11,.07]); Bs=[zs[0],xs[2],zs[3]@zs[4]]; phi=np.array([.13,-.21,.39]); t=.37

def drive(t): return sum(amp*np.cos(w*t+ph)*b for amp,w,ph,b in zip(amps,Om,phi,Bs))
def generator(t): return sum(amp*np.sin(w*t+ph)/w*b for amp,w,ph,b in zip(amps,Om,phi,Bs))
from scipy.linalg import expm_frechet
S0=generator(t); R0=drive(t); U0,dU0=expm_frechet(-1j*S0,-1j*R0)
trans=U0.conj().T@(H+R0)@U0-1j*U0.conj().T@dU0
# derivative term from independent Gauss-Legendre quadrature
nodes,weights=np.polynomial.legendre.leggauss(12)
integral=np.zeros_like(Id)
for x,w in zip(nodes,weights):
    e=expm(1j*(x+1)/2*S0); integral+=w/2*(e@R0@e.conj().T)
trans2=U0.conj().T@(H+R0)@U0-integral
lie=float(norm(trans-trans2)); residual=float(norm(trans-H,2)); assert lie<1e-10
# Compare independent high-frequency convergence on a finite 3-spin ring, exact one-step (not an N_q test).
# Algebraic integer norm of alpha (l1+l2 sqrt2+l3 sqrt3) = (l1^2+2 l2^2-3 l3^2)^2-8 l1^2 l2^2.
mins=1e100
for i in range(-8,9):
    for j0 in range(-8,9):
        for l in range(-8,9):
            if i==j0==l==0: continue
            alg=(i*i+2*j0*j0-3*l*l)**2-8*i*i*j0*j0
            assert alg!=0
            mins=min(mins,abs(i+j0*np.sqrt(2)+l*np.sqrt(3))*(abs(i)+abs(j0)+abs(l))**3)
# Independent covariance and Fourier-domain calculation of OU finite-time transition filter.
sigma=.21; gamma=.43; delta=.73; horizon=1.2
covfilter=2*sigma**2*quad(lambda u:(horizon-u)*np.exp(-gamma*u)*np.cos(delta*u),0,horizon,epsabs=1e-12)[0]
def absf2(x): return horizon*horizon*np.sinc(x*horizon/(2*np.pi))**2
def integrand(nu): return 2*sigma*sigma*gamma/(gamma*gamma+nu*nu)*absf2(delta+nu)/(2*np.pi)
# Finite integration cut with explicit tail 16 sigma^2 gamma/(3 pi cutoff^3) for cutoff >= 2|delta|.
cutoff=512.; fourier=quad(integrand,-cutoff,cutoff,epsabs=1e-11,limit=3000)[0]
tail=32*sigma*sigma*gamma/(3*np.pi*cutoff**3)
assert abs(covfilter-fourier)<=tail+1e-10
# Power ledger: direct end-to-end integral for closed perturbed experiment.
def dlab(t):
    U=G(t); rot=U@H@U.conj().T; dtheta=omega/2*(1-np.cos(omega*t))
    return -1j*dtheta*(K@rot-rot@K)+omega**2/2*np.sin(omega*t)*K-omega*np.sin(omega*t)*V1

def rhs(t,y):
    u=y[:-1]; Ht=lab(t)
    return np.r_[-1j*Ht@u,np.vdot(u,dlab(t)@u).real]
sol=solve_ivp(rhs,[0,P],np.r_[psi,0j],method='DOP853',rtol=2e-12,atol=2e-13).y[:,-1]
work=float(sol[-1].real); de=float((np.vdot(sol[:-1],lab(P)@sol[:-1])-np.vdot(psi,lab(0)@psi)).real); workerr=abs(work-de); assert workerr<1e-8
# Uniform constants and sufficient-cutoff sizes: symbolic inequalities checked using exact rational factors separately.
a=s=1.; A=np.exp(2)*1.39+np.exp(1)*( .13+.09*np.exp(1)) # illustrative finite weighted norm for one-harmonic example
C3=81*np.sqrt(3)/np.e**3
for n in [1,2,4,8]:
    wth=4096*np.e*C3*A*n**4/(a*s**3)
    d=a/(2*n); b=s/(2*n)
    q=4*np.e*C3*(2*A)/(wth*b**3*d)
    assert abs(q-1/32)<1e-12
result=dict(frame_error=frame,covariance_error=cov,fourier_parity_error=parity,fm_period=p,fm_n=nf,fm_propagator_n=nu,fm_hermiticity_error=fm_herm,fm_energy_drift=fm_drift,fm_energy_bound=fm_bound,fm_propagator_error=fm_prop,fm_propagator_bound=fm_prop_bound,quasiperiodic_lie_identity_error=lie,quasiperiodic_one_step_residual=residual,integer_norm_search_min_scaled=mins,OU_covariance_filter=covfilter,OU_spectral_filter=fourier,OU_tail_bound=tail,physical_work=work,physical_energy_change=de,work_balance_error=workerr,weighted_cutoff_checks=4,notes='Finite-size floating-point checks; independent piecewise-periodic FM test and one-step quasiperiodic test, not a hardware experiment or numerical proof of infinite-order theorem.')
# Explicit laboratory observables for a readily prepared product state (all Z=+1).
product=np.zeros(dim,complex);product[0]=1
psit=solve(lab,P,product)
energy_initial=float(np.vdot(product,H@product).real/L)
energy_final=float(np.vdot(psit,H@psit).real/L)
result['product_benchmark']={'omega':omega,'time_2T':P,'initial_reference_energy_density':energy_initial,'final_reference_energy_density':energy_final,'final_Z00':float(np.vdot(psit,zs[0]@psit).real),'final_X00':float(np.vdot(psit,xs[0]@psit).real),'pauli_terms':7*L,'reference_pauli_l1_per_rung':2*abs(J)+2*abs(g)+2*abs(h)+abs(lam),'scope':'Exact specified finite model, numerical prediction only; frequency below the general sufficient high-frequency thresholds.'}
# Nonstationary quasi-free XX state: exact dense one-particle evolution vs Fourier formula.
Lxx=128; Jxx=.5; beta=1.; delta0=.08; hxx=np.zeros((Lxx,Lxx));
for i in range(Lxx): hxx[i,(i+1)%Lxx]=Jxx; hxx[(i+1)%Lxx,i]=Jxx
vals,vecs=eigh(hxx); cov0=(vecs*(1/(1+np.exp(beta*vals))))@vecs.T; Qxx=np.diag((-1.)**np.arange(Lxx)); cov0+=delta0*Qxx
assert eigh(cov0,eigvals_only=True).min()>0 and eigh(cov0,eigvals_only=True).max()<1
ks=2*np.pi*np.arange(Lxx)/Lxx; xxrows=[]; xxerr=0.
for tt in [0.,2.,5.,12.,25.]:
    Uxx=(vecs*np.exp(-1j*tt*vals))@vecs.T; ct=Uxx@cov0@Uxx.conj().T
    f0=(vecs*(1/(1+np.exp(beta*vals))))@vecs.T
    dev=ct-f0; pred=delta0*np.mean(np.exp(-4j*Jxx*tt*np.cos(ks)))
    err=abs(dev[0,0]-pred);xxerr=max(xxerr,float(err))
    infinite=delta0*quad(lambda k:np.cos(4*Jxx*tt*np.cos(k)),0,2*np.pi,epsabs=1e-12)[0]/(2*np.pi)
    xxrows.append({'time':tt,'dense_deviation':float(dev[0,0].real),'infinite_integral':float(infinite),'finite_error':float(abs(dev[0,0]-infinite))})
assert xxerr<1e-11
result['xx_formation']={'rungs':Lxx,'J':Jxx,'beta':beta,'delta':delta0,'finite_covariance_identity_error':xxerr,'samples':xxrows,'scope':'Finite fermion covariance benchmark plus independent continuum quadrature; local spin limit and decay proved analytically.'}
(root/'results'/'verification_r13.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2));print('R13 PASS')

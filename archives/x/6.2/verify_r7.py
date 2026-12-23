"""R7 verification. Fractions are exact; numerical checks are not intervals."""
from fractions import Fraction as F
from math import log, sqrt, pi, exp, tanh, cos, atanh, comb
import json, platform
import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.optimize import brentq, minimize_scalar
from scipy.special import xlogy, gammaln, logsumexp
from scipy.sparse import diags, kron, eye, csr_matrix
from scipy.sparse.linalg import expm_multiply
from pathlib import Path
out={"environment":{"python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__},"scope":"exact rational identities and floating-point model checks; no external solver or experiment"}
# 1. Exact projection identity in a rational symmetric matrix example.
D=[[F(1,4),F(1,3)],[F(1,3),F(-1,4)]]; w=F(3,2)
self_defect=(sum(v*v for v in D[0])-D[0][0]**2)/w
assert self_defect==F(2,27)
# Confined particle: full sine-basis x and x^2 matrix elements, exact analytic integrals.
g=.3; omega=1.2; M=4; t=.8
G=g/2; Qmax=G*G/omega; K=2*sqrt(M)*G+Qmax
E0=g*g/omega*(1/12-1/(2*pi*pi)) # ground state <(x-1/2)^2>
assert E0>0

def mat(N, power):
    a=np.arange(1,N+1); diff=a[:,None]-a[None,:]; plus=a[:,None]+a[None,:]
    def coef(n):
        nz=n!=0; y=np.zeros(n.shape,float); parity=np.where(n[nz]%2==0,1.,-1.)
        y[nz]=(parity+(-1 if power==1 else 1))/(pi*n[nz])**2
        if power==2: y[~nz]=1/12
        return y
    return coef(diff)-coef(plus)

def evolve(N,M):
    X=mat(N,1); X2=mat(N,2)
    a=diags(np.sqrt(np.arange(1,M+1)),1,shape=(M+1,M+1),format='csr')
    H=kron(diags(np.arange(1,N+1,dtype=float)**2-1),eye(M+1))+kron(eye(N),omega*diags(np.arange(M+1)))+g*kron(csr_matrix(X),a+a.T)+g*g/omega*kron(csr_matrix(X2),eye(M+1))
    v=np.zeros(N*(M+1),complex); v[0]=1
    return expm_multiply(-1j*t*H.tocsr(),v).reshape(N,M+1)
Nref=40; ref=evolve(Nref,M); rows=[]
for N in [2,4,8,12]:
    v=evolve(N,M); emb=np.zeros_like(ref); emb[:N]=v
    err=float(np.linalg.norm(emb-ref)); bound=(1+t*K)*sqrt(E0/((N+1)**2-1)); ref_bound=(1+t*K)*sqrt(E0/((Nref+1)**2-1)); assert err<=bound+ref_bound+1e-12
    rows.append(dict(N=N,finite_reference_difference=err,exact_model_material_bound=bound,reference_bound=ref_bound))
assert np.linalg.eigvalsh(mat(4,2)-mat(4,1)@mat(4,1)).min()>-1e-13
out['material']={'rational_projection_defect':str(self_defect),'M':M,'Nref':Nref,'G':G,'E0':E0,'T':t,'checks':rows}
# 2. Exact analytic 3D sphere certificate, no full-wave numerical calculation.
q=F(2); kd=F(1,50); r=F(3,4)*kd**2+kd**3/9
assert q*r<1
Mmax=(1+q)/(1-q*r); sphere=Mmax*(kd/2+3*q*r/(3+q))
assert sphere<F(1,25)
# Verify the static compression inverse using rational 2x2 noncommuting example.
# P=(1/2)[[1,1],[1,1]], chi=diag(0,2), R=0, A=[[1,1],[0,2]].
A=[[F(1),F(1)],[F(0),F(2)]]; inv=[[F(1),F(-1,2)],[F(0),F(1,2)]]
assert [[sum(A[i][k]*inv[k][j] for k in range(2)) for j in range(2)] for i in range(2)]==[[F(1),F(0)],[F(0),F(1)]]
out['maxwell']={'q':str(q),'kd':str(kd),'remainder_bound':str(r),'inverse_bound':str(Mmax),'sphere_RMS_absolute_bound':str(sphere),'sphere_RMS_decimal':float(sphere),'kind':'analytic exact rational upper bound, not a simulated field'}
# 3. Equilibrium pressure and stationary magnetization.
def entropy(m):
    p=(1+np.asarray(m))/2
    return -xlogy(p,p)-xlogy(1-p,1-p)
def positive_root(f,slope):
    return brentq(lambda m:f(m)-m,1e-8,1) if slope>1+1e-9 else 0.
K0=1.4; beta=1.; h=0.
ms=positive_root(lambda m:tanh(beta*K0*m),beta*K0)
pinf=float(entropy(ms)+beta*K0*ms**2/2); press=[]
for N in [20,100,400]:
    l=np.arange(N+1); m=2*l/N-1; logb=gammaln(N+1)-gammaln(l+1)-gammaln(N-l+1)
    pN=float(logsumexp(logb+N*beta*K0*m*m/2)/N)
    e=abs(pN-pinf); bound=log(N+1)/N+beta*K0/N+float(entropy(1-1/N)); assert e<=bound
    press.append(dict(N=N,pressure=pN,error=e,bound=bound))
# Two-temperature birth-death, independently construct stationary weights and flow residual.
w=np.array([.4,.6]); betas=np.array([.5,2.]); kcrit=1/float(w@betas); driven=[]
for Kc in [.5,1.2]:
    f=lambda x:float(w@np.tanh(betas*Kc*x)); mstar=positive_root(f,Kc*float(w@betas)); N=400; m=np.linspace(-1,1,N+1); x=m[:-1]+1/N
    fx=np.array([f(z) for z in x]); up=N*(1-m[:-1])/2*(1+fx)/2; down=N*(1+m[1:])/2*(1-fx)/2
    lpi=np.r_[0,np.cumsum(np.log(up)-np.log(down))]; prob=np.exp(lpi-logsumexp(lpi)); residual=np.max(np.abs(prob[:-1]*up-prob[1:]*down)); assert residual<1e-10
    mode=float(abs(m[np.argmax(prob)])); assert abs(mode-mstar)<.035
    driven.append(dict(K=Kc,limit_m=mstar,finite_abs_mode=mode,edge_flux_residual=float(residual)))
# Exact revival formula, independently simulate the thermal driven oscillator on a finite reference cutoff.
N=4; gmem=.2; om=1.; bm=1.1; M1=-4; M2=4; ncut=36
b=np.diag(np.sqrt(np.arange(1,ncut)),1); num=np.diag(np.arange(ncut)); pth=np.exp(-bm*om*np.arange(ncut)); pth/=pth.sum(); rho=np.diag(pth)
mem=[]
for tt in [pi,2*pi]:
    e1,v1=eigh(om*num+gmem*M1/sqrt(N)*(b+b.T)); e2,v2=eigh(om*num+gmem*M2/sqrt(N)*(b+b.T)); U1=(v1*np.exp(-1j*tt*e1))@v1.T; U2=(v2*np.exp(-1j*tt*e2))@v2.T
    computed=float(abs(np.trace(U1@rho@U2.conj().T))); pred=exp(-gmem*gmem*(M1-M2)**2/(N*om*om)*(1-cos(om*tt))/tanh(bm*om/2)); assert abs(computed-pred)<1e-8
    mem.append(dict(t=tt,computed=computed,exact_formula=pred))
out['equilibrium']={'K':K0,'beta':beta,'mstar':ms,'pinf':pinf,'checks':press}
out['driven']={'gamma_weights':w.tolist(),'beta':betas.tolist(),'Kcrit':kcrit,'checks':driven}
out['memory']={'cutoff':ncut,'checks':mem}
# 4. Golden-ratio capacity and probability-grid error bracket.
phi=(1+sqrt(5))/2; pstar=1/sqrt(5); cap=log(phi,2)
def H(x):
    x=np.asarray(x); return float(-np.sum(xlogy(x,x))/log(2))
def ci(p, eta):
    p=np.asarray(p); eta=np.asarray(eta); P=p@eta
    return H(np.r_[p*eta,1-P])-H(np.r_[p*(1-eta),P])
opt=minimize_scalar(lambda p:-ci([p,1-p],[1,.5]),bounds=(0,1),method='bounded',options={'xatol':1e-13}); assert abs(-opt.fun-cap)<1e-12 and abs(opt.x-pstar)<1e-6
L=1000; grid=max(ci([j/L,1-j/L],[1,.5]) for j in range(L+1)); eps=1/L; bound=2*(H([eps,1-eps])+eps); assert grid<=cap+1e-14 and cap-grid<=bound
mixed_eta=[.95,.35]; lo=max(ci([j/L,1-j/L],mixed_eta) for j in range(L+1)); hi=max(ci([j/L,1-j/L],[.95,.5]) for j in range(L+1))+bound; assert 0<=lo<=hi
out['capacity']={'eta':[1,.5],'exact_capacity_qubits_per_use':cap,'exact_pstar':pstar,'uniform_filter_capacity':0.,'numerical_optimum':-opt.fun,'numerical_pstar':opt.x,'grid_lower':grid,'grid_error_bound':bound,'mixed_example_eta':mixed_eta,'mixed_achievable_lower':lo,'mixed_certification_formula_upper_numeric':hi}
# Result table. Exact bounds are mathematical formulas; decimal logs/roots are numerical checks.
out['passed_groups']=6
Path('results_r7.json').write_text(json.dumps(out,indent=2)+'\n')
lines=[r'\begin{center}\small',r'\begin{tabular}{p{0.52\linewidth}p{0.37\linewidth}}\toprule',r'Check & Result \\ \midrule',
 f'Rational projection self-energy defect & $2/27$ \\\\',
 f'Confined box, $N=12$ vs $N=40$, fixed $M=4$ & ${rows[-1]["finite_reference_difference"]:.6g}$ (float) \\\\',
 f'Analytic material error bound at $N=12$ & ${rows[-1]["exact_model_material_bound"]:.6g}$ \\\\',
 f'3D dielectric sphere RMS certificate, $kd=1/50$ & $ {float(sphere):.7f}$ (rational bound) \\\\',
 f'Equilibrium pressure error, $N=400$ & ${press[-1]["error"]:.6g}$ (float) \\\\',
 f'Driven critical $K$ & ${kcrit:.8f}$ \\\\',
 f'Driven ordered $m_*$, $K=1.2$ & ${driven[-1]["limit_m"]:.8f}$ (float) \\\\',
 f'Finite memory revival at $2\\pi$ & ${mem[-1]["computed"]:.10f}$ (float) \\\\',
 f'Golden-ratio capacity & ${cap:.10f}$ qubits/use \\\\',r'\bottomrule\end{tabular}\end{center}']
Path('r7_results.tex').write_text('\n'.join(lines)+'\n')
print(json.dumps(out,indent=2))

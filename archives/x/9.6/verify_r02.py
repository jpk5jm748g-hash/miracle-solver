"""Exact R02 certificate (SymPy) and independent numerical checks (NumPy).
Run after verify.py. No external solver or experimental data used."""
import itertools, json, math, platform
from pathlib import Path
import sympy as s
import numpy as np
I=s.eye(2);X=s.Matrix([[0,1],[1,0]]);Y=s.Matrix([[0,-s.I],[s.I,0]]);Z=s.diag(1,-1);pa=[I,X,Y,Z]
P=(X+Y)/s.sqrt(2);Q=(X-Y)/s.sqrt(2)
k=s.kronecker_product
simp=lambda A:A.applyfunc(s.simplify)
vec=lambda U:s.Matrix([U[j,i] for i in range(2) for j in range(2)])/s.sqrt(2)
pairs=[(X,X),(Y,Y),(X,I),(I,X),(P,Q),(Q,P),(Y,Z),(Z,Y)]
V=s.Matrix.hstack(*[k(vec(a),vec(b)) for a,b in pairs]);proj=[v*v.H for v in [V[:,i] for i in range(8)]]
D=simp(sum(proj[:4],s.zeros(16))-sum(proj[4:],s.zeros(16)))
syms=[k(Z,Z,I,I),k(I,I,Z,Z),k(X,X,X,X)]
for U in syms: assert simp(U*D*U.H-D)==s.zeros(16)
assert simp(D.conjugate()-D)==s.zeros(16)
# Pauli enumeration of all Hermitian, real, symmetry-invariant deterministic sums.
allowed=[]
for a,b,c in itertools.product(range(4),repeat=3):
    if c==0 and b!=0:continue
    R=k(pa[a],pa[b],pa[c]);
    if R.conjugate()!=R:continue
    if any(R*U!=U*R for U in [k(Z,Z,I),k(I,I,Z),k(X,X,X)]):continue
    allowed.append(''.join('IXYZ'[j] for j in (a,b,c)))
assert allowed==['III','IZZ','ZIZ'],allowed
x,y,t,u=s.symbols('x y t u',real=True)
R=s.eye(8)+x*k(I,Z,Z)+y*k(Z,I,Z)
G=k(R,I)
Gram=simp(V.H*G*V)
expect=s.eye(8)
expect[0,1]=expect[1,0]=t;expect[4,5]=expect[5,4]=-t
for j in [4,5]:
    expect[0,j]=expect[j,0]=(1-t)/2
    expect[1,j]=expect[j,1]=-(1-t)/2
expect[2,6]=-s.I*t;expect[6,2]=s.I*t;expect[3,7]=s.I*u;expect[7,3]=-s.I*u
assert simp(Gram-expect.subs({t:x-y,u:x+y}))==s.zeros(8)
# Transform to sum/difference of two same-label vectors. Signed outer products
# cancel on the common direction; the other two blocks are ordinary binary Helstrom.
root=s.sqrt(2); E=s.eye(8)
H=s.Matrix.hstack((E[:,0]+E[:,1])/root,(E[:,0]-E[:,1])/root,(E[:,4]+E[:,5])/root,(E[:,4]-E[:,5])/root,E[:,2],E[:,6],E[:,3],E[:,7])
B=simp(H.H*expect*H)
assert B[:4,:4]==s.Matrix([[1+t,0,0,0],[0,1-t,1-t,0],[0,1-t,1-t,0],[0,0,0,1+t]])
assert B[4:6,4:6]==s.Matrix([[1,-s.I*t],[s.I*t,1]])
assert B[6:8,6:8]==s.Matrix([[1,s.I*u],[-s.I*u,1]])
assert B[:4,4:]==s.zeros(4) and B[4:6,6:]==s.zeros(2)
# x=t/2, y=-t/2 attains all t in [-1,1]; R eigenvalues at optimum.
tstar=1/root;Rstar=R.subs({x:tstar/2,y:-tstar/2});evals=sorted([s.simplify(Rstar[i,i]) for i in range(8)],key=float)
assert evals[0]==1-root/2 and evals[-1]==1+root/2
pstar=(6+root)/8;vstar=2*pstar-1
# Direct implementation: initial Bell pair; diagonal isometry after A with memory (r,a,b).
probs=lambda r,a,b:s.simplify((1+tstar/2*((-1)**a-(-1)**r)*(-1)**b)/2)
for r,a in itertools.product(range(2),repeat=2):
    assert s.simplify(sum(probs(r,a,b) for b in range(2)))==1
    assert all(probs(r,a,b)>=0 for b in range(2))
# Compute actual output ket after B on target b and orthogonal memory (r,a,b).
Vphys=[]
for A,B in pairs:
    Vphys.append(s.Matrix([s.sqrt(probs(r,a,b))*A[a,r]*B[o,b]/root for r,a,b,o in itertools.product(range(2),repeat=4)]))
Vphys=s.Matrix.hstack(*Vphys)
assert simp(Vphys.H*Vphys-expect.subs({t:tstar,u:0}))==s.zeros(8)
# Floating-point independent Helstrom computation.
N=np.asarray(Vphys,dtype=complex); diff=N@np.diag([1]*4+[-1]*4)@N.conj().T
pnum=.5+sum(abs(np.linalg.eigvalsh(diff)))/16
assert abs(pnum-float(pstar))<1e-12
# Explicit global witness: process normalization score functional.
raw0=np.zeros((2,)*6);raw1=raw0.copy()
for a,b in itertools.product(range(2),repeat=2):
    raw0[0,a,a,b,0,b]=1;raw1[a,b,0,a,1,b]=1
u=(raw0+raw1).ravel()/np.sqrt(2); W=np.outer(u,u)
M=np.zeros((64,64),complex)
for idx,(A,B) in enumerate(pairs):
    aa=np.asarray(vec(A)*root,dtype=complex).ravel();bb=np.asarray(vec(B)*root,dtype=complex).ravel()
    j=np.kron(np.outer(aa,aa.conj()).T,np.outer(bb,bb.conj()).T)
    E=(np.eye(2)+(1 if idx<4 else -1)*np.asarray(X,dtype=float))/2
    M+=np.kron(j,np.kron(E,np.eye(2)))/8
score=float(np.trace(M@W).real);assert abs(score-1)<1e-12
# Hoeffding threshold and exact conservative binomial tail at n=2000.
n=2000;alpha=.001;p=float(pstar)
from math import comb
threshold=math.ceil(n*p+math.sqrt(n*math.log(1/alpha)/2));assert math.exp(-2*(threshold-n*p)**2/n)<=alpha
# Binary Chernoff via exact rational p0 bound 926777/1e6 (upper rounding).
assert s.Rational(926777,1000000)>pstar
from fractions import Fraction
# Use integer numerator, denominator; exact upper null binomial tail (including adaptive strategies).
num=926777;den=1000000
term=den-num; total=den**n
# Find smallest k by descending cumulative sum (integers).
tail=0; prev=0; binomial_k=None
for k0 in range(n,-1,-1):
    prev=tail;tail+=comb(n,k0)*num**k0*term**(n-k0)
    if tail*1000>total:
        binomial_k=k0+1;break
assert binomial_k is not None and prev*1000<=total
# Gaussian Fourier family: DFT readout equals the analytic optimum for a correlated phase model.
m=6; rng=np.random.default_rng(1130); L=rng.normal(size=(m,3))*.3;C=L@L.T
Gm=np.exp(-.5*(np.diag(C)[:,None]+np.diag(C)[None,:]-2*C)); F=np.exp(2j*np.pi*np.arange(m)[:,None]*np.arange(m)[None,:]/m)/np.sqrt(m)
probs=np.array([np.vdot(F[:,k0],(np.diag(F[:,k0]*np.sqrt(m))@Gm@np.diag(F[:,k0].conj()*np.sqrt(m))/m)@F[:,k0]).real for k0 in range(m)])
assert np.min(np.linalg.eigvalsh(Gm))>=-1e-12
assert np.max(abs(probs-Gm.sum()/m**2))<1e-12
np.savez_compressed(Path(__file__).with_name('r02_certificates.npz'),optimal_tester_sum=np.kron(np.asarray(Rstar,dtype=float),np.eye(2))/4,physical_output_kets=N,witness_score_operator=M,gaussian_covariance=C,gaussian_gram=Gm)
result={'python':platform.python_version(),'sympy':s.__version__,'numpy':np.__version__,'exact_symmetry_and_gram':'PASS','exact_physical_gram':'PASS','p_fixed_exact':str(pstar),'p_fixed_numeric':pnum,'visibility_exact':str(vstar),'visibility_numeric':float(vstar),'ideal_witness_score':score,'hoeffding_threshold_2000':threshold,'binomial_threshold_2000':binomial_k,'binomial_conservative_upper_tail':float(Fraction(prev,total)),'gaussian_fourier_optimum':float(Gm.sum()/m**2),'gaussian_readout_max_residual':float(np.max(abs(probs-Gm.sum()/m**2))),'external_solver':'Not required: exact analytic/SymPy certificate; no external execution.'}
Path(__file__).with_name('verification_r02.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

"""V12: analytic central-spin benchmark and exact rational contact instruments.
All calculations are internal arithmetic, no external specialist execution.
The published tert-butyl proton splitting is the only molecular input; all
other spin, rate and control assumptions are explicitly model assumptions.
"""
from fractions import Fraction as F
from math import comb, ceil, log, pi
from pathlib import Path
import json
import numpy as np
R=Path(__file__).resolve().parents[1]

def mult(n,twoj):
    q=(n-twoj)//2
    return comb(n,q)-(comb(n,q-1) if q else 0)
N=9
sectors=[]
for j2 in range(N%2,N+1,2):
    j=F(j2,2);m=mult(N,j2);w=F(m*(j2+1),2**N)
    amp=4*j*(j+1)/(2*j+1)**2;omega=(2*j+1)/2
    sectors.append((j2,m,w,amp,omega))
assert sum(w for _,_,w,_,_ in sectors)==1

def phi(x):
    # x=k/|A|>0, angular-frequency convention
    return 1-sum(w*amp/2*om**2/(x*x+om**2) for _,_,w,amp,om in sectors)
# Direct spectral calculation using distinct total-J blocks of full two-electron Hamiltonian.
sx=np.array([[0,1],[1,0]],complex)/2
sy=np.array([[0,-1j],[1j,0]],complex)/2
sz=np.diag([.5,-.5]);sing=np.array([0,1,-1,0],complex)/np.sqrt(2)
Ps=np.outer(sing,sing.conj())
weights=[]
for j2,_,w,_,_ in sectors:
    j=j2/2;d=j2+1;mm=np.arange(-j,j+1);jp=np.zeros((d,d),complex)
    for i,m in enumerate(mm[:-1]):jp[i+1,i]=np.sqrt(j*(j+1)-m*(m+1))
    jm=jp.conj().T;J=[(jp+jm)/2,(jp-jm)/(2j),np.diag(mm)]
    H=sum(np.kron(np.kron(s,np.eye(2)),a) for s,a in zip([sx,sy,sz],J))
    eig,v=np.linalg.eigh(H);Pe=v.conj().T@np.kron(Ps,np.eye(d))@v
    W=abs(Pe)**2/d;gap=eig[:,None]-eig[None,:]
    weights.append((float(w),W,gap))
ratios=[F(1,10),F(1,4),F(1,2),F(1),F(2),F(5),F(10)]
rows=[]
for x in ratios:
    exact=phi(x);num=sum(w*float(np.sum(W*float(x)**2/(float(x)**2+gap**2))) for w,W,gap in weights)
    rows.append(dict(k_over_A=str(x),exact=str(exact),yield_fraction=float(exact),independent_spectral=num,abs_error=abs(float(exact)-num)))
assert max(r['abs_error'] for r in rows)<1e-12
m2=sum(w*amp*om**2/4 for _,_,w,amp,om in sectors)
assert m2==F(27,16)
slow_limit=1-sum(w*amp/2 for _,_,w,amp,_ in sectors)
gamma=1.76085963e11 # representative electron angular gyromagnetic ratio rad s^-1 T^-1, not measured radical g
A=22.72e-4*gamma
# Two-contact matrices in exact rationals. p=3/4 is synthetic.
def M(a,b,c,d):return ((F(a),F(b)),(F(c),F(d)))
I=M(1,0,0,1);P=M(1,0,0,0);Z=M(0,0,0,0)
def add(A,B):return tuple(tuple(A[i][j]+B[i][j] for j in range(2)) for i in range(2))
def scale(s,A):return tuple(tuple(s*x for x in row) for row in A)
def sub(A,B):return add(A,scale(-1,B))
def mul(A,B):return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(2)) for j in range(2)) for i in range(2))
def trn(A):return tuple(zip(*A))
def conj(A,X):return mul(trn(A),mul(X,A))
def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def psd(A):return A[0][1]==A[1][0] and min(A[0][0],A[1][1],det(A))>=0
p=F(3,4);K=M(F(1,2),0,0,1)
angles=[(F(1),F(0)),(F(12,13),F(5,13)),(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(0),F(1))]
contact=[]
for c,s in angles:
    U=M(c,-s,s,c);C=mul(K,mul(U,K));S=conj(C,I);Aeff=sub(I,S)
    assert psd(Aeff) and det(S)==(1-p)**2
    trace=S[0][0]+S[1][1];assert trace==2*(1-p)+p*p*c*c
    eig=np.linalg.eigvalsh(np.array(Aeff,float));assert eig[0]<=float(p)+1e-14
    contact.append(dict(cos=str(c),sin=str(s),worst_absorption=float(eig[0]),det_survival=str(det(S)),trace_survival=str(trace)))
U=M(0,-1,1,0);C=mul(K,mul(U,K));assert conj(C,I)==scale(1-p,I)
cycles=ceil(log(1e-6)/log(float(1-p)));assert (1-p)**cycles<=F(1,10**6)<(1-p)**(cycles-1)
# Include bulk survival b before each contact and product recovery eta.
b=F(999,1000);eta=F(999,1000);S=scale(b*b,conj(C,I))
D=scale(eta,add(scale(b*p,P),scale(b*b*p,conj(mul(U,K),P))))
L=sub(sub(I,S),D);assert psd(S) and psd(D) and psd(L)
# Uniform loss to desired ratio from exact diagonal operators.
gamma_loss=max(L[i][i]/D[i][i] for i in range(2));mu=1-S[0][0]
assert psd(sub(scale(gamma_loss,D),L))
# Exact dual recurrence Y_n = D + b² C^T Y_{n-1} C.
Y=Z;recovery=[]
for n in range(1,21):
    Y=add(D,scale(b*b,conj(C,Y)))
    lower=(1-(1-mu)**n)/(1+gamma_loss)
    assert psd(sub(Y,scale(lower,I))) and psd(sub(I,Y))
    recovery.append(dict(cycles=n,exact_worst=str(min(Y[0][0],Y[1][1])),worst=float(min(Y[0][0],Y[1][1])),certified_lower=float(lower)))
# solve diagonal two-cycle geometric sum exactly: C=sqrt(1-p)U and diagonal entries swap
s=S[0][0];lim=[(D[i][i]+s*D[1-i][1-i])/(1-s*s) for i in range(2)]
result=dict(provenance='Internal arithmetic, published one-sided proton hyperfine; other parameters not calibrated',N_protons=N,spin_dimension=4*2**N,hyperfine_gauss=22.72,approx_A_rad_s=A,A_over_2pi_Hz=A/(2*pi),M2_over_A2=str(m2),M2_s_2=float(m2)*A*A,sector_data=[dict(two_j=j,multiplicity=m,weight=str(w),amplitude=str(a),gap_over_A=str(o)) for j,m,w,a,o in sectors],slow_limit=str(slow_limit),slow_limit_float=float(slow_limit),equal_rate_singlet=rows,contact_p=str(p),contact_cases=contact,ideal_cycles_1ppm=cycles,ideal_lower_at_cycles=float(1-(1-p)**cycles),loss_case=dict(bulk_survival_per_contact=str(b),product_recovery=str(eta),cycle_absorption=str(mu),loss_odds_bound=str(gamma_loss),rigorous_lower_limit=float(1/(1+gamma_loss)),actual_model_worst_limit=float(min(lim)),records=recovery))
(R/'results/spin_control_v12.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='loss_case'},indent=2));print('loss case', {k:v for k,v in result['loss_case'].items() if k!='records'});print('PASS exact rational identities, 20 dual-inequality checks and 7 spectral crosschecks')

"""R03 reproducibility: exact algebra + local floating-point diagnostics. No experimental data."""
import itertools as it, json, math, platform
from pathlib import Path
import numpy as np
import sympy as s
from fractions import Fraction
from math import comb
root=Path(__file__).parent
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]); Y=s.Matrix([[0,-s.I],[s.I,0]]); Z=s.diag(1,-1)
P=(X+Y)/s.sqrt(2); Q=(X-Y)/s.sqrt(2)
pairs=[(X,X),(Y,Y),(X,I),(I,X),(P,Q),(Q,P),(Y,Z),(Z,Y)]
flags=[I,I,X,X,Z,Z,X,X]
simp=lambda M:M.applyfunc(s.simplify)
for k,((A,B),F) in enumerate(zip(pairs,flags)):
    p=s.simplify(s.trace(F.H*B*A)/2)
    assert s.simplify(p*s.conjugate(p))==1
    assert simp(B*A-p*F)==s.zeros(2)
    assert simp(A*B-((1 if k<4 else -1)*p)*F)==s.zeros(2)
vec=lambda A:np.array(A,dtype=complex).T.reshape(-1)
Bells=np.stack([vec(F)/np.sqrt(2) for F in [I,X,Y,Z]])
assert np.max(np.abs(Bells@Bells.conj().T-np.eye(4)))<1e-14
Pi=[np.outer(v,v.conj()) for v in Bells]
# Future axes C, T, R; Bell vector convention for T,R agrees up to phase.
Ep=np.ones((2,2))/2
E0=np.kron(np.eye(2),Pi[0]+Pi[2]/2)+np.kron(Ep,Pi[1]); E1=np.eye(8)-E0
E0e=np.zeros((9,9),complex);E0e[:8,:8]=E0;E0e[8,8]=.5;E1e=np.eye(9)-E0e
M=np.zeros((144,144),complex)
for k,(A,B) in enumerate(pairs):
    a,b=vec(A),vec(B);J=np.kron(np.outer(a,a.conj()).T,np.outer(b,b.conj()).T)
    M+=np.kron(J,E0e if k<4 else E1e)/8
# Process pure branch vectors with Bell input; tensor order AI AO BI BO C T R.
w0=np.zeros((2,)*7);w1=w0.copy()
for r,a,b in it.product(range(2),repeat=3):
    w0[r,a,a,b,0,b,r]=1/np.sqrt(2);w1[a,b,r,a,1,b,r]=1/np.sqrt(2)
w0=w0.ravel();w1=w1.ravel()
assert np.allclose([w0@w0,w1@w1,w0@w1],[4,4,0])
pa=[np.array(a,complex) for a in [I,X,Y,Z]];base=[np.eye(4)/2]+[np.kron(a,b) for a in pa for b in pa[1:]]
# Process normalization, positivity, and independent direct output density checks.
max_res=0.;max_score=0.;max_direct=0.;min_eig=0.; examples=[]; rng=np.random.default_rng(20261201)
for q,e0,e1,g in [(0.5,1,1,1),(0.5,1,1,0),(0.5,.98,.98,.95),(.3,.95,.8,.9),(.8,.4,.7,.55)]+[tuple(rng.random(4)) for _ in range(12)]:
    W=q*np.outer(w0,w0)+(1-q)*np.outer(w1,w1)+g*np.sqrt(q*(1-q))*(np.outer(w0,w1)+np.outer(w1,w0))
    # surviving block: amplitude damping without recording the lost branch; erased event goes to one common vacuum symbol.
    L=np.diag(np.repeat([np.sqrt(e0),np.sqrt(e1)],4));W4=W.reshape(16,8,16,8)
    surv=np.einsum('ac,icjd,bd->iajb',L,W4,L.conj()); lost=np.einsum('icjc,c->ij',W4,1-np.diag(L)**2)
    W9=np.zeros((16,9,16,9),complex);W9[:,:8,:,:8]=surv;W9[:,8,:,8]=lost;W9=W9.reshape(144,144)
    min_eig=min(min_eig,float(np.linalg.eigvalsh(W9)[0]));WC=np.trace(W9.reshape(16,9,16,9),axis1=1,axis2=3)
    for i,F in enumerate(base):
        for j,G in enumerate(base):max_res=max(max_res,float(abs(np.trace(WC@np.kron(F.T,G.T))-(1 if i==j==0 else 0))))
    c=g*np.sqrt(q*(1-q)*e0*e1);T=q*e0+(1-q)*e1;pred=.5+T/4+c/2
    score=np.trace(M@W9).real;max_score=max(max_score,abs(score-pred))
    # Direct propagation of Bell target + control density, then erasure.
    sig=[np.array([[q*e0,sgn*c],[sgn*c,(1-q)*e1]]) for sgn in [1,-1]]
    direct=0.
    for k,F in enumerate(flags):
        b=vec(F)/np.sqrt(2);out=np.kron(sig[k>=4],np.outer(b,b.conj()))
        direct+=(np.trace((E0 if k<4 else E1)@out).real+(1-T)/2)/8
    max_direct=max(max_direct,abs(direct-pred))
    if len(examples)<5: examples.append(dict(q=q,eta0=e0,eta1=e1,g=g,success=pred))
    if len(examples)==3: np.savez_compressed(root/'r03_bell_process.npz',W=W9,score=M,readout_plus=E0e,readout_minus=E1e)
assert max(max_res,max_score,max_direct,-min_eig)<1e-11
# Unequal path losses: exact Rayleigh optimum with symbolic characteristic polynomial.
a,b,c,l=s.symbols('a b c l',real=True);H=s.Matrix([[a,c],[c,b]])
assert s.expand(H.charpoly(l).as_expr().subs(H.charpoly(l).gen,l)-(l*l-(a+b)*l+a*b-c*c))==0
rayleigh_res=0.
for e0,e1,g in rng.random((25,3)):
    K=np.array([[e0,g*np.sqrt(e0*e1)],[g*np.sqrt(e0*e1),e1]])
    eig,V=np.linalg.eigh(K); lam=(e0+e1+np.sqrt((e0-e1)**2+4*g*g*e0*e1))/2
    rayleigh_res=max(rayleigh_res,abs(eig[-1]-lam),abs(V[:,-1]@K@V[:,-1]-lam))
assert rayleigh_res<1e-12
# Three-order phase frustration: G is circulant with oriented phase pi/3 and r=1/2.
z=(1+s.I*s.sqrt(3))/2;G=s.Matrix([[1,z/2,s.conjugate(z)/2],[s.conjugate(z)/2,1,z/2],[z/2,s.conjugate(z)/2,1]])
assert s.factor(G.charpoly(l).as_expr().subs(G.charpoly(l).gen,l))==l*(2*l-3)**2/4
assert s.simplify((z/2)**3)==-s.Rational(1,8)
# Preparation-time optimum for the equal-arm loss model; bisection vs grid diagnostic.
front=[]
for hazard,g in [(0,1),(.2,.95),(.8,.9),(2,1),(3,.9)]:
    if hazard>=2*g: theta=0.
    else:
        lo,hi=0.,math.pi/4
        for _ in range(70):
            t=(lo+hi)/2
            if 2*g*math.cos(2*t)/(1+g*math.sin(2*t))>hazard:lo=t
            else:hi=t
        theta=(lo+hi)/2
    val=math.exp(-hazard*theta)*(1+g*math.sin(2*theta))
    tt=np.linspace(0,math.pi/2,20001);grid=np.max(np.exp(-hazard*tt)*(1+g*np.sin(2*tt)))
    assert val>=grid-1e-12
    front.append(dict(a=hazard,g=g,theta=theta,objective=val))
# Exact test power under a specified lower probability, using integer binomial sums.
n=2000;k=1889
p0=s.Rational(926777,1000000);assert p0>(6+s.sqrt(2))/8
def tail(num,den,k): return Fraction(sum(comb(n,j)*num**j*(den-num)**(n-j) for j in range(k,n+1)),den**n)
null=tail(926777,1000000,k);assert null<Fraction(1,1000)
power={}
for p,q0 in [(95,100),(96,100),(97775,100000)]:
    t=tail(p,q0,k);power[f'{p}/{q0}']={'power_lower':float(t),'miss_upper':float(1-t)}
# Router permutation lookup and inverse on a finite control register.
checks=0
for nslot in range(2,8):
    for perm in it.permutations(range(nslot)):
        a0=0;visited=[]
        for t in range(nslot):
            a1=(a0+perm[t])%nslot;visited.append(a1);a0=(a1-perm[t])%nslot
            assert a0==0
        assert sorted(visited)==list(range(nslot));checks+=1
r=dict(python=platform.python_version(),numpy=np.__version__,sympy=s.__version__,exact_pauli_flags='PASS',exact_rayleigh_polynomial='PASS',exact_frustrated_spectrum='PASS',normalization_max_residual=max_res,score_max_residual=max_score,direct_output_max_residual=max_direct,minimum_sampled_eigenvalue=min_eig,rayleigh_max_residual=rayleigh_res,loss_examples=examples,phase_threshold=1/math.sqrt(2),equal_arm_eta_threshold_at_perfect_coherence=(2+math.sqrt(2))/4,frustrated_three_order_optimum=.5,frustrated_entrywise_bound=2/3,time_frontier=front,null_tail=float(null),power=power,router_permutations_verified=checks,external_solver='None; closed-form algebra and local Python only. No external run or hardware measurements.')
(root/'verification_r03.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))

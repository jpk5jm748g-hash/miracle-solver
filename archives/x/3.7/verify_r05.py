#!/usr/bin/env python3
"""R05 exact rational / finite spectral benchmarks. No specialist external solver."""
from fractions import Fraction as F
from itertools import product
import math,json,platform,io,contextlib
import numpy as np
import sympy as sy
with contextlib.redirect_stdout(io.StringIO()):
    from verify_r03 import ln,disp

# Exact genuinely noncommuting two-spin block: H=3 ZZ+2(XI+IX), spectrum ±3,±5.
X=sy.Matrix([[0,1],[1,0]]); Z=sy.diag(1,-1); Y=sy.Matrix([[0,-sy.I],[sy.I,0]]); I=sy.eye(2)
k=sy.kronecker_product
H=3*k(Z,Z)+2*(k(X,I)+k(I,X)); R=k(Y,Z)
assert H*R+R*H==sy.zeros(4) and R*R==sy.eye(4) and R.H==R
assert k(Z,Z)*k(X,I)!=k(X,I)*k(Z,Z)
levels=(-5,-3,3,5); proj={}
for e in levels:
    P=sy.eye(4)
    for f in levels:
        if f!=e:P=P*(H-f*sy.eye(4))/(e-f)
    proj[e]=P
for e,P in proj.items():
    assert P*P==P and P.H==P and H*P==e*P and P.trace()==1 and R*P*R==proj[-e]
    for f,Q in proj.items():
        if f!=e:assert P*Q==sy.zeros(4)
assert sum(proj.values(),sy.zeros(4))==sy.eye(4)
# Round to delta=2, sign-symmetric half-away from zero: ±3→±4, ±5→±6.
qlev={e:(1 if e>0 else -1)*((abs(e)+1)//2) for e in levels}
K=sum((2*qlev[e]*P for e,P in proj.items()),sy.zeros(4))
assert R*K*R==-K
assert max(abs(e-2*qlev[e]) for e in levels)==1
# Exhaustive exact integer ladder gates; reverse all paths, both good and overflow tails.
def gate(e,b,cap):
    bp=b+qlev[e]
    return (-e,bp) if 0<=bp<=cap else (e,b)
checks=paths=good=bad=0
for m in (1,2,3,4,5):
    reserve=3; cap=3*m+reserve
    for e in levels:
        for b in range(cap+1):
            ep,bp=gate(e,b,cap)
            assert 2*qlev[e]+4*b==2*qlev[ep]+4*bp and gate(ep,bp,cap)==(e,b)
            checks+=1
    for es in product(levels,repeat=m):
        for b0 in range(cap+1):
            b=b0; out=[]
            for e in es:
                ep,b=gate(e,b,cap);out.append(ep)
            w=4*(b-b0); signed=4*sum(qlev[e] for e in es)
            if b0<=reserve:assert w>=signed;good+=1
            else:assert w>=signed-24*m;bad+=1
            for e,ep in zip(reversed(es),reversed(out)):
                er,b=gate(ep,b,cap);assert er==e
            assert b==b0;paths+=1

# Numerical cross-check: full interacting periodic chains, correlated initial Gibbs state,
# exact block reflection permutation including initial thermal battery; not diagonal approximation.
Xn=np.array(X,float);Zn=np.array(Z,float);In=np.eye(2)
Hn=np.array(H,float);Rn=np.array(R,complex);Kn=np.array(K,float)
# Pair block eigenvectors by R; basis order e=(-5,-3,3,5).
vals,vec=np.linalg.eigh(Hn);pos=[vec[:,2],vec[:,3]]
V=np.column_stack([Rn@pos[1],Rn@pos[0],pos[0],pos[1]])
assert np.linalg.norm(V.conj().T@Hn@V-np.diag(levels))<1e-12
assert np.linalg.norm(V.conj().T@Kn@V-np.diag([2*qlev[e] for e in levels]))<1e-12

def kronall(arr):
    t=np.array([[1.]])
    for a in arr:t=np.kron(t,a)
    return t

def entropy(p):
    p=np.asarray(p).real;p=p[p>1e-15];return float(-p@np.log(p))
def tr(A,B):return float(np.trace(A@B).real)
rows=[]
for n in (4,6,8):
    m=n//2; beta=.2; reserve=6; cap=3*m+reserve; D=cap+1; d=2**n
    Hfull=np.zeros((d,d)); Hcut=np.zeros_like(Hfull); Kcut=np.zeros_like(Hfull)
    for i in range(n):
        op=kronall([Xn if j==i else In for j in range(n)])
        bond=kronall([Zn if j in (i,(i+1)%n) else In for j in range(n)])
        Hfull+=2*op+3*bond;Hcut+=2*op+(3*bond if i%2==0 else 0)
    for i in range(m):Kcut+=kronall([Kn if j==i else np.eye(4) for j in range(m)])
    eig,vec=np.linalg.eigh(Hfull); w=np.exp(beta*(eig-eig.max()));w/=w.sum()
    rho=(vec*w)@vec.T; initial_U=tr(rho,Hfull);A=2*initial_U
    Q=kronall([V]*m); a=Q.conj().T@rho@Q
    energies=np.arange(D)*4.; wb=np.exp(-beta*energies);wb/=wb.sum()
    states=list(product(levels,repeat=m)); idx={s:i for i,s in enumerate(states)}
    rfin=np.zeros_like(a);pfin=np.zeros(D);max_conservation=0.;initial_pop=np.diag(a).real
    for b0,pb in enumerate(wb):
        outids=[];outbs=[]
        for s in states:
            b=b0;outs=[]
            for e in s:
                ep,b=gate(e,b,cap);outs.append(ep)
            outids.append(idx[tuple(outs)]);outbs.append(b)
            assert sum(qlev[e] for e in s)+2*b0==sum(qlev[e] for e in outs)+2*b
        outids=np.array(outids);outbs=np.array(outbs)
        # Trace B exactly in common eigenbasis; no loss of original cross-block coherences.
        for b in range(D):
            loc=np.flatnonzero(outbs==b)
            if len(loc):
                ids=outids[loc];rfin[np.ix_(ids,ids)]+=pb*a[np.ix_(loc,loc)]
                pfin[b]+=pb*initial_pop[loc].sum()
    # Battery may have off-diagonal terms from initial source coherences. Different output
    # B indices can have same final source index, so compute the full reduced B matrix.
    rb=np.zeros((D,D),complex)
    for b0,pb in enumerate(wb):
        slots={}
        for j,s in enumerate(states):
            b=b0;outs=[]
            for e in s:ep,b=gate(e,b,cap);outs.append(ep)
            slots.setdefault(idx[tuple(outs)],[]).append((j,b))
        for group in slots.values():
            for j,b in group:
                for j2,b2 in group:rb[b,b2]+=pb*a[j,j2]
    assert np.max(np.abs(np.diag(rb).real-pfin))<1e-11
    rhof=Q@rfin@Q.conj().T; W1=tr(rho,Kcut-Hfull);W2=tr(rhof,Hfull-Kcut)
    dEB=float((pfin-wb)@energies);dSB=entropy(np.linalg.eigvalsh(rb))-entropy(wb);dFB=dEB-dSB/beta
    dES=tr(rhof-rho,Hfull);res=dES+dEB-W1-W2
    S0=entropy(w);Sf=entropy(np.linalg.eigvalsh(rhof));Icorr=Sf+entropy(np.linalg.eigvalsh(rb))-S0-entropy(wb)
    logZ=float(np.logaddexp.reduce(-beta*eig)); Af=tr(rhof,Hfull)-Sf/beta+logZ/beta
    ledger=A+W1+W2-dFB-Af-Icorr/beta
    v=float(np.linalg.norm(Hfull-Kcut,2));B=6.;badprob=float(wb[reserve+1:].sum());loss=4*m*B*badprob
    assert abs(res)<1e-9 and abs(ledger)<1e-8 and Icorr>-1e-10 and Af>-1e-10
    assert dEB+1e-10>=2*tr(rho,Kcut)-loss and badprob<=math.exp(-2*beta*2*(reserve+1))+1e-14
    assert dFB+1e-10>=A-2*v-loss-math.log(D)/beta
    assert np.linalg.norm(rhof-rhof.conj().T)<1e-10 and abs(pfin.sum()-1)<1e-12
    ergotropy=float(pfin@energies-np.sort(np.linalg.eigvalsh(rb))[::-1]@energies)
    rows.append(dict(N=n,blocks=m,D=D,source_exergy=A,work_switch_1=W1,work_switch_2=W2,delta_E_B=dEB,delta_F_B=dFB,final_battery_ergotropy=ergotropy,battery_coherence_max=float(np.max(np.abs(rb-np.diag(np.diag(rb))))),final_source_exergy=Af,mutual_information=Icorr,energy_residual=res,exergy_residual=ledger,operator_norm_v=v,boundary_conservative_lower=A-2*v-loss-math.log(D)/beta,initial_thermal_tail=badprob,gross_ratio=dFB/(A+max(W1,0)+max(W2,0))))

# Analytic large-scale bounds with exact rational log enclosures, beta units.
# a=4x²/(4+x²) <= 2 ln cosh(x), beta*A >= a*N.
J=F(1,20);h=F(4,5);delta=F(1,10);a0=4*h*h/(4+h*h)
large=[]
for L,ell in [(64,4),(64,8),(64,16),(128,32),(256,64),(512,128),(1024,256)]:
    N=L**3; m=(L//ell)**3; q=math.ceil((3*J+h)*ell**3/delta+F(1,2));B=delta*q
    # Thermal reserve chosen by rational bound exp(-2 delta (r+1)) <= (1+2delta)^-(r+1) <= N^-2.
    r=0
    while (1+2*delta)**(r+1)<N*N:r+=1
    pt=(1+2*delta)**(-r-1);D=m*q+r+1
    v=3*J*N/ell+delta*m/2; betaA=a0*N; logD=ln(D)[1]; tail=4*m*B*pt
    num=betaA-2*v-tail-logD; den=betaA+2*v
    assert num>0
    eta=num/den
    # illustrative acceptance overhead: 0.001 betaA total control investment, 0.001 betaA net loss
    margin=betaA/1000; robust=(num-margin)/(den+margin)
    large.append(dict(L=L,ell=ell,N=N,blocks=m,ladder_dimension=D,block_qubits=ell**3,reserve=r,tail_upper=float(pt),beta_source_exergy_lower=float(betaA),beta_switch_norm_bound=float(v),ideal_efficiency_lower=disp((eta,eta)),illustrative_robust_lower=disp((robust,robust)),beta_loss_entropy_upper=float(logD),beta_loss_tail_upper=float(tail)))
print(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,sympy=sy.__version__,exact_projector_count=4,exact_gate_checks=checks,exact_paths=paths,good_paths=good,overflow_tail_paths=bad,finite_correlated_chains=rows,large_scale_analytic_bounds=large),indent=2))

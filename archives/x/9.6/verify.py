"""ICO R01: exact symbolic identities and finite-dimensional crosschecks.
Run: python verify.py.  No experimental inputs or external dependencies beyond numpy, sympy.
"""
import numpy as np
import sympy as s
import json, math, itertools
from pathlib import Path
I=s.eye(2); X=s.Matrix([[0,1],[1,0]]); Y=s.Matrix([[0,-s.I],[s.I,0]]); Z=s.diag(1,-1)
P=(X+Y)/s.sqrt(2); Q=(X-Y)/s.sqrt(2)
C=[(X,X),(Y,Y),(X,I),(I,X)]
A=[(P,Q),(Q,P),(Y,Z),(Z,Y)]
def vec(U): return s.Matrix([U[j,i] for i in range(2) for j in range(2)])/s.sqrt(2)
def v(pair): return s.kronecker_product(*map(vec,pair))
assert all((U*V-V*U).applyfunc(s.simplify)==s.zeros(2) for U,V in C)
assert all((U*V+V*U).applyfunc(s.simplify)==s.zeros(2) for U,V in A)
assert (v(A[0])+v(A[1])-v(C[0])+v(C[1])).applyfunc(s.simplify)==s.zeros(16,1)
def pt(M,ax):
    out=s.zeros(8)
    idx=[i for i in range(4) if i!=ax]
    for a in range(8):
        for b in range(8):
            for t in range(2):
                aa=[0]*4;bb=[0]*4;aa[ax]=bb[ax]=t
                for k,j in enumerate(idx):
                    aa[j]=(a>>(2-k))&1;bb[j]=(b>>(2-k))&1
                i=sum(z<<(3-k) for k,z in enumerate(aa));j=sum(z<<(3-k) for k,z in enumerate(bb))
                out[a,b]+=M[i,j]
    return out.applyfunc(s.simplify)
M=v(C[1])*v(C[0]).H
assert pt(M,3)==s.I*pt(v(A[2])*v(C[2]).H,3)
assert pt(M,1)==s.I*pt(v(A[3])*v(C[3]).H,1)
# Exact gap: 1 <= s_err+sqrt(2*t_err) implies s_err+t_err >= 1/2.
z=s.symbols('z',real=True); assert s.expand(z+(1-z)**2/2)==z**2/2+s.Rational(1,2)
# Process tensor, axes AI AO BI BO control target
w0=np.zeros((2,)*6,dtype=np.int64);w1=w0.copy()
for a in range(2):
    for b in range(2):
        w0[0,a,a,b,0,b]=1
        w1[a,b,0,a,1,b]=1
u=w0.ravel()/2;v1=w1.ravel()/2
assert np.array_equal([u@u,v1@v1,u@v1],[1,1,0])
pauli=[np.asarray(t,dtype=complex) for t in [I,X,Y,Z]]
base=[np.eye(4)/2]+[np.kron(a,b) for a in pauli for b in pauli[1:]]
res=0.;eigerr=0.
gammas=[0,.01,.25,.5,.875,1, .3+.4j]
Ws=[]
for g in gammas:
    W=2*(np.outer(u,u)+np.outer(v1,v1)+g*np.outer(u,v1)+np.conj(g)*np.outer(v1,u));Ws.append(W)
    ev=np.linalg.eigvalsh(W)
    eigerr=max(eigerr,np.max(np.abs(ev[-2:]-np.array([2*(1-abs(g)),2*(1+abs(g))]))),max(0,-ev[0]))
    WC=np.trace(W.reshape(16,4,16,4),axis1=1,axis2=3)
    for i,F in enumerate(base):
        for j,G in enumerate(base):
            res=max(res,abs(np.trace(WC@np.kron(F.T,G.T))-(1 if i==j==0 else 0)))
assert res<1e-12 and eigerr<1e-12
# Exact normalization of both diagonal branches using integer Gaussian entries.
# Off-diagonal branches vanish upon trace over control.  Multiply base by 2 for integers.
exact_norm_count=0
for raw in (w0.ravel(),w1.ravel()):
    WC=np.trace(np.outer(raw,raw).reshape(16,4,16,4),axis1=1,axis2=3)
    for i,F in enumerate(base):
        for j,G in enumerate(base):
            val=np.trace(WC@np.kron((2*F).T,(2*G).T))
            assert val==(4 if i==j==0 else 0)
            exact_norm_count+=1
# Channel example: qubit completely depolarising channels with Kraus Pauli/2.
rho=np.diag([1.,0.]);plus=np.ones((2,2))/2; out=np.zeros((4,4),complex)
for a in pauli:
    for b in pauli:
        K=np.zeros((4,4),complex);K[:2,:2]=b@a/4;K[2:,2:]=a@b/4
        out+=K@np.kron(plus,rho)@K.conj().T
expect=np.block([[np.eye(2)/4,rho/8],[rho/8,np.eye(2)/4]])
assert np.max(np.abs(out-expect))<1e-12
# Test channel-level process link against direct switched Kraus output for general CPTP maps.
rng=np.random.default_rng(1128)
def kraus(d=2,r=3):
    M=rng.normal(size=(r*d,d))+1j*rng.normal(size=(r*d,d));V=np.linalg.qr(M)[0]
    return V.reshape(r,d,d)
def choi(K):
    return sum(np.outer(k.T.reshape(-1),k.T.reshape(-1).conj()) for k in K)
def channel_switch(K,L):
    o=np.zeros((4,4),complex)
    for a,b in itertools.product(K,L):
        H=np.zeros((4,4),complex);H[:2,:2]=b@a;H[2:,2:]=a@b
        o+=H@np.kron(plus,rho)@H.conj().T
    return o
link_err=0.;tp_err=0.
W=Ws[5]
for _ in range(20):
    K,L=kraus(),kraus()
    F=np.kron(choi(K).T,choi(L).T)
    linked=np.trace((np.kron(F,np.eye(4))@W).reshape(16,4,16,4),axis1=0,axis2=2)
    direct=channel_switch(K,L)
    link_err=max(link_err,np.max(np.abs(linked-direct)))
    tp_err=max(tp_err,abs(np.trace(direct)-1))
assert link_err<1e-12 and tp_err<1e-12
# Switch readout on all 8 promise pairs; Gaussian dephasing control sweep.
promise_err=0.
for label,pairs in [(1,C),(-1,A)]:
    for aa,bb in pairs:
        a,b=[np.asarray(k,dtype=complex) for k in (aa,bb)]
        direct=channel_switch([a],[b]);D=np.kron(np.array([[0,1],[1,0]]),np.eye(2))
        promise_err=max(promise_err,abs(np.trace(D@direct)-label))
assert promise_err<1e-12
# Non-signalling-to-past diagnostic: Alice reads Z then replaces with |0>; Bob replaces bit.
P0=np.diag([1.,0.]);P1=np.diag([0.,1.]);J_A=np.kron(P1,P0)
def Jrep(b): return np.kron(np.eye(2),[P0,P1][b])
def prob(W,J1,J2):return np.trace(W@np.kron(np.kron(J1.T,J2.T),np.eye(4))).real
W0=np.outer(w0.ravel(),w0.ravel());W1=np.outer(w1.ravel(),w1.ravel())
D0=prob(W0,J_A,Jrep(1))-prob(W0,J_A,Jrep(0));D1=prob(W1,J_A,Jrep(1))-prob(W1,J_A,Jrep(0))
assert (D0,D1)==(0,1)
# OCB process and game: valid operator and explicitly evaluated outcome probabilities.
II,XX,YY,ZZ=pauli
Wocb=(np.eye(16)+ (np.kron(np.kron(np.kron(II,ZZ),ZZ),II)+np.kron(np.kron(np.kron(ZZ,II),XX),ZZ))/np.sqrt(2))/4
ocb_norm=max(abs(np.trace(Wocb@np.kron(F.T,G.T))-(1 if i==j==0 else 0)) for i,F in enumerate(base) for j,G in enumerate(base))
Pz=lambda b:(II+(-1)**b*ZZ)/2;Px=lambda b:(II+(-1)**b*XX)/2
ps=0.
for a,b,t in itertools.product(range(2),repeat=3):
    for x,y in itertools.product(range(2),repeat=2):
        JA=np.kron(Pz(x),Pz(a));JB=np.kron(Pz(y),P0) if t else np.kron(Px(y),Pz(b^y))
        if (t and y==a) or (not t and x==b): ps+=np.trace(Wocb@np.kron(JA.T,JB.T)).real/8
assert abs(ps-(2+np.sqrt(2))/4)<1e-12 and ocb_norm<1e-12
# N=3, independent random CPTP maps, all six permutations, normalization of controlled channel.
Ks=[kraus(r=2) for _ in range(3)];perms=list(itertools.permutations(range(3)));acc=np.zeros((12,12),complex)
for inds in itertools.product(range(2),repeat=3):
    M=np.zeros((12,12),complex)
    for k,pi in enumerate(perms):
        T=np.eye(2,dtype=complex)
        for j in pi:T=Ks[j][inds[j]]@T
        M[2*k:2*k+2,2*k:2*k+2]=T
    acc+=M.conj().T@M
multi_err=np.max(np.abs(acc-np.eye(12)));assert multi_err<1e-12
alpha=.001;N=2000;p0=15/16;crit=p0+math.sqrt(math.log(1/alpha)/(2*N))
results={"exact_promise_checks":"PASS","exact_order_identity":"PASS","fixed_order_upper_bound":"15/16","threshold_visibility":"7/8","exact_branch_affine_checks":exact_norm_count,"process_affine_max_residual":float(res),"process_eigen_max_residual":float(eigerr),"depolarizing_residual":float(np.max(np.abs(out-expect))),"random_process_link_max_residual":float(link_err),"random_channel_tp_max_residual":float(tp_err),"promise_readout_max_residual":float(promise_err),"backward_lab_signal_AB_BA":[float(D0),float(D1)],"ocb_game_success":float(ps),"ocb_normalization_residual":float(ocb_norm),"three_switch_tp_max_residual":float(multi_err),"ideal_success":1.0,"communication_binary_success_d2":.625,"hoeffding_N":N,"hoeffding_alpha":alpha,"minimum_success_count_strict":math.floor(N*crit)+1,"hoeffding_fraction_threshold":crit,"numeric_precision":"float64; checks are not interval certificates"}
root=Path(__file__).resolve().parent
(root/'verification.json').write_text(json.dumps(results,indent=2)+'\n')
np.savez_compressed(root/'process_matrices.npz',w_AB=w0.ravel(),w_BA=w1.ravel(),gammas=np.array(gammas),W=np.array(Ws),W_ocb=Wocb,axis_order=np.array(['AI','AO','BI','BO','C','T']))
print(json.dumps(results,indent=2))

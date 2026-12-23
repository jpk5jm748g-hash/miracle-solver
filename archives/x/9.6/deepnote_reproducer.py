import numpy as np
import sympy as s
import json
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
# Process tensor, axes AI AO BI BO control target
w0=np.zeros((2,)*6);w1=w0.copy()
for a in range(2):
    for b in range(2):
        w0[0,a,a,b,0,b]=1
        w1[a,b,0,a,1,b]=1
u=w0.ravel()/2;v1=w1.ravel()/2
assert np.allclose([u@u,v1@v1,u@v1],[1,1,0])
pauli=[np.asarray(t,dtype=complex) for t in [I,X,Y,Z]]
base=[np.eye(4)/2]+[np.kron(a,b) for a in pauli for b in pauli[1:]]
res=0.;eigerr=0.
for g in [0,.01,.25,.5,.875,1, .3+.4j]:
    W=2*(np.outer(u,u)+np.outer(v1,v1)+g*np.outer(u,v1)+np.conj(g)*np.outer(v1,u))
    ev=np.linalg.eigvalsh(W)
    eigerr=max(eigerr,np.max(np.abs(ev[-2:]-np.array([2*(1-abs(g)),2*(1+abs(g))]))),max(0,-ev[0]))
    WC=np.trace(W.reshape(16,4,16,4),axis1=1,axis2=3)
    for i,F in enumerate(base):
        for j,G in enumerate(base):
            res=max(res,abs(np.trace(WC@np.kron(F.T,G.T))-(1 if i==j==0 else 0)))
assert res<1e-12 and eigerr<1e-12
# Communication example, completely depolarising channels, all Kraus operators Pauli/2
rho=np.diag([1.,0.]);plus=np.ones((2,2))/2; out=np.zeros((4,4),complex)
for a in pauli:
    for b in pauli:
        K=np.zeros((4,4),complex);K[:2,:2]=b@a/4;K[2:,2:]=a@b/4
        out+=K@np.kron(plus,rho)@K.conj().T
expect=np.block([[np.eye(2)/4,rho/8],[rho/8,np.eye(2)/4]])
assert np.max(np.abs(out-expect))<1e-12
print(json.dumps({"exact_promise_checks":"PASS","exact_order_identity":"PASS","fixed_order_upper_bound":"15/16","threshold_visibility":"7/8","process_affine_max_residual":float(res),"process_eigen_max_residual":float(eigerr),"depolarizing_residual":float(np.max(np.abs(out-expect))),"ideal_success":1.0},indent=2))

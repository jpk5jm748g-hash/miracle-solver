"""Optional general finite-use SDP, requires CVXPY >= 1.6 and a conic solver.
Not executed for the V5 release; verify_v5.py checks the one-use formula separately.
Run e.g. python code/solve_adaptive_sdp.py --uses 2 --eta .95 --budget 1.
Budget = sum of expected specimen-path occupations, not injected particles.
"""
import argparse, json
import numpy as np
import cvxpy as cp
p=argparse.ArgumentParser();p.add_argument('--uses',type=int,default=1);p.add_argument('--eta',type=float,default=.95);p.add_argument('--budget',type=float,default=.5);p.add_argument('--solver',default='CLARABEL');args=p.parse_args()
N=args.uses; eta=args.eta; mu=args.budget
if not (1<=N<=2 and 0<eta<1 and 0<mu<=N):raise ValueError('Demo uses 1 or 2 slots, positive budget, 0<eta<1.')
A1=np.zeros((6,2),complex);A1[0,0]=1;A1[3,0]=np.sqrt(eta);A1[5,1]=np.sqrt(1-eta)
B1=np.zeros_like(A1);B1[3,0]=1j*np.sqrt(eta)
J1=A1@A1.conj().T;L1=np.outer(A1[:,1],A1[:,1].conj())/(1-eta)
def kron_all(xs):
    y=np.array([[1.]])
    for x in xs:y=np.kron(y,x)
    return y
A=kron_all([A1]*N);B=sum(kron_all([B1 if i==j else A1 for i in range(N)]) for j in range(N))
C=sum(kron_all([L1 if i==j else J1 for i in range(N)]) for j in range(N))
X=[]; cons=[]
for n in range(1,N+1):
    Xn=cp.Variable((2*6**(n-1),2*6**(n-1)),hermitian=True);X.append(Xn);cons.append(Xn>>0)
    if n==1:cons.append(cp.trace(Xn)==1)
    else:cons.append(cp.partial_trace(Xn,[2]+[3,2]*(n-1),axis=0)==cp.kron(np.eye(3),X[n-2]))
T=cp.kron(np.eye(3),X[-1]);cons.append(cp.real(cp.trace(T@C))<=mu)
r=A.shape[1]; H=[]
for i in range(r):
    h=np.zeros((r,r),complex);h[i,i]=1;H.append(h)
for i in range(r):
    for j in range(i+1,r):
        h=np.zeros((r,r),complex);h[i,j]=h[j,i]=1;H.append(h)
        h=np.zeros((r,r),complex);h[i,j]=-1j;h[j,i]=1j;H.append(h)
V=[-1j*A@h for h in H]+[B]
M=cp.bmat([[cp.reshape(cp.real(cp.trace(T@(v@u.conj().T))), (1,1),order='C') for v in V] for u in V]);t=cp.Variable();E=np.zeros((len(V),len(V)));E[-1,-1]=1
cons.append(M-t*E>>0);problem=cp.Problem(cp.Maximize(4*t),cons);problem.solve(solver=args.solver)
print(json.dumps({'status':problem.status,'objective':problem.value,'cost':float(np.real(np.trace(T.value@C))) if T.value is not None else None,'solver':args.solver,'cvxpy':cp.__version__,'warning':'floating point; not a rigorous numerical certificate'},indent=2))

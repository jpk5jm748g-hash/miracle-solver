# Independent decoder SDP; unnormalized Choi matrix on retained input B, then logical output L.
import numpy as np, json
import cvxpy as cp
from scipy.linalg import eigh, eigvalsh
from threadpoolctl import threadpool_limits
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.])
def emb(p,j,n):
    a=np.array([[1.]])
    for k in range(n): a=np.kron(a,p if k==j else I)
    return a
def red(A,b,c): return np.trace(A.reshape(b,c,b,c),axis1=1,axis2=3)/c
with threadpool_limits(limits=1):
    out=[]
    for n,kind in [(6,'ring'),(8,'cube')]:
        D=2**n; b=2**(n//2); c=D//b
        ops=[[emb(p,j,n) for j in range(n)] for p in [X,Y,Z]]
        edges=[(j,(j+1)%n) for j in range(n)] if kind=='ring' else sorted({tuple(sorted((j,j^(1<<k)))) for j in range(n) for k in range(3)})
        H=sum(ops[2][i]@ops[2][j] for i,j in edges)+.9*sum(ops[0])+sum((.31+.07*j)*ops[2][j] for j in range(n))
        e,V=eigh(H); U=(V*np.exp(-1.25j*e))@V.conj().T
        aa=[red(U@p[0]@U.conj().T,b,c) for p in ops]
        W=[float(np.trace(a@a).real/b) for a in aa]
        A=(np.eye(2*b)+sum(np.kron(a.T,p) for a,p in zip(aa,[X,Y,Z])))/(4*b)
        A=(A+A.conj().T)/2
        J=cp.Variable((2*b,2*b),hermitian=True)
        con=[J>>0,cp.partial_trace(J,[b,2],axis=1)==np.eye(b)]
        prob=cp.Problem(cp.Maximize(cp.real(cp.trace(A@J))),con)
        prob.solve(solver='SCS',eps=1e-7,max_iters=40000,verbose=False)
        j=(J.value+J.value.conj().T)/2; v,Q=eigh(j); j=(Q*np.maximum(v,1e-12))@Q.conj().T
        T=np.trace(j.reshape(b,2,b,2),axis1=1,axis2=3); u,P=eigh(T); K=np.kron((P*(1/np.sqrt(u)))@P.conj().T,I); j=K@j@K
        Yd=con[1].dual_value; Yd=(Yd+Yd.conj().T)/2
        delta=max(0.,-float(eigvalsh(np.kron(Yd,I)-A)[0]))+1e-10; Yd=Yd+delta*np.eye(b)
        out.append(dict(n=n,geometry=kind,solver_status=prob.status,primal_value=float(np.trace(A@j).real),dual_value=float(np.trace(Yd).real),primal_min_eigen=float(eigvalsh(j)[0]),dual_min_eigen=float(eigvalsh(np.kron(Yd,I)-A)[0]),tp_residual=float(np.linalg.norm(np.trace(j.reshape(b,2,b,2),axis1=1,axis2=3)-np.eye(b),'fro')),analytic_lower=(1+sum(W))/4,analytic_upper=(1+sum(np.sqrt(W)))/4,solver='SCS',cvxpy=cp.__version__))
    print(json.dumps(out))

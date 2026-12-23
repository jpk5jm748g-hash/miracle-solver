# Dependency-free SDP dual log-det barrier, with feasible primal repair.
import numpy as np, json
from scipy.linalg import eigh, eigvalsh, solve
from threadpoolctl import threadpool_limits
I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.])
def emb(p,j,n):
    a=np.array([[1.]])
    for k in range(n): a=np.kron(a,p if k==j else I)
    return a
def red(A,b,c): return np.trace(A.reshape(b,c,b,c),axis1=1,axis2=3)/c
def ptr(A,b): return np.trace(A.reshape(b,2,b,2),axis1=1,axis2=3)
def hs_basis(b):
    z=[]
    for i in range(b):
        a=np.zeros((b,b),complex);a[i,i]=1;z.append(a)
    for i in range(b):
        for j in range(i+1,b):
            a=np.zeros((b,b),complex);a[i,j]=a[j,i]=1/np.sqrt(2);z.append(a)
            a=np.zeros((b,b),complex);a[i,j]=-1j/np.sqrt(2);a[j,i]=1j/np.sqrt(2);z.append(a)
    return np.array(z)
def optimize(M,b):
    B=hs_basis(b); T=np.array([np.kron(q,I) for q in B]); Yd=(np.linalg.norm(M,2)+.1)*np.eye(b,dtype=complex)
    counts=[]; mu=.1
    for mu in [.1,.02,.004,.0008,.00016,.000032,.0000064,.00000128,.000000256,.0000000512,.00000001024]:
        for step in range(60):
            W=np.kron(Yd,I)-M; e,V=eigh(W)
            if e[0]<=0: raise ValueError('lost interior')
            wi=(V*(1/e))@V.conj().T
            G=np.eye(b)-mu*ptr(wi,b)
            g=np.einsum('kij,ji->k',B,G).real
            if np.linalg.norm(g)<1e-9: break
            # Hessian is Gram of W^{-1/2}(B_k tensor I)W^{-1/2}.
            R=(V*(1/np.sqrt(e)))@V.conj().T
            F=(R@T@R).reshape(len(T),-1)
            h=mu*(F@F.conj().T).real
            d=solve(h,-g,assume_a='pos')
            DY=np.einsum('k,kij->ij',d,B); DW=np.kron(DY,I)
            old=np.trace(Yd).real-mu*np.log(e).sum()
            gd=float(g@d); alpha=1.
            for _ in range(70):
                en=eigvalsh(W+alpha*DW)
                if en[0]>0 and np.trace(Yd+alpha*DY).real-mu*np.log(en).sum()<=old+1e-4*alpha*gd+1e-15: break
                alpha*=.5
            else: break
            Yd=Yd+alpha*DY
            if -gd<1e-19: break
        counts.append(step+1)
    W=np.kron(Yd,I)-M; e,V=eigh(W); J=mu*(V*(1/e))@V.conj().T
    u,P=eigh(ptr(J,b)); K=np.kron((P*(1/np.sqrt(u)))@P.conj().T,I); J=K@J@K
    Yd=Yd+(max(0.,-eigvalsh(W)[0])+1e-12)*np.eye(b)
    return dict(primal=float(np.trace(M@J).real),dual=float(np.trace(Yd).real),primal_min=float(eigvalsh(J)[0]),dual_min=float(eigvalsh(np.kron(Yd,I)-M)[0]),tp_residual=float(np.linalg.norm(ptr(J,b)-np.eye(b),'fro')),iterations=counts)
with threadpool_limits(limits=1):
    out=[]
    for n,kind in [(6,'ring'),(8,'cube')]:
        D=2**n; b=2**(n//2); c=D//b
        ops=[[emb(p,j,n) for j in range(n)] for p in [X,Y,Z]]
        edges=[(j,(j+1)%n) for j in range(n)] if kind=='ring' else sorted({tuple(sorted((j,j^(1<<k)))) for j in range(n) for k in range(3)})
        H=sum(ops[2][i]@ops[2][j] for i,j in edges)+.9*sum(ops[0])+sum((.31+.07*j)*ops[2][j] for j in range(n))
        e,V=eigh(H); U=(V*np.exp(-1.25j*e))@V.conj().T
        aa=[red(U@p[0]@U.conj().T,b,c) for p in ops]; W=[float(np.trace(a@a).real/b) for a in aa]
        M=(np.eye(2*b)+sum(np.kron(a.T,p) for a,p in zip(aa,[X,Y,Z])))/(4*b); M=(M+M.conj().T)/2
        r=optimize(M,b); r.update(n=n,geometry=kind,analytic_lower=(1+sum(W))/4,analytic_upper=(1+sum(np.sqrt(W)))/4)
        out.append(r)
    print(json.dumps(out))

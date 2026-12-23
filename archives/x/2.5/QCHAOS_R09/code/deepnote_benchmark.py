import numpy as np, json, itertools
from scipy.linalg import eigh, eigvalsh
from threadpoolctl import threadpool_limits
with threadpool_limits(limits=1):
    I=np.eye(2); X=np.array([[0,1],[1,0]]); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1.])
    def embed(p,j,n):
        a=np.array([[1.]])
        for k in range(n): a=np.kron(a,p if k==j else I)
        return a
    def reduced(A,keep,n):
        omit=[j for j in range(n) if j not in keep]; order=keep+omit
        b=2**len(keep); c=2**len(omit)
        return np.trace(A.reshape([2]*(2*n)).transpose(order+[j+n for j in order]).reshape(b,c,b,c),axis1=1,axis2=3)/c
    out=[]
    for n,kind in [(6,'ring'),(8,'cube')]:
        d=2**n
        ops=[[embed(p,j,n) for j in range(n)] for p in [X,Y,Z]]
        edges=[(j,(j+1)%n) for j in range(n)] if kind=='ring' else sorted({tuple(sorted((j,j^(1<<k)))) for j in range(n) for k in range(3)})
        H=sum(ops[2][i]@ops[2][j] for i,j in edges)+.9*sum(ops[0]) + sum((.31+.07*j)*ops[2][j] for j in range(n))
        e,V=eigh(H); gaps=np.diff(e); r=np.minimum(gaps[1:],gaps[:-1])/np.maximum(gaps[1:],gaps[:-1])
        t=1.25; U=(V*np.exp(-1j*t*e))@V.T.conj()
        A=[U@p[0]@U.T.conj() for p in ops]
        keep=list(range(n//2)); w=[]; ds=[]
        for a in A:
            b=reduced(a,keep,n); w.append(float(np.trace(b@b).real/len(b))); ds.append(float(np.sum(np.abs(eigvalsh(b)))/len(b)))
        a=A[2]; p=ops[0][-1]; c=float(np.linalg.norm(a@p-p@a,'fro')**2/d); f=float(np.trace(a@p@a@p).real/d)
        out.append(dict(n=n,geometry=kind,gap_ratio=float(r.mean()),sff=float(abs(np.exp(-1j*t*e).sum())**2/d**2),weights=w,trace_distances=ds,reverse_decoder_Fe=(1+sum(w))/4,otoc=c,otoc_residual=abs(c-2*(1-f)),unitarity=float(np.linalg.norm(U.T.conj()@U-np.eye(d),'fro')/np.sqrt(d)),eigen_residual=float(np.linalg.norm(H@V-V*e,'fro')/np.linalg.norm(H,'fro'))))
    print(json.dumps(out))

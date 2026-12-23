"""Tighten Gram margin by local linear algebra proposals and exact correction.
No numerical eigensolver output is used as the proof.
"""
from r006_gram_search import *
from fractions import Fraction as F

def new_search(co,Q0,margin,maxiter=1000):
    tf=target(co); t=np.array(tf,float); v=vec(Q0); v=v+P@(t[inds]-U@v)
    for it in range(maxiter):
        Q=mat(v);eig,V=la.eigh(Q,check_finite=False)
        if eig[0]>margin*.995 and np.max(abs(W@v-t))<1e-9:break
        v0=vec((V*np.maximum(eig,margin))@V.T);v=v0+P@(t[inds]-U@v0)
    Q=mat(v);print('margin proposal',margin,'iterations',it,'min eig',np.linalg.eigvalsh(Q)[0],flush=True)
    return Q,tf

if __name__=='__main__':
    old=json.loads((ROOT/'r006_gram_certificates.json').read_text()); out=[]
    for row in old:
        co,res=parse(row['artifact'],row['sha256']);Q=np.zeros((n,n))
        for (i,j),x in zip(pairs,row['Q_upper']):Q[i,j]=Q[j,i]=float(F(x))
        best=Q; bound=F(4,10000)
        for margin in [.005,.0075,.01]:
            Q,tf=new_search(co,best,margin,1000)
            mine=float(np.linalg.eigvalsh(Q)[0])
            candidate=F(max(0,int(mine*9000)),10000)
            if candidate<=bound:break
            best=Q;bound=candidate
        A=exact_correct(best,target(co)); piv=ldlt(A-bound*np.eye(n,dtype=int));assert all(x>0 for x in piv)
        out.append(dict(artifact=row['artifact'],sha256=row['sha256'],asr_residual=str(res),gram_size=n,exact_lower_bound=str(bound),Q_upper=[str(A[i,j]) for i,j in pairs],minimum_pivot_approx=float(min(piv))))
        print('CERTIFIED',row['artifact'],bound,'min pivot',float(min(piv)),flush=True)
    (ROOT/'r007_gram_certificates.json').write_text(json.dumps(out,indent=2)+'\n')

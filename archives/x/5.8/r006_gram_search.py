"""Search for a strictly positive Gram matrix in the acoustic-difference basis.
Only exact reconstruction and positive rational LDL pivots are a certificate.
The NumPy/SciPy linear-algebra search itself is not proof.
"""
from r006_ifc import *
import scipy.linalg as la
from time import monotonic
from math import lcm
# Each row of B(z) is one displacement component times a monomial, or an acoustic monomial difference.
zero=(0,0,0)
B=[]
for j in range(6):
    for e in E:
        if j<3 and e==zero:continue
        B.append((j,[(e,1)] if j>=3 else [(e,1),(zero,-1)]))
n=len(B); pairs=[(i,j) for i in range(n) for j in range(i,n)]
keys=[(r,i,j) for r in R if r>=zero for i in range(6) for j in range(6) if r!=zero or i<=j]
keyidx={k:i for i,k in enumerate(keys)}
M=np.zeros((len(keys),len(pairs)),dtype=np.int64)
for k,(i,j) in enumerate(pairs):
    for a,b in ([(i,j)] if i==j else [(i,j),(j,i)]):
        c,L=B[a];d,U=B[b]
        for e,s in L:
            for f,t in U:
                key=(tuple(v-u for u,v in zip(e,f)),c,d)
                if key in keyidx:M[keyidx[key],k]+=s*t
# Frobenius norm of a symmetric matrix counts off-diagonal variables twice.
scale=np.array([1 if i==j else 2**.5 for i,j in pairs]); W=M/scale
# Select independent equations and variables; a separate exact verification covers all equations.
_,R0,rp=la.qr(W.T,mode='economic',pivoting=True); rank=sum(abs(np.diag(R0))>1e-8); inds=rp[:rank]; U=W[inds,:]
_,R1,cp=la.qr(U,mode='economic',pivoting=True); piv=cp[:rank]
G=U@U.T; chol=la.cho_factor(G); P=U.T@la.cho_solve(chol,np.eye(rank))
print('map',M.shape,'rank',rank,flush=True)

def mat(x):
    Q=np.zeros((n,n)); ix,jx=np.array(pairs).T; Q[ix,jx]=x/scale;Q[jx,ix]=x/scale;return Q

def vec(Q):
    ix,jx=np.array(pairs).T;return Q[ix,jx]*scale

def target(co):
    return [ (S.T@co[r]@S)[i,j] for r,i,j in keys ]

def search(co,maxiter=3500):
    tf=target(co); t=np.array(tf,float); v=P@t[inds]; print('initial min',np.linalg.eigvalsh(mat(v))[0],flush=True)
    # Alternating projections between affine constraints and Q >= margin I.
    margin=.0005
    for it in range(maxiter):
        Q=mat(v); eig,V=la.eigh(Q,check_finite=False); low=eig[0]
        if low>margin*.95 and np.max(abs(W@v-t))<1e-8:break
        Q=(V*np.maximum(eig,margin))@V.T;u=vec(Q);v=u+P@(t[inds]-U@u)
        if it%200==0:print(it,low,np.max(abs(W@v-t)),flush=True)
    print('end',it,np.linalg.eigvalsh(mat(v))[0],np.max(abs(W@v-t)),flush=True)
    return mat(v),tf

def exact_correct(Q,tf):
    # Round to rational integers; sparse exact Gaussian elimination on a selected square submatrix.
    den=10**10
    x=[F(round(Q[i,j]*den),den) for i,j in pairs]
    rhs=[tf[i]-sum(int(M[i,j])*x[j] for j in np.flatnonzero(M[i])) for i in inds]
    rows=[{k:F(int(M[i,j])) for k,j in enumerate(piv) if M[i,j]} for i in inds]
    # eliminate sparse, row swaps, normalize; use only exact rationals
    for j in range(rank):
        a=next(i for i in range(j,rank) if rows[i].get(j,0))
        rows[j],rows[a]=rows[a],rows[j];rhs[j],rhs[a]=rhs[a],rhs[j]
        z=rows[j][j]; rows[j]={k:v/z for k,v in rows[j].items()};rhs[j]/=z
        for i in range(j+1,rank):
            d=rows[i].pop(j,0)
            if d:
                for k,v in rows[j].items():
                    if k>j:
                        nv=rows[i].get(k,0)-d*v
                        if nv:rows[i][k]=nv
                        else:rows[i].pop(k,None)
                rhs[i]-=d*rhs[j]
    sol=[F(0)]*rank
    for i in reversed(range(rank)):sol[i]=rhs[i]-sum(v*sol[k] for k,v in rows[i].items() if k>i)
    for k,j in enumerate(piv):x[j]+=sol[k]
    assert all(sum(int(M[i,j])*x[j] for j in np.flatnonzero(M[i]))==tf[i] for i in range(len(keys)))
    A=np.zeros((n,n),object)
    for (i,j),v in zip(pairs,x):A[i,j]=A[j,i]=v
    return A

if __name__=='__main__':
    out=[]
    for aid,dig in ART:
        co,asr=parse(aid,dig); Q,t=search(co)
        if np.linalg.eigvalsh(Q)[0] <= 0:
            print('No strict Gram certificate found',aid);continue
        A=exact_correct(Q,t); print('exactly reconstructed',aid,flush=True)
        # Explicit strict lower bound: verify A - 1/10000 I by exact LDL.
        lb=F(1,10000); pivots=ldlt(A-lb*np.eye(n,dtype=int)); print('CERTIFIED',aid,'min pivot',float(min(pivots)),flush=True)
        out.append({'artifact':aid,'sha256':dig,'asr_residual':str(asr),'gram_size':n,'exact_lower_bound':str(lb),'Q_upper':[str(A[i,j]) for i,j in pairs]})
        (ROOT/'r006_gram_certificates.json').write_text(json.dumps(out,indent=2)+'\n')

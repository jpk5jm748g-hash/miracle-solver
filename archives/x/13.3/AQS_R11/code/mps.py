"""NumPy MPS, first-order unitary product formula, canonical SVD truncation.
Ledger is a real-arithmetic bound; float computations are not interval-certified.
"""
from verify import *
def product_mps(n):return [np.array([[[1.],[0.]]],complex) for _ in range(n)]
def canonicalize(A,i):
    # Bring orthogonality center to bond i,i+1.
    for j in range(i):
        l,_,r=A[j].shape;Q,R=np.linalg.qr(A[j].reshape(2*l,r));A[j]=Q.reshape(l,2,-1);A[j+1]=np.tensordot(R,A[j+1],axes=1)
    for j in range(len(A)-1,i+1,-1):
        l,_,r=A[j].shape;Q,R=np.linalg.qr(A[j].reshape(l,2*r).T);A[j]=Q.T.reshape(-1,2,r);A[j-1]=np.tensordot(A[j-1],R.T,axes=1)
def two_gate(A,i,U,chi):
    canonicalize(A,i); a,b=A[i],A[i+1];l,_,_=a.shape;_,_,r=b.shape
    M=np.tensordot(a,b,axes=1); M=np.einsum('abst,lstr->labr',U.reshape(2,2,2,2),M).reshape(2*l,2*r)
    u,s,v=np.linalg.svd(M,full_matrices=False);q=min(chi,len(s));discard=float(np.linalg.norm(s[q:]));A[i]=u[:,:q].reshape(l,2,q);A[i+1]=(s[:q,None]*v[:q,:]).reshape(q,2,r);return discard

def one_gate(A,i,U):A[i]=np.einsum('ab,lbr->lar',U,A[i])
def expectation(A,obs):
    E=np.ones((1,1),complex)
    for i,a in enumerate(A):E=np.einsum('xy,xar,ab,ybs->rs',E,a.conj(),obs.get(i,I),a,optimize=True)
    return float(E[0,0].real)
def vec(A):
    v=A[0][0]
    for a in A[1:]:v=np.tensordot(v,a,axes=1)
    return v.reshape(-1)
def run(n,chi,steps,T):
    g=.17;J=.31;dt=T/steps; A=product_mps(n); U=expm(-1j*dt*g*X);V=expm(-1j*dt*J*np.kron(Z,Z));trunc=0.; rows=[]
    # n-1 bonds, two noncommuting X fields per bond, norm 2*g*J each.
    comm_sum=4*(n-1)*abs(g*J)
    H=None;psi=None
    if n<=10:
        words=[word(n,[(i,'X')]) for i in range(n)]+[word(n,[(i,'Z'),(i+1,'Z')]) for i in range(n-1)];H=ham(words,[g]*n+[J]*(n-1));e,v=eigh(H);psi=np.zeros(2**n,complex);psi[0]=1; coeff=v.conj().T@psi
    for step in range(1,steps+1):
        for i in range(n):one_gate(A,i,U)
        for i in range(n-1):trunc+=two_gate(A,i,V,chi)
        if step not in {1,steps//2,steps}:continue
        t=step*dt;bound=step*dt**2*comm_sum/2+trunc; site=n//2; val=expectation(A,{site:Z}); norm2=expectation(A,{})
        stateerr='';obserr=''
        if H is not None:
            exact=v@(np.exp(-1j*t*e)*coeff); stateerr=float(np.linalg.norm(exact-vec(A)));obs=float(np.vdot(exact,op(word(n,[(site,'Z')]))@exact).real); obserr=abs(obs-val);assert stateerr<=bound+1e-10;assert obserr<=2*bound+1e-10
        rows.append(dict(n=n,chi=chi,step=step,time=t,norm_squared=norm2,observable_Z_center=val,discarded_norm_sum=trunc,trotter_bound=step*dt**2*comm_sum/2,state_norm_bound=bound,observable_bound=min(2,2*bound),dense_state_error=stateerr,dense_observable_error=obserr))
    return rows
if __name__=='__main__':
    rows=run(6,2,40,1.2)+run(6,8,40,1.2)+run(32,8,40,1.2);write_csv('mps_ledger.csv',rows);print('MPS rows',len(rows)); print(rows[-1])

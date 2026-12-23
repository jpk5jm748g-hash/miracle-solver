"""Independent signed-CAR and Euler-walk checks. Run with OPENBLAS_NUM_THREADS=1."""
import itertools as it, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parents[1]
beta=.8; k=6; rstar=7/(48*math.exp(.25)); n=4
U=np.array([17.,9.,22.,13.]); vu=np.array([.8,-.5,1.2,-.3]); vd=np.array([-1.1,.2,.4,.7]); t=.05
phases=[.31,-.72,.53,math.pi+.22]
edges=[(i,(i+1)%n,t*np.exp(1j*p),t*np.exp(1j*(p*.37-.22))) for i,p in enumerate(phases)]

def car(s,i,j):
    if not (s>>j&1) or (s>>i&1): return None
    b=s^(1<<j); sign=(-1)**((s&((1<<j)-1)).bit_count()+(b&((1<<i)-1)).bit_count())
    return b|(1<<i),sign

def build():
    groups={}
    for s in range(1<<(2*n)):
        groups.setdefault(((s&((1<<n)-1)).bit_count(),(s>>n).bit_count()),[]).append(s)
    blocks=[]
    for states in groups.values():
        ix={s:i for i,s in enumerate(states)}; d=[]
        for s in states:
            a=np.array([s>>i&1 for i in range(n)]); b=np.array([s>>(n+i)&1 for i in range(n)])
            d.append(U@((a-.5)*(b-.5))+vu@a+vd@b)
        mats=[]
        for i,j,tu,td in edges:
            A=np.zeros((len(states),len(states)),complex)
            for off,amp in [(0,tu),(n,td)]:
                for p,q,c in [(i+off,j+off,amp),(j+off,i+off,np.conj(amp))]:
                    for col,s in enumerate(states):
                        h=car(s,p,q)
                        if h is not None: A[ix[h[0]],col]+=h[1]*c
            mats.append(A)
        blocks.append((np.array(d),mats))
    shift=min(min(d) for d,_ in blocks)
    return [(d-shift,mats) for d,mats in blocks]

blocks=build()
def log_series(a):
    a=np.asarray(a)/a[0]; b=np.zeros_like(a)
    for m in range(1,len(a)): b[m]=a[m]-sum(j*b[j]*a[m-j] for j in range(1,m))/m
    return b

def series(S,M):
    co=np.zeros(k+1,complex); exact=0j
    for d,mats in blocks:
        h=len(d); zero=np.zeros((h,h),complex); T=sum((mats[e] for e in S),zero.copy())
        if M is None:
            A=np.diag(-beta*d); B=-beta*T
            X=expm(np.kron(np.eye(k+1),A)+np.kron(np.diag(np.ones(k),1),B))
            co += [np.trace(X[:h,i*h:(i+1)*h]) for i in range(k+1)]
            exact+=np.exp(-beta*np.linalg.eigvalsh(np.diag(d)+T)).sum()
        else:
            dt=beta/M; D=np.exp(-dt*d); powers=[np.eye(h,dtype=complex)]
            for j in range(1,k+1): powers.append(powers[-1]@(-dt*T)/j)
            step=[P*D[None,:] for P in powers]; total=[np.eye(h,dtype=complex)]+[zero.copy() for _ in range(k)]
            for _ in range(M): total=[sum((total[j]@step[i-j] for j in range(i+1)),zero.copy()) for i in range(k+1)]
            co += [np.trace(a) for a in total]
            exact+=np.trace(np.linalg.matrix_power(expm(-dt*T)*D[None,:],M))
    assert abs(exact.imag)<1e-9*max(1,exact.real)
    return co,exact.real

def connected(S):
    if not S:return False
    seen={S[0]}; v=set(edges[S[0]][:2])
    while True:
        nxt={i for i in S if i not in seen and v.intersection(edges[i][:2])}
        if not nxt:break
        seen|=nxt
        for i in nxt:v.update(edges[i][:2])
    return len(seen)==len(S)

def all_subs(S):
    return [a for j in range(len(S)+1) for a in it.combinations(S,j)]

def walks(L):
    pts=list(it.product(*(range(x) for x in L))); ix={p:i for i,p in enumerate(pts)}; A=np.zeros((len(pts),len(pts)),dtype=np.int64)
    for i,p in enumerate(pts):
        for d in range(3):
            for step in [-1,1]:
                q=list(p);q[d]=(q[d]+step)%L[d]; A[i,ix[tuple(q)]]=1
    assert np.all(A.sum(1)==6)
    counts={j:int(np.linalg.matrix_power(A,j)[0,0]) for j in range(2,11)}
    assert counts[4]==90+2*sum(x==4 for x in L)
    assert all(counts[j]==0 for j in [3,5,7,9])
    assert all(counts[j]/6**j<=2/27+1e-15 for j in [4,6,8,10])
    return counts

def main():
    J=max(np.linalg.norm(T,2) for _,mats in blocks for T in mats); rho=beta*J/rstar
    assert rho<1
    result={'beta':beta,'beta_U_max':float(beta*max(U)),'J':float(J),'r':float(beta*J),'rho':float(rho),'r_star':rstar,'ring':{},'torus_return_counts':{}}
    subsets=all_subs(tuple(range(n)))
    for M in [1,2,3,7,None]:
        traces={S:series(S,M) for S in subsets}; logs={S:log_series(a) for S,(a,z) in traces.items()}
        a,z=traces[tuple(range(n))]; b=logs[tuple(range(n))]; pred=np.zeros_like(b)
        for S in subsets:
            if connected(S):
                for A in all_subs(S):pred+=(-1)**(len(S)-len(A))*logs[A]
        err=np.max(np.abs(pred-b)); odd=np.max(np.abs(b[1::2])); assert err<5e-10 and odd<5e-12
        entry={'Z_over_Z0':float(z/a[0].real),'coefficients':b.real.tolist(),'connected_support_max_error':float(err),'odd_coefficient_max':float(odd),'truncations':{}}
        for m in [2,4,6]:
            e=abs(math.log(z/a[0].real)-sum(b[1:m]).real); bound=n/4*rho**m; assert e<=bound+1e-12
            entry['truncations'][m]={'log_error':float(e),'analytic_bound':float(bound)}
        mixed=abs((traces[(0,1)][0][2]-traces[(0,)][0][2]-traces[(1,)][0][2]+traces[()][0][2])/a[0]);assert mixed<1e-12
        entry['degree_odd_mixed_coefficient']=float(mixed)
        result['ring'][str(M)]=entry
    for L in [(4,4,4),(4,4,6),(6,6,6)]:result['torus_return_counts']['x'.join(map(str,L))]=walks(L)
    q=7/8; kp=q*q/12+(2/27)*q**4/(1-q*q); assert kp<.25
    result['pinned_majorant']=kp
    result['general_degree6_majorant']=.7**2/12+.7**3/(6*(1-.7))
    text=json.dumps(result,indent=2)+'\n'; (ROOT/'results'/'verify_euler_cluster_r10.json').write_text(text);print(text)
if __name__=='__main__':main()

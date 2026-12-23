"""Exact dyadic-target moments via CRT of sparse Gaussian-integer Liouvillian actions.
All original binary64 Hamiltonian entries interpreted as exact rationals, then Hermitianized.
Lindblad and reaction rates are declared decimal rationals (not measured parameters).
No quantization of H. No native CRY4 or infinite-time sign claim.
"""
import r6_trajectories as r6
import numpy as np, scipy, sys, json, math, time
from scipy import sparse as sp
from fractions import Fraction as F
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def csr(x):
    x=x.tocsr();x.sum_duplicates();x.eliminate_zeros();x.sort_indices();return x

def prime(n):
    if n<2:return False
    if n%2==0:return n==2
    return all(n%i for i in range(3,math.isqrt(n)+1,2))

def exact_sparse(H,D):
    # D times the exact Hermitian part, computed using Python integers.
    H=csr(H);ht=csr(H.getH()); out=[]
    for i in range(H.shape[0]):
        a={int(j):complex(v) for j,v in zip(H.indices[H.indptr[i]:H.indptr[i+1]],H.data[H.indptr[i]:H.indptr[i+1]])}
        b={int(j):complex(v) for j,v in zip(ht.indices[ht.indptr[i]:ht.indptr[i+1]],ht.data[ht.indptr[i]:ht.indptr[i+1]])}
        row={}
        for j in a.keys()|b.keys():
            u,v=a.get(j,0j),b.get(j,0j)
            r=(F(u.real)+F(v.real))*D/2; q=(F(u.imag)+F(v.imag))*D/2
            assert r.denominator==q.denominator==1
            if r or q:row[j]=(int(r),int(q))
        out.append(row)
    return out

def prep():
    models=[r6.build(r6.r3.A,r6.r3.B,t) for t in (0,90)]
    # Frozen binary64 inputs ensure the target is identical across environments.
    import hashlib
    manifest=ROOT/'r9_H_manifest.json'
    if manifest.exists():
        checks=json.loads(manifest.read_text())
        for t,m in zip((0,90),models):
            for s in range(2):
                name=f'r9_H_{t}_{s}.npz';p=ROOT/name
                assert hashlib.sha256(p.read_bytes()).hexdigest()==checks[name]
                m['H'][s]=sp.load_npz(p)
    D=2*max(F(float(v)).denominator for m in models for h in m['H'] for a in [h.data.real,h.data.imag] for v in a)
    W=math.lcm(D,160); d=models[0]['d']; Z=d//4
    H=[[exact_sparse(h,D) for h in m['H']] for m in models]
    hmax=F(max(sum(abs(x)+abs(y) for x,y in row.values()) for hh in H for h in hh for row in h),D)
    # For Hermitian block trace norm: commutator <=2||H||, loss <=max K,
    # local dissipators <=2R, switch <=2max lambda. Use integral upper bound M.
    R=F(137,80); bound=2*hmax+F(6,5)+2*R+F(8,5);M=math.ceil(bound)
    dims=[2]+[int(2*a[1]+1) for a in r6.r3.A]+[2]+[int(2*b[1]+1) for b in r6.r3.B];e2=len(r6.r3.A)+1
    def pair(A,scale=1):
        A=csr(A);return tuple(csr(sp.csr_matrix((np.rint(x*scale).astype(np.int64),A.indices.copy(),A.indptr.copy()),shape=A.shape)) for x in (A.data.real,A.data.imag))
    P=pair(models[0]['P'],2);Id=pair(sp.eye(d,format='csr',dtype=complex));js=[]
    def embed(o,i):return sp.kron(sp.kron(sp.eye(math.prod(dims[:i]),format='csr'),sp.csr_matrix(o),format='csr'),sp.eye(math.prod(dims[i+1:]),format='csr'),format='csr')
    for j,dim in enumerate(dims):
        if j in [0,e2]:ops=[(np.diag([1,-1]),F(1,10) if j==0 else F(3,20))]
        elif dim==2:ops=[(np.array([[0,1],[1,0]]),F(3,80)),(np.array([[0,-1j],[1j,0]]),F(3,80)),(np.diag([1,-1]),F(3,80))]
        else:ops=[(np.array([[0,1,0],[1,0,1],[0,1,0]]),F(3,40)),(np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]]),F(3,40)),(np.diag([1,0,-1]),F(3,20))]
        for o,c in ops:
            assert (c*W).denominator==1;js.append((pair(embed(o,j)),int(c*W)))
    return H,D,W,d,Z,P,Id,js,M,bound

G=prep()

def work(p):
    H,D,W,d,Z,P0,Id0,js0,M,bound=G
    # Every product is bounded by d*(p-1)^2 < signed 64-bit; sums and scalars
    # are separately reduced. Inner products reduce each product before sum.
    assert d*(p-1)**2<2**63-1 and d*d*(p-1)<2**63-1
    def mod(a):
        a=csr(a);a.data%=p;return csr(a)
    def pair_mod(a):return tuple(mod(x.copy()) for x in a)
    def add(a,b):return tuple(mod(x+y) for x,y in zip(a,b))
    def sc(a,k):return tuple(mod(x*(int(k)%p)) for x in a)
    def mul(a,b):
        ar,ai=a;br,bi=b
        return (mod(mod(ar@br)-mod(ai@bi)),mod(mod(ar@bi)+mod(ai@br)))
    def anti(a,b):return add(mul(a,b),mul(b,a))
    def comm(a,b):return add(mul(a,b),sc(mul(b,a),-1))
    def timesi(a):return (mod(-a[1]),a[0])
    def dot(a,b):return sum(int(mod(x.multiply(y)).data.sum(dtype=np.int64)) for x,y in zip(a,b))%p
    def bdot(a,b):return sum(dot(x,y) for x,y in zip(a,b))%p
    def eq(a,b):return all((x!=y).nnz==0 for x,y in zip(a,b))
    def adj(a):return (csr(a[0].T),mod(-a[1].T))
    def convert(h):
        i=[];j=[];r=[];q=[]
        for a,row in enumerate(h):
            for b,(x,y) in row.items():i.append(a);j.append(b);r.append(x%p);q.append(y%p)
        return tuple(csr(sp.csr_matrix((np.array(v,dtype=np.int64),(i,j)),shape=(d,d))) for v in (r,q))
    P=pair_mod(P0);Id=pair_mod(Id0);js=[(pair_mod(o),c) for o,c in js0];zero=(sp.csr_matrix((d,d),dtype=np.int64),)*2
    Ks=[12,9];Kt=[7,11];lam=[8,3];K=[add(sc(Id,2*kt),sc(P,ks-kt)) for ks,kt in zip(Ks,Kt)]
    R=F(137,80); out=[]
    for hh in H:
        hh=[convert(h) for h in hh];assert all(eq(h,adj(h)) for h in hh)
        def act(X,dual=False):
            out=[]
            for s,x in enumerate(X):
                y=sc(timesi(comm(hh[s],x)),(1 if dual else -1)*(W//D))
                y=add(y,sc(anti(K[s],x),-(W//40)))
                y=add(y,sc(x,-int(R*W)-lam[s]*(W//10)))
                y=add(y,sc(X[1-s],lam[s if dual else 1-s]*(W//10)))
                for o,c in js:y=add(y,sc(mul(mul(o,x),o),c))
                assert eq(y,adj(y));out.append(y)
            return out
        rho=[P,zero];ff=[sc(P,ks) for ks in Ks]
        Lr=act(rho);Lf=act(ff,True);L2r=act(Lr);L2f=act(Lf,True)
        assert bdot(ff,Lr)==bdot(Lf,rho)
        assert bdot(ff,L2r)==bdot(Lf,Lr)==bdot(L2f,rho)
        assert bdot(Lf,L2r)==bdot(L2f,Lr)
        out.append([bdot(ff,rho),bdot(ff,Lr),bdot(Lf,Lr),bdot(Lf,L2r),bdot(L2f,L2r)])
    return p,out

def main():
    _,D,W,d,Z,_,_,_,M,bound=G
    # Each direction moment numerator = 40 Z W^j f^(j)(0).
    B=[48*Z*(W*M)**j for j in range(5)]
    # Reconstruct both directions individually by signed CRT.
    ps=[];modulus=1;n=2**24-1
    while modulus<=2*max(B):
        while not prime(n):n-=2
        ps.append(n);modulus*=n;n-=2
    print('D',D,'W',W,'M',M,'primes',len(ps),'boundbits',max(B).bit_length(),flush=True)
    t=time.time();vals=[[0]*5 for _ in range(2)];m=1;records=[]
    with ProcessPoolExecutor(max_workers=3) as ex:
        for p,a in ex.map(work,ps,chunksize=1):
            for i in range(2):
                for j in range(5):vals[i][j]+=m*((a[i][j]-vals[i][j])*pow(m,-1,p)%p)
            m*=p;records.append([p,a]);print('CRT',len(records),p,'elapsed',round(time.time()-t,1),flush=True)
    vals=[[x-m if x>m//2 else x for x in v] for v in vals]
    assert all(abs(x)<=B[j] for v in vals for j,x in enumerate(v))
    derivatives=[[F(x,40*Z*W**j) for j,x in enumerate(v)] for v in vals]
    delta=[b-a for a,b in zip(*derivatives)];assert delta[0]==delta[1]==0 and delta[4]>0
    # Independent unused prime check after CRT reconstruction.
    p=n
    while not prime(p):p-=2
    _,a=work(p);assert [[x%p for x in v] for v in vals]==a
    def enc(x):return [x.numerator,x.denominator]
    out={'D':D,'W':W,'dimension':d,'Z':Z,'M_trace_norm':M,'M_exact_bound':enc(bound),'primes':ps,'crt_modulus':m,'numerator_bounds':B,'residues':records,'unused_prime_check':{'prime':p,'residues':a},'numerators':vals,'moments_exact':[[enc(x) for x in v] for v in derivatives],'moment_differences_exact':[enc(x) for x in delta],'moment_differences':[float(x) for x in delta],'runtime_s':time.time()-t,'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__}
    (ROOT/'r9_exact_moments.json').write_text(json.dumps(out,indent=2)+'\n');print('delta',out['moment_differences'], 'runtime',out['runtime_s'],flush=True)
if __name__=='__main__':main()

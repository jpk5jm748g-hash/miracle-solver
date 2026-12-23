#!/usr/bin/env python3
"""R04 independent reproducibility: exact integers and separate numerical checks.
Run from the archive root with OPENBLAS_NUM_THREADS=1 python code/r04_verify.py.
No external solver. No stochastic result is used as a mathematical proof.
"""
import itertools as it, collections as co, math, json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261202)
# Local alphabet: (0,0), (X,0), (0,X), (X,X), (X,Z), with one-site X=1,Z=2.
loc=[(0,0),(1,0),(0,1),(1,1),(1,2)]
def typ(p,q):
    if not p:return 2 if q else 0
    if not q:return 1
    return 3 if p==q else 4
def symp(p,q):return ((p&1)*((q>>1)&1)+((p>>1)&1)*(q&1))%2
def pairkey(a,b):
    p=loc[a][0]|(loc[b][0]<<2);q=loc[a][1]|(loc[b][1]<<2)
    return (bool(p),bool(q),bool(p^q),(int(a==4)+int(b==4))%2)
classes=co.defaultdict(list)
for a,b in it.product(range(5),repeat=2):classes[pairkey(a,b)].append((a,b))
# Independently enumerate Sp(4,2) from H,S,CNOT conjugations, phase ignored.
def apply(g,v):
    r=0
    for i in range(4):
        if v>>i&1:r^=g[i]
    return r
gens=[(2,1,4,8),(3,2,4,8),(1,2,8,4),(1,2,12,8),(5,2,4,10),(1,10,5,8)]
ident=(1,2,4,8); G={ident}; todo=co.deque([ident])
while todo:
    a=todo.popleft()
    for g in gens:
        b=tuple(apply(g,v) for v in a)
        if b not in G:G.add(b);todo.append(b)
assert len(G)==720
for a,b in it.product(range(5),repeat=2):
    p=loc[a][0]|(loc[b][0]<<2);q=loc[a][1]|(loc[b][1]<<2)
    orbit=set()
    for g in G:
        x,y=apply(g,p),apply(g,q)
        orbit.add((typ(x&3,y&3),typ(x>>2,y>>2)))
    assert orbit==set(classes[pairkey(a,b)])
def matchings(edges):
    out=[]
    for k in range(len(edges)+1):
        for ms in it.combinations(edges,k):
            flat=[x for e in ms for x in e]
            if len(flat)==len(set(flat)):out.append(ms)
    return out
def bfs(n,edges,root=0):
    start=tuple(4 if j==root else 0 for j in range(n))
    d={start:0}; parent={}; todo=co.deque([start]); ms=matchings(edges)
    while todo:
        s=todo.popleft()
        for m in ms[1:]:
            for opts in it.product(*(classes[pairkey(s[a],s[b])] for a,b in m)):
                z=list(s)
                for (a,b),(x,y) in zip(m,opts):z[a]=x;z[b]=y
                z=tuple(z)
                if z not in d:d[z]=d[s]+1;parent[z]=(s,m);todo.append(z)
    expected=(5**n-3**n)//2
    assert len(d)==expected and all(s.count(4)%2==1 for s in d)
    # Each predecessor is reachable in one matching; its distance is minimal by BFS.
    assert all(d[p]+1==d[s] for s,(p,m) in parent.items())
    for s,(p,m) in parent.items():
        assert all(pairkey(s[a],s[b])==pairkey(p[a],p[b]) for a,b in m)
        touched={j for e in m for j in e};assert all(s[j]==p[j] for j in range(n) if j not in touched)
    far=max(d,key=d.get); path=[far]
    while path[-1]!=start:path.append(parent[path[-1]][0])
    path=path[::-1]
    hist=dict(sorted(co.Counter(d.values()).items()))
    return dict(n=n,edges=edges,states=len(d),depth_hist=hist,max_depth=max(d.values()),farthest=far,witness=path),d
rec=[];depths={}
for n in (3,4,5,6):
    for kind in ('path','ring'):
        e=[(j,j+1) for j in range(n-1)]+([(n-1,0)] if kind=='ring' else [])
        r,d=bfs(n,e);r['geometry']=kind;rec.append(r);depths[(n,kind)]=d
# Exact dyadic spectral gaps and graph-state stabilizer support.
cluster=[]
for n in range(5,15):
    supports=co.Counter()
    for mask in range(1,1<<n):
        rotl=((mask<<1)|(mask>>(n-1)))&((1<<n)-1)
        rotr=(mask>>1)|((mask&1)<<(n-1))
        supports[(mask|(rotl^rotr)).bit_count()]+=1
    assert min(supports)>=3
    nums=sorted(sum((1 if m>>j&1 else -1)*(1<<(n-1-j)) for j in range(n)) for m in range(1<<n))
    assert all(b-a==2 for a,b in zip(nums,nums[1:]))
    cluster.append(dict(n=n,states=len(nums),min_stabilizer_weight=min(supports),gap_numerator=2,denominator=1<<n))
# Haar-basis test (illustrative only; probability theorem is analytic).
haar=[]
for d in (16,64,256,512):
    z=(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))/np.sqrt(2)
    q,r=np.linalg.qr(z);q=q*(np.diag(r)/np.abs(np.diag(r)))
    # Three balanced diagonal Pauli probes and a noncommuting probe.
    x=np.arange(d); probes=[(-1.)**((x>>j)&1) for j in range(3)]
    maxima=[float(np.max(np.abs(p@abs(q)**2))) for p in probes]
    maxima.append(float(np.max(np.abs(np.sum(q.conj()*q[x^1],axis=0)))))
    haar.append(dict(d=d,max_abs=max(maxima),unitary_resid=float(np.linalg.norm(q.conj().T@q-np.eye(d))/np.sqrt(d))))
# Actual Gibbs block correlators representing analytic Fejer approximants.
# a=1 (beta*hbar=4), numerical cutoff M=16m, not asymptotic theorem's M=m^4.
X=np.array([[0,1],[1,0]],complex);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);I=np.eye(2)
therm=[]; curves=[]
for m in (2,4,8,16,32):
    a=1.;R=m*a;M=16*m;N=1
    while N<16*M:N*=2
    theta=2*np.pi*np.arange(N)/N
    vals=np.tanh(np.pi*np.sin(theta)/(4*np.sinh(a/R)))
    # Real sine coefficients; Fejer sum includes k=1..M-1.
    coef=-2*np.fft.rfft(vals).imag[1:M]*(1-np.arange(1,M)/M)/N
    w=np.arange(1,M)/R
    keep=abs(coef)>1e-14;coef=coef[keep];w=w[keep]
    amp=abs(coef);L=float(amp@np.cosh(a*w));A=float(amp.sum()/L)
    p=min(.25,L/4,1/(4*L*A*A));q=math.sqrt(p/L)-p*A;rest=1-p-q
    assert q>=0 and rest>=0
    masses=p*amp*np.cosh(a*w)/L
    Fd=(p*A+q)**2
    assert abs(Fd-p/L)<1e-13
    residual=0.
    for z in [0.,.5,1.,2.,.4+.9j]:
        F=0j;two=0.
        for weight,om,c in zip(masses,w,coef):
            delta=om/2;rho=np.array([1.,np.exp(-4*delta)]);rho=rho/rho.sum();y=np.diag(rho**.25)
            phase=-np.sign(c)*np.pi/4
            V=X;W=np.cos(phase)*X+np.sin(phase)*Y
            # W(t)=exp(iHt)Wexp(-iHt), its lower off-diagonal phase is phase+delta*t.
            E=np.diag([1.,np.exp(1j*delta*z)]);Einv=np.diag([1.,np.exp(-1j*delta*z)])
            Wt=E@W@Einv
            F+=weight*np.trace(y@V@y@Wt@y@V@y@Wt)
            two+=weight*np.trace(y@y@V@y@y@V).real
        # zero-signal degenerate block with unit two-point values
        yz=(2**(-.25))*I;V=X;W=(X+Z)/np.sqrt(2)
        F+=q*np.trace(yz@V@yz@W@yz@V@yz@W)
        two+=q*np.trace(yz@yz@V@yz@yz@V).real
        target=np.dot(coef,np.sin(w*z))
        residual=max(residual,float(abs(F/(two*two)-target)))
    # Construct global Hamiltonian offsets analytically in the proof; direct block trace checks suffice.
    ratio=float(abs(coef@w)/(np.pi/4))
    ts=np.linspace(-4,4,401);curves.append((m,ts,np.sin(ts[:,None]*w)@coef))
    therm.append(dict(m=m,degree=M-1,retained_modes=len(coef),Fd=Fd,L=L,positive_zero_signal_mass=q,zero_operator_mass=rest,derivative_ratio=ratio,block_trace_residual=residual))
# Dressed commuting l-bit model in physical Pauli basis.
def embed(p,j,n):
    z=np.array([[1.]])
    for k in range(n):z=np.kron(z,p if k==j else I)
    return z
n=6;xx=[embed(X,j,n) for j in range(n)];zz=[embed(Z,j,n) for j in range(n)]
h0=sum((.2+.07*j)*zz[j] for j in range(n));J=.7;xi=1.3
for i in range(n):
    for j in range(i+1,n):h0+=J*np.exp(-(j-i)/xi)*(zz[i]@zz[j])
dressed=[]
for angle in (.15,.3,.7):
    U=np.eye(1<<n,dtype=complex)
    for i in (0,2,4):U=(np.cos(angle)*np.eye(1<<n)+1j*np.sin(angle)*xx[i]@xx[i+1])@U
    H=U@h0@U.conj().T;Q=[U@z@U.conj().T for z in zz]
    cons=max(float(np.linalg.norm(H@z-z@H,2)) for z in Q)
    exact=0.;phys_margin=0.
    for t in (.1,1.,3.,10.):
        V=expm(-1j*t*H);W=V.conj().T@(U@xx[0]@U.conj().T)@V;B=U@xx[-1]@U.conj().T
        C=W@B-B@W;got=np.linalg.norm(C,'fro')**2/(1<<n)
        exact=max(exact,float(abs(got-4*np.sin(2*J*np.exp(-5/xi)*t)**2)))
        W=V.conj().T@zz[0]@V;C=np.linalg.norm(W@zz[-1]-zz[-1]@W,2)
        bound=min(2,4*t*sum(J*np.exp(-(j-i)/xi) for i in (0,1) for j in (4,5)))
        phys_margin=max(phys_margin,float(C-bound))
    dressed.append(dict(angle=angle,conservation_residual=cons,exact_otoc_residual=exact,physical_bound_max_violation=max(0.,phys_margin)))
# Poisson edge-clock support process, 3D. Oriented active-site sampling thins occupied-occupied edges by 1/2.
# Exact rate is 6*|S| proposals; no finite-box boundary. Statistical sample only.
steps=[.5,1.,2.,3.];samples=[];trials=96;dirs=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
for trial in range(trials):
    a=[(0,0,0)];idx={a[0]:0};t=0.;j=0;row=[]
    def add(x):
        if x not in idx:idx[x]=len(a);a.append(x)
    def remove(x):
        if x not in idx:return
        i=idx.pop(x);y=a.pop()
        if i<len(a):a[i]=y;idx[y]=i
    while j<len(steps):
        nxt=t+rng.exponential(1/(6*len(a)))
        while j<len(steps) and steps[j]<=nxt:
            row.append((max(x[0] for x in a),len(a)));j+=1
        if j==len(steps):break
        t=nxt;x=a[int(rng.integers(len(a)))];d=dirs[int(rng.integers(6))];y=tuple(u+v for u,v in zip(x,d))
        if y in idx and rng.random()<.5:continue
        r=int(rng.integers(5))
        if r==0:remove(y);add(x)
        elif r==1:remove(x);add(y)
        else:add(x);add(y)
    samples.append(row)
samples=np.asarray(samples);np.save(ROOT/'data/r04_3d_samples.npy',samples)
mc=[dict(t=t,mean_right=float(samples[:,j,0].mean()),stderr_right=float(samples[:,j,0].std(ddof=1)/np.sqrt(trials)),mean_size=float(samples[:,j,1].mean()),analytic_mean_lower=.6*t) for j,t in enumerate(steps)]
res=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__),symplectic_group=len(G),local_patterns_checked=25,depth_results=rec,cluster=cluster,haar=haar,thermal=therm,dressed=dressed,poisson_3d=dict(trials=trials,seed=20261202,results=mc))
(ROOT/'data/r04_results.json').write_text(json.dumps(res,indent=2)+'\n')
# Charts have explicit mathematical/numerical labels.
fig,ax=plt.subplots(figsize=(7,3.5));ax.plot(ts,np.tanh(np.pi*ts/4),'k--',label='strip extremal')
for m,ts,y in curves:ax.plot(ts,y,label=f'm={m}, M={16*m}')
ax.set(xlabel='real time (a=1)',ylabel='normalized thermal OTOC');ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(ROOT/'figures/r04_thermal.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.8,3.4));
for kind in ('path','ring'):
    sub=[r for r in rec if r['geometry']==kind];ax.plot([r['n'] for r in sub],[r['max_depth'] for r in sub],marker='o',label=kind)
ax.set(xlabel='retained qubits',ylabel='worst exact two-qubit-layer depth',xticks=[3,4,5,6]);ax.legend();fig.tight_layout();fig.savefig(ROOT/'figures/r04_depth.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.8,3.4));ax.errorbar(steps,[r['mean_right'] for r in mc],yerr=[r['stderr_right'] for r in mc],marker='o',label='sample mean ± one standard error');ax.plot(steps,[.6*t for t in steps],'k--',label='analytic mean lower bound');ax.set(xlabel='time (edge rate 1)',ylabel='rightmost occupied coordinate');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(ROOT/'figures/r04_3d.pdf');plt.close(fig)
print(json.dumps(res,indent=2))

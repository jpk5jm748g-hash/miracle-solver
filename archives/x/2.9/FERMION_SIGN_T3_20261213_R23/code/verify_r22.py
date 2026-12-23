"""R22 recursive amplitude trees, small-instance numerical regression.
Exact finite-size partition tables are validation oracles, not the scalable algorithm.
The small fixed path budgets are not the theoretical certified budgets.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy, json, math, time, sys
from scipy.linalg import eigh, expm
from itertools import product
from pathlib import Path
from functools import lru_cache
rng=np.random.default_rng(20261212)
I=np.eye(4,dtype=complex); P=np.diag([1.,-1.,-1.,1.]).astype(complex)
C=[]
for m in range(2):
    a=np.zeros((4,4),complex)
    for k in range(4):
        if k>>m&1:a[k^(1<<m),k]=(-1)**((k&((1<<m)-1)).bit_count())
    C.append(a)
occ=np.array([[k&1,(k>>1)&1] for k in range(4)])
def kron(xs):
    ans=np.ones((1,1),complex)
    for x in xs:ans=np.kron(x,ans)
    return ans

def hop(n,i,j,s):
    def f(k):return [P if x<k else C[s] if x==k else I for x in range(n)]
    return tuple(a.conj().T@b for a,b in zip(f(i),f(j)))
def shift(op):
    out=np.zeros(2,dtype=int)
    for a in op:
        r,c=np.nonzero(abs(a)>1e-14)
        if not len(r):return None
        v=occ[r]-occ[c];assert np.all(v==v[0]);out+=v[0]
    return tuple(map(int,out))
def add(q,v):return tuple(a+b for a,b in zip(q,v))
def sub(q,v):return tuple(a-b for a,b in zip(q,v))
def valid(q,n):return all(0<=a<=n for a in q)
class Region:
    def __init__(self,sites,edges,U,beta):
        self.sites=sites;self.n=len(sites);self.beta=beta;self.U=U;self.tab={};self.children=[]
        self.e=[(sites.index(x),sites.index(y),s,h) for x,y,s,h in edges if x in sites and y in sites]
        self.cut=[]
        if self.n>1:
            k=self.n//2;self.k=k;self.children=[Region(sites[:k],edges,U,beta),Region(sites[k:],edges,U,beta)]
            self.cut=[(h,hop(self.n,i,j,s)) for i,j,s,h in self.e if (i<k)!=(j<k)]
            self.cut += [(h.conjugate(),tuple(a.conj().T for a in op)) for h,op in self.cut.copy()]
        self.S=sum(abs(h) for h,_ in self.cut)
    @lru_cache(None)
    def basis(self,q):
        return [k for k in range(4**self.n) if tuple(sum((k>>(2*i+s))&1 for i in range(self.n)) for s in range(2))==q]
    @lru_cache(None)
    def ham(self,q):
        # independent bitwise CAR, not built from local tensor factors
        basis=self.basis(q);d=len(basis);pos={b:i for i,b in enumerate(basis)};H=np.zeros((d,d),complex)
        for col,b in enumerate(basis):
            H[col,col]=sum(self.U[x]*(((b>>(2*i))&1)-.5)*(((b>>(2*i+1))&1)-.5) for i,x in enumerate(self.sites))
            for i,j,s,h in self.e:
                for a,c,v in [(2*i+s,2*j+s,h),(2*j+s,2*i+s,h.conjugate())]:
                    if b>>c&1 and not b>>a&1:
                        d0=b^(1<<c);sg=(-1)**((b&((1<<c)-1)).bit_count()+(d0&((1<<a)-1)).bit_count());H[pos[d0^(1<<a)],col]+=sg*v
        return H
    @lru_cache(None)
    def eig(self,q):return eigh(self.ham(q))
    @lru_cache(None)
    def ztrue(self,q):return float(np.exp(-self.beta*self.eig(q)[0]).sum())
    def z(self,q):return self.tab[q] if q in self.tab else self.ztrue(q)
    def d(self,q,tt,oo):
        ld=0.
        for i,dt in enumerate(tt):
            if not valid(q,self.n):return None
            ld+=dt/self.beta*math.log(self.z(q))
            if i<len(oo):
                v=shift(oo[i])
                if v is None:return None
                q=add(q,v)
        return math.exp(ld),q
    def prop(self,q,t):
        e,v=self.eig(q);return (v*np.exp(-t*e))@v.conj().T
    def query(self,q,tt,oo):
        qi=q;mat=np.eye(len(self.basis(q)),dtype=complex)
        for i,dt in enumerate(tt):
            mat=self.prop(q,dt)@mat
            if i<len(oo):
                new=add(q,shift(oo[i]));mat=kron(oo[i])[np.ix_(self.basis(new),self.basis(q))]@mat;q=new
        a=np.zeros((4**self.n,4**self.n),complex);a[np.ix_(self.basis(q),self.basis(qi))]=mat
        return a
class Tree:
    def __init__(self,n,qi,qo,leaf=None,terms=None):self.n=n;self.qi=qi;self.qo=qo;self.leaf=leaf;self.terms=terms;self.scale=1.
    def dense(self):
        if self.leaf is not None:return self.scale*self.leaf
        a=np.zeros((4**self.n,4**self.n),complex)
        for w,x,y in self.terms:a+=w*np.kron(y.dense(),x.dense())
        return self.scale*a
    def size(self):return 1 if self.leaf is not None else 1+sum(a.size()+b.size() for _,a,b in self.terms)
def inner(a,b,pins=None):
    pp=tuple([-1]*a.n if pins is None else pins)
    @lru_cache(None)
    def rec(x,y,p):
        if x.qi!=y.qi or x.qo!=y.qo:return 0j
        if x.leaf is not None:
            ro=np.arange(4) if p[0]<0 else [p[0]];v=np.vdot(x.leaf[ro,:],y.leaf[ro,:])
        else:
            v=0j
            for wx,ax,bx in x.terms:
                for wy,ay,by in y.terms:
                    if ax.qi!=ay.qi or bx.qi!=by.qi or ax.qo!=ay.qo or bx.qo!=by.qo:continue
                    k=ax.n;v+=wx.conjugate()*wy*rec(ax,ay,p[:k])*rec(bx,by,p[k:])
        return x.scale.conjugate()*y.scale*v
    return rec(a,b,pp)
def path(R,tt,oo):
    tnew=[];onew=[];phase=1+0j
    for i,dt in enumerate(tt):
        k=int(rng.poisson(R.S*dt));ts=np.sort(rng.uniform(0,dt,k));labs=rng.choice(len(R.cut),k,p=np.array([abs(h) for h,_ in R.cut])/R.S) if k else []
        prev=0.
        for t,j in zip(ts,labs):
            h,g=R.cut[j];tnew.append(float(t-prev));onew.append(g);phase*=-h/abs(h);prev=t
        tnew.append(float(dt-prev))
        if i<len(oo):onew.append(oo[i])
    return tuple(tnew),tuple(onew),phase

def allocations(R,q,tt,oo,D):
    A,B=R.children;k=R.k;oa=tuple(g[:k] for g in oo);ob=tuple(g[k:] for g in oo);out=[]
    for qa in product(range(k+1),repeat=2):
        qb=sub(q,qa)
        if not valid(qb,B.n):continue
        da=A.d(qa,tt,oa);db=B.d(qb,tt,ob)
        if da is not None and db is not None:out.append((qa,qb,oa,ob,da[0]*db[0]/D))
    return out
stats={'max_exact_path_weight_square_sum':0.,'sampled_paths':0,'max_contraction_error':0.}
def build(R,q,tt,oo,h,normalizer=None,clip=True):
    D,qo=R.d(q,tt,oo);D=D if normalizer is None else normalizer
    if not R.children:return Tree(R.n,q,qo,leaf=R.query(q,tt,oo)/D)
    terms=[]
    for _ in range(h):
        tn,on,phase=path(R,tt,oo);stats['sampled_paths']+=1
        al=allocations(R,q,tn,on,D);stats['max_exact_path_weight_square_sum']=max(stats['max_exact_path_weight_square_sum'],sum(a[-1]**2 for a in al))
        for qa,qb,oa,ob,w in al:
            a=build(R.children[0],qa,tn,oa,h);b=build(R.children[1],qb,tn,ob,h)
            terms.append((math.exp(R.S*sum(tt))*phase*w/h,a,b))
    T=Tree(R.n,q,qo,terms=terms)
    if clip:
        v=max(0,inner(T,T).real);T.scale=min(1.,2/math.sqrt(v)) if v else 1.
    return T

def sample(T):
    pins=[-1]*T.n
    for i in range(T.n):
        w=[]
        for a in range(4):pins[i]=a;w.append(max(0.,inner(T,T,pins).real))
        pins[i]=int(rng.choice(4,p=np.array(w)/sum(w)))
    return sum(x<<(2*i) for i,x in enumerate(pins))

def main():
    start=time.time();n=4;beta=.82;U=[8.,6.,9.,7.];edges=[]
    for i,j,phase in [(0,1,.2),(1,2,-.4),(2,3,.3),(3,0,.6)]:
        for s in range(2):edges.append((i,j,s,-.12*np.exp(1j*phase*(1 if s==0 else -1))))
    R=Region(list(range(n)),edges,U,beta);q=(2,1);tt=(beta/2,);D=math.sqrt(R.ztrue(q));A=R.query(q,tt,())/D
    g=R.cut[0][1];gd=tuple(x.conj().T for x in g);tn=(.10,.15,beta/2-.25);on=(g,gd)
    al=allocations(R,q,tn,on,D);fact=np.zeros_like(A)
    for qa,qb,oa,ob,w in al:
        x,y=R.children;fact+=w*np.kron(y.query(qb,tn,ob)/y.d(qb,tn,ob)[0],x.query(qa,tn,oa)/x.d(qa,tn,oa)[0])
    hs=[]
    for ch in R.children:
        H=np.zeros((4**ch.n,4**ch.n),complex)
        for cq in product(range(ch.n+1),repeat=2):H[np.ix_(ch.basis(cq),ch.basis(cq))]=ch.ham(cq)
        hs.append(H)
    H0=np.kron(hs[1],np.eye(4**R.k))+np.kron(np.eye(4**R.children[1].n),hs[0]);proj=np.zeros(4**n);proj[R.basis(q)]=1
    direct=expm(-tn[2]*H0)@kron(gd)@expm(-tn[1]*H0)@kron(g)@expm(-tn[0]*H0)@np.diag(proj)/D
    forced=float(np.linalg.norm(fact-direct));assert forced<1e-12
    results=[]
    for h,batches in [(2,12),(4,8),(6,4)]:
        err=[];tv=[];zs=[];sizes=[]
        for _ in range(batches):
            T=build(R,q,tt,(),h);a=T.dense();z=inner(T,T).real;zd=np.linalg.norm(a)**2
            stats['max_contraction_error']=max(stats['max_contraction_error'],abs(z-zd));assert abs(z-zd)<1e-10
            p=np.sum(abs(a)**2,axis=1)/zd;ref=np.sum(abs(A)**2,axis=1)
            err.append(np.linalg.norm(a-A)**2);tv.append(.5*np.abs(p-ref).sum());zs.append(z);sizes.append(T.size())
        results.append({'budget_per_node':h,'batches':batches,'mean_HS_error_squared':float(np.mean(err)),'mean_occupation_TV':float(np.mean(tv)),'mean_Z_ratio':float(np.mean(zs)),'max_tree_nodes':max(sizes)})
    dense=T.dense();p=np.sum(abs(dense)**2,axis=1);p/=p.sum();mass=inner(T,T).real;pinerr=0.
    for x in R.basis(q):pinerr=max(pinerr,abs(inner(T,T,[(x>>(2*i))&3 for i in range(n)]).real/mass-p[x]))
    assert pinerr<1e-10
    draws=[sample(T) for _ in range(12)];assert all(x in R.basis(q) for x in draws)
    # Bottom-up table regression with exact leaves, sampled two-site root.
    ch=R.children[0];terr=[];tables=[]
    for cq in product(range(ch.n+1),repeat=2):
        z0=sum(ch.children[0].z(a)*ch.children[1].z(sub(cq,a)) for a in product(range(2),repeat=2) if valid(sub(cq,a),1));t=build(ch,cq,tt,(),48,math.sqrt(z0),False);v=z0*inner(t,t).real;terr.append(abs(v/ch.ztrue(cq)-1));tables.append([list(cq),v,ch.ztrue(cq)])
    mx=0.;nodes=0
    def geo(shape):
        nonlocal mx,nodes
        n=math.prod(shape);nodes+=1
        if n==1:return
        k=int(np.argmax(shape));mx=max(mx,(n/shape[k])/n**(2/3));a=list(shape);b=list(shape);a[k]//=2;b[k]-=a[k];geo(a);geo(b)
    for shape in [(4,4,4),(3,5,7),(2,3,11),(8,8,8)]:geo(shape)
    assert mx<=1+1e-14
    r={'status':'PASS','seed':20261212,'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__,'ring':{'N':4,'sector':q,'beta':beta,'U':U,'Z_exact':D**2,'forced_charge_path_error':forced,'forced_allocations':len(al),'batches':results,'pinned_probability_max_abs_error':float(pinerr),'occupation_draws':draws},'sampled_two_site_table':tables,'sampled_table_max_relative_error':max(terr),'geometry_nodes':nodes,'max_area_to_volume_power':mx,**stats,'runtime_seconds':time.time()-start}
    out=Path(__file__).resolve().parent.parent/'results'/'verify_r22.json';out.parent.mkdir(exist_ok=True);out.write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
if __name__=='__main__':main()

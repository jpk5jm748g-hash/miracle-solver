"""R19 numerical checks and minor-spin importance/positive-marginal sampler.
Finite-size floating-point checks, not formal or interval verification.
"""
import json, math, itertools as it, platform
from functools import lru_cache
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, eigvalsh
from scipy.integrate import quad


def e_coeff(B,k):
    if k==0:return 1.+0j
    vals=np.linalg.eigvals(B); a=np.zeros(k+1,complex); a[0]=1
    for v in vals:
        a[1:] += v*a[:-1].copy()
    return a[k]


def car_sector(Ku,Kd,U,p,q):
    n=len(U); basis=[sum(1<<i for i in a)+sum(1<<(i+n) for i in b) for a in it.combinations(range(n),p) for b in it.combinations(range(n),q)]
    idx={s:i for i,s in enumerate(basis)}; A=np.zeros((len(basis),)*2,complex); V=np.zeros(len(basis))
    for j,s in enumerate(basis):
        V[j]=sum(U[i] for i in range(n) if s>>i&1 and s>>(i+n)&1)
        for offset,K in [(0,Ku),(n,Kd)]:
            for y in range(n):
                b=y+offset
                if not(s>>b&1): continue
                A[j,j]+=K[y,y]
                for x in range(n):
                    a=x+offset
                    if a==b or s>>a&1:continue
                    lo,hi=sorted((a,b)); mask=((1<<(hi-lo-1))-1)<<(lo+1)
                    A[idx[s^(1<<a)^(1<<b)],j]+=(-1)**((s&mask).bit_count())*K[x,y]
    return A,V,basis

class Model:
    def __init__(self,Ku,Kd,U,p,q,beta,M):
        self.n=n=len(U); self.p=p; self.q=q; self.M=M; self.beta=beta; self.U=U; self.rng=np.random.default_rng(1900+n*100+p*10+q+M)
        self.Eu=expm(-beta/M*Ku); self.Ed=expm(-beta/M*Kd)
        Kb=-np.abs(Kd); np.fill_diagonal(Kb,Kd.diagonal().real)
        self.G=expm(-beta/M*Kb)
        self.Gp=[np.eye(n)]
        for i in range(q*M):self.Gp.append(self.G@self.Gp[-1])
        self.t=np.array([0.]+[np.trace(self.Gp[l*M]) for l in range(1,q+1)])
        self.B=np.ones(q+1)
        for k in range(1,q+1): self.B[k]=sum(self.t[l]*self.B[k-l] for l in range(1,k+1))/k
        self.zup=float(e_coeff(expm(-beta*Ku),p).real); self.zdown=float(e_coeff(expm(-beta*Kd),q).real)
        self.mu_min=math.exp(-beta*q*max(U))*self.zdown/self.B[q]
        self.A,self.V,self.basis=car_sector(Ku,Kd,U,p,q)
        R=expm(-beta/M*self.A); d=np.exp(-beta/(2*M)*self.V)
        self.S=d[:,None]*R*d[None,:]
        self.Sm=np.linalg.matrix_power(self.S,M)
        self.exact=float(np.trace(self.Sm).real)
        self.exact_ct=float(np.exp(-beta*eigvalsh(self.A+np.diag(self.V))).sum())
        self.sets=list(it.combinations(range(n),q)); self.setidx={s:i for i,s in enumerate(self.sets)}
        self.phys=np.zeros(len(self.sets))
        for b,diag in zip(self.basis,np.diag(self.Sm).real):self.phys[self.setidx[tuple(i for i in range(n) if b>>(n+i)&1)]]+=diag/self.exact
        self.norm=self.B[q]*self.zup
    def pick(self,w):
        w=np.maximum(np.asarray(w,float),0); return self.rng.choice(len(w),p=w/w.sum())
    def bridge(self,x,y,L):
        out=[x]
        for step in range(L):
            x=self.pick(self.G[:,x]*self.Gp[L-step-1][y,:]);out.append(x)
        assert out[-1]==y
        return np.array(out)
    def guide(self):
        rem=list(range(self.q)); paths=np.zeros((self.q,self.M+1),int); perm=list(range(self.q))
        while rem:
            k=len(rem); l=1+self.pick([self.t[j]*self.B[k-j] for j in range(1,k+1)])
            cycle=[rem.pop(0)]
            for _ in range(l-1): cycle.append(rem.pop(self.rng.integers(len(rem))))
            start=self.pick(np.diag(self.Gp[l*self.M])); path=self.bridge(start,start,l*self.M)
            for j,i in enumerate(cycle):
                paths[i]=path[j*self.M:(j+1)*self.M+1];perm[i]=cycle[(j+1)%l]
        return paths,perm
    def conditional(self,starts):
        q=self.q; G=self.Gp[self.M]; w=G[np.ix_(starts,starts)]
        @lru_cache(None)
        def dp(mask):
            k=mask.bit_count()
            if k==q:return 1.
            return sum(w[j,k]*dp(mask|1<<j) for j in range(q) if not(mask>>j&1))
        perm=[];mask=0
        for k in range(q):
            j=self.pick([w[j,k]*dp(mask|1<<j) if not(mask>>j&1) else 0 for j in range(q)])
            perm.append(j);mask|=1<<j
        return np.array([self.bridge(starts[i],starts[j],self.M) for i,j in enumerate(perm)]),perm
    def value(self,paths,perm):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(len(perm)) for j in range(i+1,len(perm)))
        B=np.eye(self.n,dtype=complex); phase=complex(sign)
        for l in range(self.M):
            a,b=paths[:,l],paths[:,l+1]
            phase*=np.prod(self.Ed[b,a]/self.G[b,a]); occ=np.bincount(a,minlength=self.n)
            B=self.Eu@(np.exp(-self.beta/self.M*self.U*occ)[:,None]*B)
        val=phase*e_coeff(B,self.p)/self.zup
        assert abs(val)<=1+1e-9
        return val
    def exact_paths(self):
        # Independent explicit sum over labelled time-cut trajectories (small cases only).
        tot=0j; masses=np.zeros(len(self.sets),complex); guide=0.
        for perm in it.permutations(range(self.q)):
            for coords in it.product(range(self.n),repeat=self.q*self.M):
                start=np.array(coords).reshape(self.M,self.q).T
                paths=np.column_stack([start,start[:,0][list(perm)]])
                prob=np.prod(self.G[paths[:,1:],paths[:,:-1]])/math.factorial(self.q)/self.B[self.q]
                v=prob*self.value(paths,perm);tot+=v;guide+=prob
                s=tuple(sorted(start[:,0]));
                if len(set(s))==self.q:masses[self.setidx[s]]+=v
        return abs(tot*self.norm-self.exact)/self.exact,float(np.max(abs(masses/tot-self.phys))),guide,abs(tot.imag)


def ring(n,scale,phase):
    K=np.diag(np.linspace(-.21,.17,n)).astype(complex)
    for x in range(n):
        y=(x+1)%n
        K[y,x]=-scale*np.exp(1j*(phase+.1*x));K[x,y]=K[y,x].conjugate()
    return K


def run():
    cases=[]
    for n,p,q,M in [(4,3,1,1),(4,3,1,3),(3,2,2,2),(3,2,1,5)]:
        a=Model(ring(n,.61,.23),ring(n,.39,-.27),np.linspace(1.9,5.1,n),p,q,.8,M)
        er,pe,gn,im=a.exact_paths(); assert er<2e-12 and pe<2e-12 and abs(gn-1)<2e-12
        cases.append(dict(n=n,p=p,q=q,M=M,Z=a.exact,Z_continuous=a.exact_ct,relative_error=er,minority_marginal_max_error=pe,guide_norm=gn,imaginary_residual=im,mean_lower=a.mu_min,actual_mean=a.exact/a.norm))
    a=Model(ring(4,.61,.23),ring(4,.39,-.27),np.linspace(1.9,5.1,4),3,1,.8,5)
    vals=np.array([a.value(*a.guide()) for _ in range(12000)])
    mean=vals.real.mean(); se=vals.real.std(ddof=1)/np.sqrt(len(vals)); true=a.exact/a.norm
    # Positive marginal rejection: use independent inner conditional estimates for every proposal.
    counts=np.zeros(len(a.sets),int); proposals=0; h=12
    while counts.sum()<2500:
        paths,_=a.guide();starts=tuple(paths[:,0]);proposals+=1
        if len(set(starts))!=a.q:continue
        w=np.clip(np.mean([a.value(*a.conditional(starts)).real for _ in range(h)]),0,1)
        if a.rng.random()<w:counts[a.setidx[tuple(sorted(starts))]]+=1
    mc=dict(draws=len(vals),mean=mean,standard_error=se,exact_mean=true,relative_Z_error=abs(mean-true)/true,max_modulus=float(abs(vals).max()),negative_real_count=int((vals.real<0).sum()),positive_marginal_samples=int(counts.sum()),proposals=proposals,inner_samples=h,empirical_TV=float(.5*abs(counts/counts.sum()-a.phys).sum()),true_marginal=a.phys.tolist(),sample_marginal=(counts/counts.sum()).tolist())
    # Two-dimensional toroidal 4-cycle and true 3D 2x2x2 T^3; only q=1, p=4 to keep ED small.
    n=8; p=4;q=1; beta=.55;M=3
    K=[]
    for sp in (0,1):
        H=np.diag(np.linspace(-.1,.1,n)).astype(complex)
        for x in range(n):
            for ax in range(3):
                y=x^(1<<ax)
                if x<y:
                    v=-.13*(1+ax*.2)*np.exp(1j*((-1)**sp*(.13+.1*x+.2*ax)))
                    H[y,x]=v;H[x,y]=v.conjugate()
        K.append(H)
    b=Model(*K,np.linspace(4,8,n),p,q,beta,M);er,pe,gn,im=b.exact_paths();assert er<2e-12 and pe<2e-12
    three=dict(n=n,p=p,q=q,M=M,Z=b.exact,relative_error=er,minority_marginal_max_error=pe)
    # R18 inner-oracle probe reduction, finite difference and integrated CDF.
    # Target sector is an arbitrary two-particle CAR block; product fixed probe sectors.
    A,V,_=car_sector(ring(3,.31,.4),ring(3,.25,-.2),np.array([2.,4.,6.]),2,1)
    D=np.diag(A.diagonal()+V); T=A-np.diag(A.diagonal()); beta=.73;s=.5;u=.37
    def z(s):return np.exp(-beta*eigvalsh(D+s*T)).sum()
    def fk(s,u):
        H=D+s*T;E=expm(-beta*(1-u)*H/2)@T@expm(-beta*u*H/2)
        return float(np.linalg.norm(E,'fro')**2)
    Z=z(s); H=D+s*T; tmean=np.trace(T@expm(-beta*H)).real/Z; h=2/beta
    P=np.array([[0.,h],[h,0.]]); zp=2*np.cosh(beta*s*h); aa=-h*np.tanh(beta*s*h); c=h*h
    # Independent product-space exponential, 2 probe copies (not just evaluating the identity).
    fm=[]; f=fk(s,u)
    for m in range(3):
        Hm=H.copy(); Tm=T.copy()
        for _ in range(m):
            Hm=np.kron(Hm,np.eye(2))+np.kron(np.eye(len(Hm)),s*P)
            Tm=np.kron(Tm,np.eye(2))+np.kron(np.eye(len(Tm)),P)
        X=expm(-beta*(1-u)*Hm/2)@Tm@expm(-beta*u*Hm/2)
        direct=np.linalg.norm(X,'fro')**2/zp**m
        expected=f+2*m*aa*tmean*Z+Z*(m*c+m*(m-1)*aa*aa)
        assert abs(direct-expected)<1e-9*expected
        fm.append(direct)
    zrec=(fm[2]-2*fm[1]+fm[0])/(2*aa*aa)
    assert abs(zrec-Z)/Z<1e-12
    def dz(s):return -beta*np.trace(T@expm(-beta*(D+s*T))).real
    # Integrate Z''(s) via a Gauss quadrature in u, CDF integration by parts.
    nodes,weights=np.polynomial.legendre.leggauss(8); us=(nodes+1)/2; weights=weights/2
    def d2(s):return beta**2*sum(w*fk(s,u) for w,u in zip(weights,us))
    cdferrs=[]
    for r in [.1,.45,.9,1.]:
        exact=(z(r)+(1-r)*dz(r))/z(1)
        integral=(z(0)+quad(lambda t:(1-t)*d2(t),0,r,epsabs=1e-10)[0])/z(1)
        cdferrs.append(abs(exact-integral))
    assert max(cdferrs)<1e-10
    # Simple finite-difference normalized density comparison and bound.
    B=beta*np.linalg.norm(T,2); h0=1e-3
    approx=(z(s+h0)-2*z(s)+z(s-h0))/(h0*h0*z(1)); exact=d2(s)/z(1)
    fd_bound=B**4*h0**2*np.exp(B*h0)/12
    assert abs(approx-exact)<=fd_bound+1e-8
    reduction=dict(probe_partition_relative_error=abs(zrec-Z)/Z,cdf_max_error=max(cdferrs),finite_difference_error=abs(approx-exact),finite_difference_bound=fd_bound)
    return dict(status='PASS',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,path_enumerations=cases,three_dimensional=three,monte_carlo=mc,interpolation=reduction)

if __name__=='__main__':
    r=run(); print(json.dumps(r,indent=2)); Path(__file__).with_name('r19_results.json').write_text(json.dumps(r,indent=2)+'\n')

"""R14 independent checks and atomic-pivot algorithms (ideal-arithmetic model).
Run from archive root: OPENBLAS_NUM_THREADS=1 python code/verify_r14.py
The rational sign tests are exact; all CAR/Monte Carlo checks use floating point.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import numpy as np
import sympy as sp
from scipy.linalg import expm, eigvalsh
from scipy.special import logsumexp
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(141127)


def sign_witness():
    # Exact rational E on C4, and rational fugacity comparisons arbitrarily near 1.
    E=sp.Matrix([[25,15,9,15],[15,25,15,9],[9,15,25,15],[15,9,15,25]])/16
    sets=[(0,2),(1,2),(1,3),(2,3)]
    P=sp.eye(4)
    for S in sets:
        P=E*sp.diag(*[4 if x in S else sp.Rational(1,4) for x in range(4)])*P
    x=sp.symbols('x'); f=sp.Poly((sp.eye(4)+x*P).det(),x)
    assert f.eval(1)==-sp.Rational(77360917141889,4294967296)
    roots=[(a,b) for ((a,b),m) in f.intervals(eps=sp.Rational(1,10**40)) if a>0 and m%2]
    assert len(roots)>=2
    lo,hi=roots[0]; nxt=roots[1][0]; checks=[]
    for z in [sp.Rational(1,100),sp.Rational(99,100),sp.Rational(999999,1000000),sp.Rational(1000001,1000000),sp.Rational(2),sp.Rational(100)]:
        zz=max(z,1/z); y=(hi+min(nxt,zz**2*lo))/2
        assert hi<y<min(nxt,zz**2*lo) and f.eval(y)<0 and f.eval(y/zz**2)>0
        a=y/zz
        assert f.eval(z*a)*f.eval(a/z)<0
        checks.append({'z':str(z),'negative_product':True,'up_sign':int(sp.sign(f.eval(z*a))),'ph_sign':int(sp.sign(f.eval(a/z)))})
    u,v=sp.symbols('u v',positive=True)
    X=sp.Matrix([[1,u,u*v,v],[u,1,v,u*v],[u*v,v,1,u],[v,u*v,u,1]])
    minors=[sp.factor(X.extract(sets[(i+1)%4],sets[i]).det()) for i in range(4)]
    assert sp.factor(sp.prod(minors)+u**2*v**2*(1-u**2)**2*(1-v**2)**2)==0
    # Full 3D tensor-product kinetic transfers, arbitrary anisotropy and slice widths.
    checks3=[]
    for L, t, tau in [((4,4,4),(.1,.2,.3),.03),((4,6,4),(.7,1.2,.4),.4),((6,4,4),(2.,.3,1.5),1.1)]:
        e=[]
        for l,j in zip(L,t):
            A=np.zeros((l,l))
            for a in range(l): A[a,(a+1)%l]=A[(a+1)%l,a]=1
            e.append(expm(tau*j*A))
        K=np.kron(np.kron(e[0],e[1]),e[2]); inds=[0,L[1]*L[2],(L[1]+1)*L[2],L[2]]; E4=K[np.ix_(inds,inds)]
        vals=[np.linalg.det(E4[np.ix_(sets[(i+1)%4],sets[i])]) for i in range(4)]
        assert np.prod(vals)<0
        checks3.append({'L':L,'t':t,'tau':tau,'minor_signs':np.sign(vals).astype(int).tolist(),'product':float(np.prod(vals))})
    return {'rational_det_at_one':str(f.eval(1)),'fugacity_tests':checks,'symbolic_minors':[str(m) for m in minors],'torus_tests':checks3}


def hop(a,i,j):
    if not (a>>j)&1 or (a>>i)&1: return None
    b=a^(1<<j); s=(-1)**((a&((1<<j)-1)).bit_count()+(b&((1<<i)-1)).bit_count())
    return b|(1<<i),s


def occupations(n):
    return np.array([[(a>>i)&1 for i in range(2*n)] for a in range(1<<(2*n))])


def model(n,U,t,beta,conjugate=False):
    K=np.zeros((n,n),complex)
    for i in range(n):
        j=(i+1)%n; K[i,j]+=-t*np.exp(1j*.41*(i+1));K[j,i]=K[i,j].conjugate()
    Kd=K.conj() if conjugate else K*np.exp(0j)
    v=rng.uniform(-.25,.25,(2,n)); occ=occupations(n); up,dn=occ[:,:n],occ[:,n:]
    V=((up-.5)*(dn-.5))@U+up@v[0]+dn@v[1]
    b=(up+dn*np.where(U>0,-1,1)+np.where(U>0,0,-1))*np.sqrt(abs(U))
    V0=V+.5*np.sum(b*b,axis=1); coeff=[]; T=np.zeros((len(occ),len(occ)),complex)
    for spin,mat in enumerate((K,Kd)):
        for i,j in zip(*np.nonzero(mat)):
            val=mat[i,j]; ii=i+spin*n;jj=j+spin*n; coeff.append((ii,jj,val))
            for a in range(len(occ)):
                h=hop(a,ii,jj)
                if h: T[h[0],a]+=h[1]*val
    assert np.max(abs(T-T.conj().T))<1e-12
    return K,Kd,v,V,V0,b,coeff,T,up,dn

class AtomicPivot:
    """Grand canonical continuous-time signed pivot estimator; O(N+m N) per sample.
    No Fock enumeration is used in sample().  The verifier uses CAR separately.
    """
    def __init__(self,K,Kd,U,v,beta):
        self.n=len(U); self.U=np.array(U); self.v=np.array(v);self.beta=beta
        self.labels=[(i+s*self.n,j+s*self.n,complex(A[i,j])) for s,A in enumerate((K,Kd)) for i,j in zip(*np.nonzero(A)) if i!=j]
        self.A=sum(abs(c) for _,_,c in self.labels);self.B=beta*self.A
        self.lp=np.array([abs(c)/self.A for _,_,c in self.labels]) if self.A else []
        self.local=np.array([[(a-.5)*(b-.5)*U[x]+v[0,x]*a+v[1,x]*b for a,b in [(0,0),(1,0),(0,1),(1,1)]] for x in range(self.n)])
        self.logZ0=float(np.sum(logsumexp(-beta*self.local,axis=1)))
        self.probs=np.exp(-beta*self.local-logsumexp(-beta*self.local,axis=1)[:,None])
    def energy(self,a): return sum(self.local[x,((a>>x)&1)+2*((a>>(x+self.n))&1)] for x in range(self.n))
    def draw_state(self):
        a=0
        for x,p in enumerate(self.probs):
            s=int(rng.choice(4,p=p));a|=(s&1)<<x;a|=(s>>1)<<(x+self.n)
        return a
    def sample(self):
        m=rng.poisson(self.B); a=self.draw_state()
        if m==0:return math.exp(self.B)
        # Rotating a uniform circular list around a uniform pivot produces the
        # length-biased gap containing the pivot, rather than a uniform gap.
        times=np.sort(rng.uniform(0,self.beta,m)); pivot=rng.uniform(0,self.beta)
        labs=rng.choice(len(self.labels),size=m,p=self.lp); j=int(np.searchsorted(times,pivot));
        start=a;phase=1+0j; last=pivot; energies=[]; lengths=[]
        for k in range(m):
            idx=(j+k)%m;tt=times[idx]+(self.beta if idx<j else 0)
            # j==m: all indices precede pivot.
            energies.append(self.energy(a)); lengths.append(tt-last);last=tt
            i,l,c=self.labels[labs[idx]];h=hop(a,i,l)
            if h is None:return 0j
            a,sgn=h;phase*=(-c/abs(c))*sgn
        if a!=start:return 0j
        energies.append(self.energy(a));lengths.append(pivot+self.beta-last)
        energies=np.array(energies);weights=np.array(lengths)/self.beta
        # AM-GM acceptance ratio in stable logarithms.
        active=weights>0
        lr=-self.beta*np.dot(weights,energies)-logsumexp(-self.beta*energies[active]+np.log(weights[active]))
        return math.exp(self.B+min(0.,lr))*phase


def poisson_checks():
    rows=[]
    for U,t,beta in [(np.array([8.,9.,7.]),.045,.75),(np.array([-7.,8.,10.]),.12,.55)]:
        n=len(U);K,Kd,v,V,V0,b,coeff,T,up,dn=model(n,U,t,beta)
        alg=AtomicPivot(K,Kd,U,v,beta);exact=np.exp(logsumexp(-beta*eigvalsh(T+np.diag(V)))-alg.logZ0)
        vals=np.array([alg.sample() for _ in range(18000)]);mean=vals.real.mean();se=vals.real.std(ddof=1)/np.sqrt(len(vals))
        assert abs(mean-exact)<6*se+1e-10 and np.max(abs(vals))<=np.exp(alg.B)*(1+1e-12)
        rows.append(dict(beta=beta,U=U.tolist(),B=alg.B,samples=len(vals),exact=float(exact),estimate=float(mean),se=float(se),imag_mean=float(vals.imag.mean()),bound=float(np.exp(alg.B))))
    return rows


class AtomicHS:
    """Grand canonical spin-conjugate attractive example, exact atomic reference q.
    Density ratio from N x N determinants; no Fock enumeration in proposal/ratio.
    """
    def __init__(self,K,U,v,beta,M):
        assert np.all(U<0);self.n=len(U);self.beta=beta;self.M=M;self.tau=beta/M;self.U=abs(U);self.v=v
        self.E=expm(-self.tau*K);self.Ed=self.E.conj();self.st=np.array([[0,0],[1,0],[0,1],[1,1]])
        self.V=-(self.st[:,0]-.5)[None,:]*(self.st[:,1]-.5)[None,:]*self.U[:,None]+v[:,None]*self.st.sum(1)
        self.logw=-beta*self.V;self.logZ0=float(np.sum(logsumexp(self.logw,axis=1)));self.prob=np.exp(self.logw-logsumexp(self.logw,axis=1)[:,None]);self.b=(self.st.sum(1)-1)[None,:]*np.sqrt(self.U[:,None])
    def proposal(self):
        a=np.array([rng.choice(4,p=p) for p in self.prob]);return rng.normal(size=(self.M,self.n))+np.sqrt(self.tau)*self.b[np.arange(self.n),a][None,:]
    def ratio(self,phi):
        x=np.sqrt(self.tau*self.U)[None,:]*phi; T=np.eye(self.n,dtype=complex)
        for row in x:T=(self.E*np.exp(-self.tau*self.v+row)[None,:])@T
        f=2*np.linalg.slogdet(np.eye(self.n)+T)[1]-self.beta*np.sum(self.U)/4-np.sum(x)
        mu=np.sqrt(self.tau)*phi.sum(0)[:,None]*self.b-.5*self.beta*self.b**2
        g=float(np.sum(logsumexp(self.logw+mu,axis=1)))
        return float(np.exp(f-g))


def atomic_hs_checks():
    rows=[];n=3;beta=.5;U=np.array([-4.,-5.,-6.]);t=.035
    K,_,_,_,_,_,_,_,_,_=model(n,U,t,beta,True);v=np.array([.11,-.17,.02])
    # Independent signed CAR from explicit bit operations.
    occ=occupations(n);up,dn=occ[:,:n],occ[:,n:];V=((up-.5)*(dn-.5))@U+(up+dn)@v
    T=np.zeros((len(occ),len(occ)),complex)
    for spin,A in enumerate((K,K.conj())):
        for i,j in zip(*np.nonzero(A)):
            for a in range(len(occ)):
                h=hop(a,i+spin*n,j+spin*n)
                if h:T[h[0],a]+=A[i,j]*h[1]
    B=beta*2*np.sum(abs(K));bound_log=2*B*np.exp(4*beta*max(abs(U)))
    for M in (1,3,8):
        alg=AtomicHS(K,U,v,beta,M);D=np.exp(-beta*V/(2*M));S=(D[:,None]*expm(-beta*T/M))*D[None,:];Z=float(np.sum(eigvalsh(S)**M));target=Z/np.exp(alg.logZ0)
        vals=np.array([alg.ratio(alg.proposal()) for _ in range(3500)]);mean=float(vals.mean());se=float(vals.std(ddof=1)/np.sqrt(len(vals)))
        assert abs(mean-target)<6*se+1e-10 and np.log(np.mean(vals**2))<=bound_log+1e-12
        # An executable initialized independence-MH run using the same density.
        phi=alg.proposal();w=alg.ratio(phi);accepted=0
        for _ in range(1000):
            nxt=alg.proposal();nw=alg.ratio(nxt)
            if rng.random()<min(1.,nw/w):phi,w=nxt,nw;accepted+=1
        rows.append(dict(M=M,exact_ratio=float(target),sample_mean=mean,se=se,relative_second=float(np.mean(vals**2)/target**2),log_second_bound=float(bound_log+2*B),mh_acceptance=accepted/1000))
    return rows


def atomic_noise():
    rows=[]
    for N in [1,4,16,64,128]:
        u=2.;ratio_log=N*(np.logaddexp(0,u)-np.logaddexp(0,u/2))
        rows.append(dict(N=N,betaU=u,log_ratio=float(ratio_log),log10_ratio=float(ratio_log/np.log(10))))
    # Fixed-sector lower bound: use particle-hole paired occupations at half filling.
    N=8; p=N//2; a=np.array([z for z in range(1<<N) if z.bit_count()==p]);m=np.array([(int(x)^int(y)).bit_count() for x in a for y in a]);r=math.exp(logsumexp(2*m)-logsumexp(m))
    return {'grand_canonical':rows,'canonical_N8_half_filled_ratio':r}

if __name__=='__main__':
    out={'sign':sign_witness(),'poisson':poisson_checks(),'atomic_hs':atomic_hs_checks(),'noise':atomic_noise()}
    (ROOT/'results'/'verify_r14.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));print('PASS R14')

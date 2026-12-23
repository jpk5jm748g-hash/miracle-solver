"""Floating-point prototype of R18 two-cut exchange sampling.
No exponential state enumeration is used by the update. The optional 2-site
validation enumerates states only to compare empirical results. This is not
an implementation of certified rational finite-bit error control or of an
all-slice sampler. One chain's draws are correlated.
"""
import itertools as it, json, numpy as np
from scipy.linalg import expm

class TwoCutExchange:
    def __init__(self, Ku, Kd, U, beta, seed=18):
        self.n=len(U); self.tau=beta/2; self.U=np.array(U,dtype=float)
        self.q=np.exp(-self.tau*self.U); self.qmin=float(min(self.q))
        if self.qmin<=0: raise ValueError('floating-point penalty underflow')
        self.pen=np.tile(self.q,2); self.logz=np.r_[-np.log(self.q),np.zeros(self.n)]
        self.A=[np.c_[np.eye(self.n),expm(-self.tau*K)] for K in (Ku,Kd)]
        self.rng=np.random.default_rng(seed)
        self.state=[tuple(range(self.n)),tuple(range(self.n))]
    def logbare(self, spin, B):
        sg,ld=np.linalg.slogdet(self.A[spin][:,B]); return 2*ld+self.logz[list(B)].sum() if sg!=0 else -np.inf
    def step(self):
        # Uniformized exchange generator with rate 4N/qmin; holding probability >= 1/2.
        spin=int(self.rng.integers(2)); B=self.state[spin]; C=self.state[1-spin]; u=B[int(self.rng.integers(self.n))]
        accept=self.qmin/(2*(self.pen[u] if u in C else 1.0))
        if self.rng.random()>=accept:return
        R=set(B)-{u}; choices=[tuple(sorted(R|{v})) for v in range(2*self.n) if v not in R]
        lw=np.array([self.logbare(spin,X) for X in choices]); w=np.exp(lw-max(lw)); w/=w.sum()
        self.state[spin]=choices[int(self.rng.choice(len(choices),p=w))]
    def gaussian(self):
        n=self.n; occ=np.zeros((2,2,n)) # spin, cut, site
        for s,B in enumerate(self.state):
            for x in range(n):
                occ[s,0,x]=x not in B; occ[s,1,x]=(x+n) in B
        return self.rng.normal(size=(2,n))+np.sqrt(self.tau*self.U)*(occ[0]-occ[1])
    def logweight(self, pair):
        B,C=pair
        return self.logbare(0,B)+self.logbare(1,C)+np.log(self.pen[list(set(B)&set(C))]).sum()

if __name__=='__main__':
    Ku=np.array([[-.4,-.8+.25j],[-.8-.25j,.2]])
    Kd=np.array([[.6,-.55-.1j],[-.55+.1j,-.15]])
    m=TwoCutExchange(Ku,Kd,[7.,9.],1.2,20261201)
    bases=list(it.combinations(range(4),2)); states=list(it.product(bases,repeat=2)); ix={s:i for i,s in enumerate(states)}
    lw=np.array([m.logweight(s) for s in states]); prob=np.exp(lw-max(lw)); prob/=prob.sum()
    # exact conditional field means from the finite positive occupation mixture
    means=[]
    for pair in states:
        occ=np.zeros((2,2,2))
        for spin,B in enumerate(pair):
            for x in range(2):occ[spin,0,x]=x not in B; occ[spin,1,x]=x+2 in B
        means.append(np.sqrt(m.tau*m.U)*(occ[0]-occ[1]))
    truth=np.sum(prob[:,None,None]*np.array(means),axis=0)
    burn=20000; draws=12000; thin=50
    for _ in range(burn):m.step()
    counts=np.zeros(len(states)); field=np.zeros((2,2))
    for _ in range(draws):
        for _ in range(thin):m.step()
        counts[ix[tuple(m.state)]]+=1; field+=m.gaussian()
    print(json.dumps(dict(backend='local floating-point exchange chain',seed=20261201,burn_in=burn,draws=draws,thin=thin,total_updates=burn+draws*thin,empirical_TV=float(.5*np.abs(counts/draws-prob).sum()),field_mean=(field/draws).tolist(),exact_field_mean=truth.tolist(),note='Correlated finite run; empirical TV and field deviations are not certified errors.'),indent=2))

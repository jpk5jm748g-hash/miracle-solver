"""Reproducible synthetic checks. All energies angular frequencies, hbar=1.
No experimental shots or interval-arithmetic claims. Run from any directory.
"""
from pathlib import Path
import csv, json, math, platform
import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import linprog
from scipy.sparse.linalg import expm_multiply
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)
I=np.eye(2,dtype=complex); X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]],complex); Z=np.diag([1,-1]).astype(complex)
PAULI={'I':I,'X':X,'Y':Y,'Z':Z}
def op(word):
    a=np.ones((1,1),complex)
    for s in word:a=np.kron(a,PAULI[s])
    return a
def word(n,items):
    w=['I']*n
    for i,s in items:w[i]=s
    return ''.join(w)
def support(w):return [i for i,x in enumerate(w) if x!='I']
def ham(words,h):return sum((v*op(w) for w,v in zip(words,h)),start=np.zeros((2**len(words[0]),)*2,complex))
def uni(H,t):
    e,v=eigh(H); return (v*np.exp(-1j*t*e))@v.conj().T
def write_csv(name,rows):
    with (DATA/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
def probes(words):
    n=len(words[0]); pairs=[]
    for w in words:
        i=support(w)[0]; a=op(word(n,[(i,{'X':'Y','Y':'Z','Z':'X'}[w[i]])])); q=1j*op(w)@a
        pairs.append((a,q))
    return pairs
def response(words,theta,t,pairs):
    U=uni(ham(words,theta),t); D=U.shape[0]
    return np.array([np.trace(q@U.conj().T@a@U).real/D for a,q in pairs])
def learn():
    n=4; words=[word(n,[(i,'X')]) for i in range(n)]+[word(n,[(i,'Z'),(i+1,'Z')]) for i in range(n-1)]
    truth=np.array([.19,-.16,.11,.21,.20,-.18,.14]); target=np.array([.18,-.15,.10,.20,.19,-.17,.13]); p=len(words)
    B=.25; d=max(sum(i in support(w) for w in words) for i in range(n)); k=2; J=d*B; t=.01; x=2*k*J*t
    L=k*d*((1-x)**-2-1); assert L<1
    pairs=probes(words); f=response(words,truth,t,pairs)
    der=response(words,truth,1e-6,pairs)/(2e-6); assert np.max(abs(der-truth))<1e-8
    shots=20_000_000; alpha=.01; rng=np.random.default_rng(261126)
    # Independent coefficient-specific experiments; aggregate +/-1 outcomes exactly
    # from the signed product-preparation outcome distribution. No shared-shot claim.
    pos=rng.binomial(shots,(1+f)/2); measured=2*pos/shots-1; y=measured/(2*t)
    rad=math.sqrt(2*math.log(2*p/alpha)/shots)/(2*t)
    h=np.zeros(p); residuals=[]
    for it in range(60):
        R=response(words,h,t,pairs)/(2*t)-h
        nxt=np.clip(y-R,-B,B); residuals.append(float(max(abs(nxt-h)))); h=nxt
    fixed=np.clip(y-(response(words,h,t,pairs)/(2*t)-h),-B,B)
    fp=float(max(abs(h-fixed))); radius=(rad+fp)/(1-L)
    err=abs(h-truth); assert max(err)<=radius
    rows=[dict(pauli=w,target=a,synthetic_truth=b,exact_signed_mean=c,positive_count=int(s),shots=shots,measured_signed_mean=m,estimate=z,abs_error=e,confidence_radius=radius) for w,a,b,c,s,m,z,e in zip(words,target,truth,f,pos,measured,h,err)]
    write_csv('learning.csv',rows)
    # Independent target-vs-device trajectories. Only h, target and the confidence
    # radius enter the certificate; synthetic truth enters the test oracle alone.
    H0=ham(words,target); Hd=ham(words,truth); psi=np.zeros(2**n,complex);psi[0]=1
    rr=abs(h-target)+radius; results=[]
    for tt in [.02,.05,.1,.2,.4,.8,1.2]:
        a=uni(H0,tt)@psi;b=uni(Hd,tt)@psi
        for label,ss in [('Z0',[0]),('Z0Z1',[0,1])]:
            O=op(word(n,[(j,'Z') for j in ss])); diff=float(abs(np.vdot(a,O@a)-np.vdot(b,O@b)))
            local,glob,_=ledger(n,words,target,rr,ss,tt)
            assert diff<=min(local,glob)+1e-12
            results.append(dict(time=tt,observable=label,synthetic_true_error=diff,LR_confidence_bound=local,global_confidence_bound=glob,certificate=min(local,glob),confidence=1-alpha))
    write_csv('end_to_end.csv',results)
    out=dict(n=n,p=p,k=k,d=d,J=J,t=t,L=L,shots_per_coefficient=shots,total_independent_shots=p*shots,alpha=alpha,stat_radius_in_coefficient_units=rad,fixed_point_residual=fp,confidence_radius=radius,max_error=float(max(err)),max_derivative_identity_error=float(max(abs(der-truth))))
    return out

def graph(kind):
    if kind=='T3':
        coords=[(x,y,z) for x in range(2) for y in range(2) for z in range(2)]; E=set()
        for i,c in enumerate(coords):
            for a in range(3):
                b=list(c); b[a]=(b[a]+1)%2; j=coords.index(tuple(b)); E.add(tuple(sorted((i,j))))
        return len(coords),sorted(E)
    if kind=='Mobius':
        L=3; E=set()
        for x in range(L):
            E.add((2*x,2*x+1))
            for y in range(2): E.add(tuple(sorted((2*x+y,2*(x+1)+y if x+1<L else 1-y))))
        return 2*L,sorted(E)
    if kind=='SolidTorus':
        # S1 (three sites) times a disk graph (three vertices of a filled triangle).
        # Graph alone is the 1-skeleton; the disk faces specify the geometry.
        E=set()
        for x in range(3):
            for y in range(3):
                E.add(tuple(sorted((3*x+y,3*((x+1)%3)+y))))
                E.add(tuple(sorted((3*x+y,3*x+(y+1)%3))))
        return 9,sorted(E)
    raise ValueError(kind)
def ledger(n,words,h,r,Xsites,t):
    K=np.zeros((n,n)); e=np.zeros(n)
    for w,a,b in zip(words,h,r):
        s=support(w); K[np.ix_(s,s)]+=2*abs(a);e[s]+=b
    # Integral exp(sK)e via augmented matrix; valid even if K singular.
    aug=np.zeros((n+1,n+1));aug[:n,:n]=K;aug[:n,n]=e
    integ=expm(t*aug)[:n,n]
    return min(2.,2*sum(integ[i] for i in Xsites)),min(2.,2*t*sum(r)),K

def geometries():
    rng=np.random.default_rng(903); rows=[]
    for kind in ['T3','Mobius','SolidTorus']:
        n,E=graph(kind); words=[word(n,[(i,'X')]) for i in range(n)]+[word(n,[(i,'Z'),(j,'Z')]) for i,j in E]; p=len(words)
        h=np.r_[np.full(n,.17),np.full(len(E),.13)]; delta=rng.uniform(-.012,.012,p)
        H=ham(words,h); G=ham(words,h+delta); psi=np.zeros(2**n,complex); psi[0]=1
        # Two independent state trajectories through sparse exponential multiplication.
        from scipy.sparse import csr_matrix
        H=csr_matrix(H);G=csr_matrix(G)
        # diagonal Z observables computed directly from bits
        labels=np.arange(2**n); local=1-2*((labels>>(n-1))&1); corr=local*(1-2*((labels>>(n-2))&1))
        for t in [.05,.15,.30,.60,1.0]:
            a=expm_multiply(-1j*t*H,psi); b=expm_multiply(-1j*t*G,psi)
            for obs,s,diag in [('Z0',[0],local),('Z0Z1',[0,1],corr)]:
                diff=float(abs(np.dot(diag,abs(a)**2-abs(b)**2))); bound,glob,_=ledger(n,words,h,abs(delta),s,t)
                assert diff<=min(bound,glob)+1e-12
                rows.append(dict(geometry=kind,n=n,edges=len(E),time=t,observable=obs,actual_error=diff,LR_bound=bound,global_bound=glob))
    write_csv('geometry_ledger.csv',rows); return rows
if __name__=='__main__':
    import scipy
    result={'provenance':'synthetic numerical data, not hardware measurements','numpy':np.__version__,'scipy':scipy.__version__,'python':platform.python_version(),'learning':learn()}
    rows=geometries();result['geometry_cases']=len(rows);result['max_geometry_error']=max(r['actual_error'] for r in rows)
    (DATA/'summary.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

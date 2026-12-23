"""Executed synthetic extension checks; no physical measurement records."""
from verify import *
from fractions import Fraction as F
from math import pi
from scipy.optimize import linprog

def incidence_demo():
    n=5; words=[word(n,[(i,'X')]) for i in range(n)]+[word(n,[(i,'Z'),(j,'Z')]) for i in range(n) for j in range(i+1,n)]
    p=len(words); supp=[support(w) for w in words]; inc=np.array([[int(i in s) for s in supp] for i in range(n)])
    theta=np.array([.09,-.07,.05,.03,-.08]+[.02*(-1)**i for i in range(10)])
    J=.18; k=2;t=.02;x=2*k*J*t;lam=3*k*((1-x)**-2-1);assert 2*lam<1
    reps=[(i,a) for i in range(n) for a in range(p) if inc[i,a]]
    pairs=[]
    for i,a in reps:
        A=op(word(n,[(i,{'X':'Y','Y':'Z','Z':'X'}[words[a][i]])]));pairs.append((A,1j*op(words[a])@A))
    inds=np.array([a for i,a in reps]); Rmat=np.eye(p)[inds]
    groups=np.array([[int(i==j) for j,a in reps] for i in range(n)])
    Fmap=lambda z:response(words,z,t,pairs)/(2*t)
    norm=lambda z:float(np.max(inc@np.abs(z)))
    Y=Fmap(theta); z=np.zeros(p); m=len(reps)
    # LP: min max_i sum_{a incident i} |z_a - w_{ia}| over incident ball.
    for q in range(8):
        w=Y-(Fmap(z)-z[inds]); zero=np.zeros((m,1)); eye=np.eye(m)
        Aub=np.block([[Rmat,-eye,zero,np.zeros((m,p))],[-Rmat,-eye,zero,np.zeros((m,p))], [np.zeros((n,p)),groups,-np.ones((n,1)),np.zeros((n,p))],[np.eye(p),np.zeros((p,m+1)),-np.eye(p)],[-np.eye(p),np.zeros((p,m+1)),-np.eye(p)],[np.zeros((n,p+m+1)),inc]])
        rhs=np.r_[w,-w,np.zeros(n+2*p),np.full(n,J)]
        out=linprog(np.r_[np.zeros(p+m),1,np.zeros(p)],A_ub=Aub,b_ub=rhs,bounds=[(None,None)]*p+[(0,None)]*(m+1+p),method='highs');assert out.success
        new=out.x[:p];assert norm(new-theta)<=2*lam*norm(z-theta)+1e-8;z=new
    return {'n':n,'dictionary_size':p,'replicated_probes':m,'J':J,'lambda':lam,'iterations':8,'incident_error':norm(z-theta),'synthetic_no_shots':True}

def memory_demo():
    # Non-CP-divisible reduced dynamics: exact coherence revival cos(2gt).
    g=.2; H=g*np.kron(Z,Z); plus=np.array([1.,1.])/np.sqrt(2);v=np.kron(plus,plus); A=np.kron(X,I)
    rows=[]
    for t in np.linspace(0,pi/g,41):
        psi=expm(-1j*t*H)@v; a=float(np.vdot(psi,A@psi).real); exact=np.cos(2*g*t); bound=min(2.,2*g*t)
        assert abs(a-exact)<1e-12 and abs(a-1)<=bound+1e-12
        rows.append(dict(t=t,observed_X=a,analytic_X=exact,error=abs(a-1),dilation_bound=bound))
    write_csv('memory_demo.csv',rows);return {'points':len(rows),'max_analytic_difference':max(abs(r['observed_X']-r['analytic_X']) for r in rows)}

def ramsey_demo():
    rng=np.random.default_rng(20261126); theta=rng.uniform(-.5,.5,16); p=len(theta);alpha=.01; L=8;t0=.5; delta=.25; q=.1
    rows=[]; prev=np.zeros(p); total=0.; shots=0
    for l in range(L+1):
        t=t0*2**l; al=alpha*2.**(l-L-1); M=int(np.ceil(2/q**2*np.log(4*p/al)))
        # M shots per basis, simultaneous independent sites.
        xx=2*rng.binomial(M,(1+np.cos(2*t*theta))/2)/M-1
        yy=2*rng.binomial(M,(1+np.sin(2*t*theta))/2)/M-1
        phi=np.arctan2(yy,xx);unwrapped=phi+2*pi*np.rint((2*t*prev-phi)/(2*pi));prev=unwrapped/(2*t)
        assert np.max(abs(prev-theta))<=delta/(2*t)
        total+=2*M*t;shots+=2*M
        rows.append(dict(stage=l,time=t,shots_per_basis=M,phase_radius=delta,coefficient_radius=delta/(2*t),actual_max_error=float(np.max(abs(prev-theta))),cumulative_interrogation_time=total))
    write_csv('ramsey_multitime.csv',rows);return {'p':p,'stages':L+1,'alpha':alpha,'shots':shots,'time':total,'final_radius':rows[-1]['coefficient_radius'],'max_error':rows[-1]['actual_max_error']}

if __name__=='__main__':
    results={'incidence':incidence_demo(),'memory':memory_demo(),'ramsey':ramsey_demo(),'provenance':'Synthetic numerical verification only; theorem proofs independent of floating point.'};(DATA/'extensions.json').write_text(json.dumps(results,indent=2));print(json.dumps(results,indent=2))

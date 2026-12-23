"""R04 exact rational LP primal/dual witnesses; floating-point stress tests separately.
No remote solver used. HiGHS proposes witnesses, Fraction checks them independently.
"""
from fractions import Fraction as F
from pathlib import Path
import json, math, platform
import numpy as np
import scipy
from scipy.optimize import linprog,linear_sum_assignment
from scipy.linalg import expm
ROOT=Path(__file__).resolve().parent

def dot(a,b): return sum((x*y for x,y in zip(a,b)),F(0))
def rat(x): return F(float(x)).limit_denominator(10**7)
def qutrit():
    d=9; h=[3*(i//3) for i in range(d)]; c=[i%3 for i in range(d)]
    p=[F([4,2,1][i//3]*[16,4,1][i%3],147) for i in range(d)]; pairs=[(j,i) for j in range(d) for i in range(d)]
    w=[h[i]+c[i]-h[j]-c[j] for j,i in pairs]
    sig=[F(h[j]-h[i],3)+2*(c[j]-c[i]) for j,i in pairs]
    m=[p[i]*a for (j,i),a in zip(pairs,w)]; m2=[p[i]*a*a for (j,i),a in zip(pairs,w)]; s=[p[i]*a for (j,i),a in zip(pairs,sig)]
    A=[[F(j==r) for j,i in pairs] for r in range(d)]+[[F(i==r) for j,i in pairs] for r in range(d-1)]+[m]
    mu=F(1,7); b=[F(1)]*(2*d-1)+[mu]
    def solve(cost,cap=None):
        b2=None if cap is None else [cap+mu*mu]
        r=linprog(np.array(cost,float),A_eq=np.array(A,float),b_eq=np.array(b,float),A_ub=None if cap is None else np.array([m2],float),b_ub=None if cap is None else np.array(b2,float),bounds=(0,None),method='highs')
        assert r.success
        x=list(map(rat,r.x)); y=list(map(rat,r.eqlin.marginals)); z=F(0) if cap is None else rat(r.ineqlin.marginals[0]); assert min(x)>=0 and z<=0
        assert all(dot(row,x)==rhs for row,rhs in zip(A,b))
        if cap is not None: assert dot(m2,x)<=b2[0]
        slacks=[cost[k]-sum(A[l][k]*y[l] for l in range(len(b)))-z*m2[k] for k in range(d*d)]
        assert min(slacks)>=0
        primal=dot(cost,x); dual=dot(b,y)+(z*b2[0] if cap is not None else 0); assert primal==dual
        return {'objective':str(primal),'x':[str(v) for v in x],'dual_y':[str(v) for v in y],'dual_z':str(z),'dual_min_slack':str(min(slacks)),'mean':str(dot(m,x)),'variance':str(dot(m2,x)-mu*mu),'sigma_over_ln2':str(dot(s,x))}
    bounds=[F(8,49),F(45,196),F(251,735),F(443,931),F(27,49)]
    ends=[solve(s,v) for v in bounds]; minvar=solve(m2)
    assert F(minvar['objective'])-mu*mu==bounds[0]
    slopes=[F(-35,26),F(-105,94),F(-105,134),F(-1,2)]; intercepts=[F(59,91),F(28,47),F(226,469),F(17,49)]; lines=[]
    for l,r,m0,b0 in zip(bounds,bounds[1:],slopes,intercepts):
        v=(l+r)/2; cert=solve(s,v); z=F(cert['dual_z']); assert z==m0 and F(cert['objective'])-z*v==b0
        lines.append({'slope':str(m0),'intercept':str(b0),'interval':[str(l),str(r)],'dual_witness':cert})
    free=solve(s); assert F(free['objective'])==F(1,14)
    assert [F(e['objective']) for e in ends]==[F(3,7),F(19,56),F(3,14),F(29,266),F(1,14)]
    # Construct exact finite mixtures at all endpoints, via Birkhoff subtraction.
    def decompose(x):
        T=np.array(list(map(F,x)),object).reshape(d,d); orig=T.copy(); comp=[]
        while any(v>0 for v in T.flat):
            rr,cc=linear_sum_assignment(np.array(T==0,dtype=int)); assert all(T[j,i]>0 for j,i in zip(rr,cc)); a=min(T[j,i] for j,i in zip(rr,cc))
            for j,i in zip(rr,cc): T[j,i]-=a
            perm=[int(rr[np.where(cc==i)[0][0]]) for i in range(d)]; comp.append((a,perm))
        assert sum(a for a,_ in comp)==1
        rec=np.full((d,d),F(0),object)
        for a,perm in comp:
            for i,j in enumerate(perm): rec[j,i]+=a
        assert np.all(rec==orig)
        return [{'weight':str(a),'perm_input_to_output':p} for a,p in comp]
    for e in ends: e['mixture']=decompose(e['x'])
    return dict(mean=str(mu),minimum_variance=str(bounds[0]),breakpoints=[str(v) for v in bounds],endpoints=ends,segments=lines,minvar_witness=minvar,unconstrained_entropy_witness=free,certificates=11)

def tests():
    rng=np.random.default_rng(20261202); mind=1.; minp=1.; minact=1.; net_slack=1.; counts=0
    for d in [2,3,4,5,8]:
        for _ in range(100):
            alpha=rng.uniform(.01,1.55); H=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); H=(H+H.conj().T)/2; H*=alpha*rng.uniform(0,1)/np.linalg.norm(H,2); U=expm(-1j*H); T=abs(U)**2; s=math.sin(alpha)**2; mind=min(mind,float(np.min(np.diag(T))-1+s)); p=rng.dirichlet(np.ones(d)); E=rng.normal(size=d); w=E[None,:]-E[:,None]; P=T*p[None,:]; Q=T*p[:,None]; act=float(np.sum(P)-np.trace(P)); mu=float(np.sum(P*w)); m2=float(np.sum(P*w*w)); minp=min(minp,s*m2-mu*mu)
            u=(p[None,:]-p[:,None])/(p[None,:]+p[:,None]); M=(P+Q)/2; q=float(np.sum(M*u*u)); S=float(np.sum(M*u*np.log(p[None,:]/p[:,None])));
            if act>1e-14: minact=min(minact,S-act*2*math.sqrt(q/act)*math.atanh(math.sqrt(q/act)))
            # deterministic coordinate grid approximation and its analytic error ceiling
            m=7; delta=alpha/m; B=np.round(H.real/delta)*delta+1j*np.round(H.imag/delta)*delta; B=(B+B.conj().T)/2; B*=min(1.,alpha/max(np.linalg.norm(B,2),1e-300)); V=expm(-1j*B); err=2*alpha*d/m; net_slack=min(net_slack,err-float(np.linalg.norm(U-V,2))); counts+=1
    assert min(mind,minp,minact,net_slack)>-1e-10
    # Cycle threshold: centered logarithm, exact monomial realization numerically.
    err=0.
    for l in range(2,21):
        P=np.roll(np.eye(l),1,axis=0); Fm=np.fft.fft(np.eye(l),axis=0)/math.sqrt(l); D=np.diag(Fm@P@Fm.conj().T); ang=np.angle(D*np.exp(1j*(math.pi/l if l%2==0 else 0))); H=Fm.conj().T@np.diag(-ang)@Fm; U=expm(-1j*H); err=max(err,float(np.max(abs(abs(U)**2-P))),abs(np.linalg.norm(H,2)-math.pi*(1-1/l)))
    assert err<1e-12
    return dict(random_controls=counts,min_diagonal_slack=mind,min_precision_slack=minp,min_activity_entropy_slack=minact,min_net_slack=net_slack,cycle_cases=19,max_cycle_residual=err)
if __name__=='__main__':
    obj=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),exact_qutrit=qutrit(),floating_point=tests()); (ROOT/'results_r04.json').write_text(json.dumps(obj,indent=2)+'\n'); print(json.dumps({k:v for k,v in obj.items() if k!='exact_qutrit'},indent=2)); print('Exact rational certificates: ',obj['exact_qutrit']['certificates'])

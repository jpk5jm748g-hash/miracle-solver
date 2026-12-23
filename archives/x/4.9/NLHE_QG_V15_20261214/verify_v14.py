"""Rational load/port certificate and independent finite-device diagnostics; no external solver."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt, factorial
import csv,json,platform,math
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import root, minimize_scalar
from device_model_v5 import sites,M,N,H,masks,green,matT,mu
P=Path(__file__).resolve().parent
# Exact coefficients of the time-duration square (normalized exponential moments).
# t~Exp(2 eta), u~Exp(eta); u weight in the second term yields Gamma(2,eta).
for k,expected in [(1,(3,14)),(2,(5,34))]:
    # eta=1, E[t]=1/2, E[t^2]=1/2, E[u]=k, E[u^2]=k(k+1)
    assert 1+2*k==expected[0] and 2+4*k+4*k*(k+1)==expected[1]
# A fixed weak-disorder variance bound is an analytic proof, not extrapolation.
# Exact minimax relative load certificate example: r_-=1, r_+=4, R=2.
assert F(4)*2/(1+2)**2==F(8,9)
# Reuse only the fixed site gate allocation, not its old open-probe objective.
with (P/'gate_weights_v7.csv').open() as fp:
    gate_map={(int(r['x']),int(r['y']),int(r['z'])):int(r['gate_terminal']) for r in csv.DictReader(fp)}
gate=np.repeat([gate_map[s] for s in sites],2)
assert set(gate)=={0,1}
# Exact rational block transmission enclosures.
S=10**15; H2=np.rint(2*H).astype(int); assert np.array_equal(H2,2*H)
from math import lcm
def sqrtup(x,scale=10**12):
    assert x>=0
    return F(isqrt((x.numerator*scale**2)//x.denominator)+1,scale)
def exact_trans(E,U):
    G=green(float(E),np.array(list(map(float,U))))
    R=np.rint(G.real*S).astype(np.int64).astype(object); J=np.rint(G.imag*S).astype(np.int64).astype(object)
    d=[E-u for u in U]; den=lcm(2,*(v.denominator for v in d)); a=np.array([int(v*den) for v in d],object)
    HR=np.zeros((N,N),object); HJ=HR.copy()
    for i in range(N):
        for j in np.flatnonzero(H2[i]):
            HR[i]+=int(H2[i,j])*R[j]; HJ[i]+=int(H2[i,j])*J[j]
    er=-(a[:,None]*R-den//2*HR-den*J); ei=-(a[:,None]*J-den//2*HJ+den*R)
    for i in range(N):er[i,i]+=den*S
    eps=F(N*max(abs(x)+abs(y) for x,y in zip(er.flat,ei.flat)),den*S)
    lo=np.empty((4,4),object);hi=lo.copy()
    for p in range(4):
        for q in range(4):
            n=min(len(masks[p]),len(masks[q])); val=F(4*sum(R[i,j]**2+J[i,j]**2 for i in masks[p] for j in masks[q]),S*S)
            err=4*n*eps*(2+eps)
            lo[p,q]=max(F(0),val-err);hi[p,q]=val+err
    return lo,hi,eps
muq=F(7081,5000);t=F(1,100)
Tlo,Thi,eps=exact_trans(muq,[F(0)]*N)
# Arbitrary energies in drive hull, fixed gates +/-t/2. ||G-G0||<=t.
def trans_range(p,q,rad,even=False):
    n=min(len(masks[p]),len(masks[q])); f=sqrtup(Thi[p,q]/4); nr=sqrtup(F(n))
    if even:
        b=t/2+rad;err=8*f*nr*(rad+b*b)+4*n*b*b
    else:
        err=8*f*nr*t+4*n*t*t
    return max(F(0),Tlo[p,q]-err),Thi[p,q]+err
cmin=min(sum(trans_range(p,q,t/2)[0] for q in [0,1]) for p in [2,3]); assert cmin>0
# Simpson on each driving half at v2=v3=0, exact rational residuals.
# Uniform |T^(4)|<=4*5!*min(rank p,rank q); ||G||<=1.
def integral_bounds(p,q,l,r,U,n=8):
    length=r-l; acc_l=F(0);acc_h=F(0)
    for j in range(n+1):
        a,b,_=exact_trans(muq+l+length*F(j,n),U);w=1 if j in (0,n) else 4 if j%2 else 2
        acc_l+=w*a[p,q];acc_h+=w*b[p,q]
    c,d=length*acc_l/(3*n),length*acc_h/(3*n);err=abs(length)**5*4*factorial(5)*min(len(masks[p]),len(masks[q]))/(180*n**4)
    return min(c,d)-err,max(c,d)+err
inj=[]
for p in [2,3]:
    ll=F(0);hh=F(0)
    for sg in [1,-1]:
        v=[sg*t/2,-sg*t/2,F(0),F(0)]; U=[v[int(g)] for g in gate]
        for q in [0,1]:
            a,b=integral_bounds(p,q,v[q],F(0),U);ll+=a/2;hh+=b/2
    inj.append((ll,hh))
rad=sum(max(abs(a),abs(b)) for a,b in inj)/cmin
assert rad<t/2
# At all loads, ||v||_1 <= rad. Average T cancels first-order gate contribution.
# r=(c+d)/(ad+bc+cd); using outward interval arithmetic, no float certification.
A=trans_range(2,3,rad,True);B=A
C=tuple(sum(trans_range(2,q,rad,True)[j] for q in [0,1]) for j in (0,1))
D=tuple(sum(trans_range(3,q,rad,True)[j] for q in [0,1]) for j in (0,1))
denlo=A[0]*D[0]+B[0]*C[0]+C[0]*D[0]; denhi=A[1]*D[1]+B[1]*C[1]+C[1]*D[1]
assert denlo>0
rlo=(C[0]+D[0])/denhi;rhi=(C[1]+D[1])/denlo
# Use monotonic formula r=1/(a*d/(c+d)+b*c/(c+d)+cd/(c+d)), optional simple sharper bounds.
# Choose a round rational load close to geometric mean; exact regret lower bound.
Rchoice=F(7,2)
assert rlo<Rchoice<rhi
rel=min(4*Rchoice*r/(Rchoice+r)**2 for r in [rlo,rhi]); assert rel>F('0.9998858')
assert F('3.42601')<rlo<rhi<F('3.53887')
print('RATIONAL: cmin, |v|_1 bound, differential resistance interval, robust R, relative floor:',*[float(x) for x in [cmin,rad,rlo,rhi,Rchoice,rel]],flush=True)
# Floating-point independent quadrature, fixed drive gates; bypasses carry no average power.
x,w=leggauss(12); x=(x+1)/2;w=w/2
volts=[np.array([float(t)/2,-float(t)/2]),np.array([-float(t)/2,float(t)/2])]
Us=[v[gate] for v in volts]
def primitive(a,U):
    if a==0:return np.zeros((4,4))
    return a*sum(wi*matT(green(mu+xi*a,U)) for xi,wi in zip(x,w))
fixed=[[primitive(vp,U) for vp in v] for v,U in zip(volts,Us)]
def currents(vf):
    ans=[]
    for vd,U,Pfixed in zip(volts,Us,fixed):
        Pq=Pfixed+[primitive(v,U) for v in vf]
        I=np.array([sum(Pq[p][p,q]-Pq[q][p,q] for q in range(4)) for p in range(4)])
        ans.append(I)
    return np.array(ans)
def at_load(R):
    g=0 if np.isinf(R) else 1/R
    def eq(v):
        I=currents(v).mean(0);return I[2:]+g*(v[0]-v[1])*np.array([1,-1])
    rt=root(eq,[0.,0.],tol=1e-10);err=np.max(np.abs(rt.fun));assert err<1e-11
    vf=rt.x; I=currents(vf); vdiff=vf[0]-vf[1]; Pout=g*vdiff**2; Pin=sum(v@i[:2] for v,i in zip(volts,I))/2
    heat=sum(np.r_[v,vf]@i for v,i in zip(volts,I))/2
    assert Pin>=Pout>=0 and abs(Pin-Pout-heat)<1e-12 and np.max(abs(I.sum(1)))<1e-12
    return [float(R),*map(float,vf),float(vdiff),float(Pout),float(Pin),float(Pout/Pin),float(err),float(abs(Pin-Pout-heat))]
rows=[at_load(R) for R in [0.1,.25,.5,1,2,3,3.5,4,5,7,10,20,50,100,np.inf]]
rt=minimize_scalar(lambda R:-at_load(R)[4],bounds=(float(rlo),float(rhi)),method='bounded',options={'xatol':1e-5})
opt=at_load(rt.x); rows.append(opt); print('NUMERICAL open, optimal, R=3.5',rows[-2],opt,rows[6],flush=True)
assert opt[0]>=float(rlo) and opt[0]<=float(rhi)
with (P/'loaded_device_v14.csv').open('w',newline='') as fp:
    wr=csv.writer(fp);wr.writerow(['R_in_h_over_e2','v2','v3','v2_minus_v3','Pout_dimensionless','Pin_dimensionless','efficiency','KCL_error','power_balance_error']);wr.writerows(rows)
# Exact rational finite-bias certificate for the fixed R=7/2 candidate.
# The analytic column-dominance bound applies along the entire segment in the cube.
row=rows[6]; vf=[F(round(row[j]*10**13),10**13) for j in [1,2]]
assert sum(map(abs,vf))<rad
meanlo=[F(0)]*4; meanhi=meanlo.copy(); pinlo=F(0); pinhi=F(0)
for sg in [1,-1]:
    v=[sg*t/2,-sg*t/2]+vf; U=[v[int(g)] for g in gate]
    ilo=[F(0)]*4; ihi=ilo.copy()
    for p in range(4):
        for q in range(p+1,4):
            a,b=integral_bounds(p,q,v[q],v[p],U,n=16)
            ilo[p]+=a; ihi[p]+=b; ilo[q]-=b; ihi[q]-=a
    for p in range(4):meanlo[p]+=ilo[p]/2;meanhi[p]+=ihi[p]/2
    for p in [0,1]:
        a,b=v[p]*ilo[p]/2,v[p]*ihi[p]/2;pinlo+=min(a,b);pinhi+=max(a,b)
load=(vf[0]-vf[1])/Rchoice
res=sum(max(abs(meanlo[p]+sg*load),abs(meanhi[p]+sg*load)) for p,sg in [(2,1),(3,-1)])
verr=res/cmin
vabs=abs(vf[0]-vf[1]); assert vabs>verr
vint=[vabs-verr,vabs+verr]; pout=[vint[0]**2/Rchoice,vint[1]**2/Rchoice]
# Drive current sensitivity to each probe <=4*min(rank)<=32; drive differential=t.
pinlo-=32*t*verr;pinhi+=32*t*verr;assert pinlo>0
etaint=[pout[0]/pinhi,pout[1]/pinlo]
assert F('1.3144e-6')<etaint[0]<etaint[1]<F('1.3145e-6')
print('RATIONAL fixed-load |V|, Pout, Pin, efficiency:',*[list(map(float,x)) for x in [vint,pout,[pinlo,pinhi],etaint]],flush=True)
# Strict concavity of the complete DC output curve, not a local optimizer claim.
# For every probe pair, |dT/dv| <= 8*min(rank) <=64. Thus |r'|<=1024/cmin^3.
concavity_margin=2*rlo-(rad/rlo)*1024/cmin**3
assert concavity_margin>6
# Sign of the exact load derivative at two rational endpoints.
def optimal_sign(R):
    row=at_load(float(R)); vf=[F(round(row[j]*10**13),10**13) for j in [1,2]]
    assert sum(map(abs,vf))<rad
    ml=[F(0)]*2;mh=ml.copy()
    for sg in [1,-1]:
        v=[sg*t/2,-sg*t/2]+vf; U=[v[int(g)] for g in gate]
        for p in [2,3]:
            for q in range(4):
                if p==q:continue
                lo,hi=integral_bounds(p,q,v[q],v[p],U,n=8)
                ml[p-2]+=lo/2;mh[p-2]+=hi/2
    load=(vf[0]-vf[1])/R
    err=sum(max(abs(ml[j]+sg*load),abs(mh[j]+sg*load)) for j,sg in [(0,1),(1,-1)])/cmin
    T=[]
    for j,p in enumerate([2,3]):
        lo=[F(0)]*4;hi=lo.copy()
        for sg in [1,-1]:
            v=[sg*t/2,-sg*t/2]+vf;U=[v[int(g)] for g in gate]
            a,b,_=exact_trans(muq+vf[j],U)
            for q in range(4):
                lo[q]+=a[p,q]/2;hi[q]+=b[p,q]/2
        T.append([(max(F(0),lo[q]-64*err),hi[q]+64*err) for q in range(4)])
    a,b=T[0][3],T[1][2]
    c=tuple(T[0][0][j]+T[0][1][j] for j in (0,1));d=tuple(T[1][0][j]+T[1][1][j] for j in (0,1))
    dl=a[0]*d[0]+b[0]*c[0]+c[0]*d[0];dh=a[1]*d[1]+b[1]*c[1]+c[1]*d[1]
    assert dl>0
    return (c[0]+d[0])/dh,(c[1]+d[1])/dl
Rl,Rh=F('3.4817'),F('3.4819')
rl,rh=optimal_sign(Rl),optimal_sign(Rh)
assert rl[0]>Rl and rh[1]<Rh
print('RATIONAL strict power concavity margin:',float(concavity_margin),'optimal load bracket:',float(Rl),float(Rh),'r at endpoints:',list(map(float,rl)),list(map(float,rh)),flush=True)
# Static correlated phase: exact echo leaves coherence, independent phase draws do not.
rng=np.random.default_rng(20261213); Ux=np.array([[0,1],[1,0]],complex); plus=np.ones(2)/np.sqrt(2); phaserows=[]
for v in [.1,1,4,10]:
    cov=v*np.array([[1,.3],[.3,1]])
    z=rng.multivariate_normal([0,0],cov,4096)
    z2=rng.multivariate_normal([0,0],cov,4096)
    # echo X D X D: both paths count each phase once; fresh draws break cancellation.
    static=[]; fresh=[]
    for a,b in zip(z,z2):
        P1=np.diag(np.exp(1j*a));P2=np.diag(np.exp(1j*b))
        static.append(abs(plus.conj()@(Ux@P1@Ux@P1)@plus)**2)
        fresh.append(abs(plus.conj()@(Ux@P2@Ux@P1)@plus)**2)
    expected=(1+np.exp(-1.4*v))/2
    assert max(abs(np.array(static)-1))<2e-15
    phaserows.append([v,np.mean(static),np.mean(fresh),expected])
with (P/'static_phase_v14.csv').open('w',newline='') as fp:
    wr=csv.writer(fp);wr.writerow(['site_phase_variance','static_echo_sample','independent_pass_sample','independent_pass_exact']);wr.writerows(phaserows)
# Keep rational numbers as exact strings and all floating-point diagnostics separately.
def enc(x):return [str(v) for v in x]
report={'exact_rational':{'equilibrium_residual_upper':str(eps),'cmin':str(cmin),'injection_intervals':list(map(enc,inj)),'probe_l1_bound':str(rad),'differential_resistance_interval':enc([rlo,rhi]),'fixed_load':str(Rchoice),'relative_power_floor':str(rel),'fixed_load_voltage_abs':enc(vint),'fixed_load_Pout':enc(pout),'fixed_load_Pin':enc([pinlo,pinhi]),'fixed_load_efficiency':enc(etaint),'fixed_load_probe_error_l1':str(verr),'strict_power_concavity_margin':str(concavity_margin),'unique_global_optimal_load_bracket':enc([Rl,Rh]),'differential_r_at_bracket_endpoints':[enc(rl),enc(rh)],'decimal':[float(rlo),float(rhi),float(rel)]},'numerical_only':{'open':[None]+rows[-2][1:],'optimized_load':opt,'fixed_load':rows[6],'phase_echo':phaserows,'max_KCL':max(row[-2] for row in rows),'max_power_balance':max(row[-1] for row in rows)},'environment':{'python':platform.python_version(),'numpy':np.__version__},'scope':'Clean finite device, specified square-wave ideal AC bypass DC load. No experimental material data or full physical rectifier efficiency.'}
(P/'certificate_v14.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print('PASS')

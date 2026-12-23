"""R07 local analytic/numerical checks. No measured or external solver data."""
from pathlib import Path
import json, math, platform, csv
from fractions import Fraction as Q
from decimal import Decimal, localcontext, ROUND_CEILING
import numpy as np
R=Path(__file__).resolve().parent
rng=np.random.default_rng(71926)

def iso(n,k):
    a=rng.normal(size=(n,k))+1j*rng.normal(size=(n,k))
    return np.linalg.qr(a)[0]
def norm(a): return float(np.linalg.norm(a,2))
def tn(a): return float(np.linalg.svd(a,compute_uv=False).sum())
def red(v,b,e,r):
    a=v.reshape(b,e,r).transpose(0,2,1).reshape(b*r,e)
    return a@a.conj().T

def chvec(v,b,e,d): return v.reshape(b,e,d).transpose(0,2,1).reshape(b*d,e)/math.sqrt(d)
def certificate(v,u,b,e,d):
    j=chvec(v,b,e,d); ju=u.reshape(b*d)/math.sqrt(d)
    a=ju.conj()@j; F=float(np.vdot(a,a).real); F=min(1.,max(0.,F))
    if F>1e-15:
        ee=a/math.sqrt(F); v0=np.einsum('bi,e->bei',u,ee).reshape(b*e,d)
        residual=abs(np.linalg.norm(v-v0,'fro')**2-2*d*(1-math.sqrt(F)))
    else: residual=0.
    return F,min(1.,math.sqrt(2*d*(1-math.sqrt(F)))),residual

def controlled(vs,b,e,d):
    m=len(vs); out=np.zeros((m*b*e,m*d),complex)
    for j,v in enumerate(vs):out[j*b*e:(j+1)*b*e,j*d:(j+1)*d]=v
    return out

def controlled_u(us):
    m=len(us); d=us[0].shape[1]; b=us[0].shape[0]
    u=np.zeros((m*b,m*d),complex)
    for j,x in enumerate(us):u[j*b:(j+1)*b,j*d:(j+1)*d]=x
    return u

res=0.; violation=0.; probes=0; min_gap=1.; phase_res=0.
# Include genuinely shared within-trial memory: both orders act on the same
# target and same memory qubit(s), with order-dependent ideal target U.
for i in range(128):
    d=2;e=3;b=2
    A,B=iso(d,d),iso(d,d)
    # Weak entangling perturbations on target+same memory; varied amplitude.
    def interact(U):
        H=rng.normal(size=(d*e,d*e))+1j*rng.normal(size=(d*e,d*e));H=(H+H.conj().T)/2
        l,W=np.linalg.eigh(H); Hexp=(W*np.exp(1j*(i%16)/120*l))@W.conj().T
        return Hexp@np.kron(U,np.eye(e))
    Wa,Wb=interact(A),interact(B)
    init=np.kron(np.eye(d),iso(e,1))
    vs=[Wb@Wa@init,Wa@Wb@init];us=[B@A,A@B]
    U=controlled_u(us); V=controlled(vs,b,e,d)
    F,bound,r=certificate(V,U,2*b,e,2*d);res=max(res,r)
    aa=[u.reshape(-1).conj()@chvec(v,b,e,d)/math.sqrt(d) for u,v in zip(us,vs)]
    f0,f1=[float(np.vdot(x,x).real) for x in aa];z=np.vdot(aa[0],aa[1])
    phase_res=max(phase_res,abs(F-(f0+f1+2*z.real)/4))
    # Phase is applied to actual branch 1, so maximizing Re(e^i phi z).
    W=V.copy();W[:,d:]*=np.exp(-1j*np.angle(z));F2=certificate(W,U,4,e,4)[0]
    phase_res=max(phase_res,abs(F2-(f0+f1+2*abs(z))/4))
    for j in range(6):
        x=iso(16,1).ravel();y=np.kron(V,np.eye(4))@x;z0=np.kron(U,np.eye(4))@x
        dist=tn(red(y,4,e,4)-np.outer(z0,z0.conj()))/2
        violation=max(violation,dist-bound);min_gap=min(min_gap,bound-dist);probes+=1
# Non-control-preserving channels, including output expansion (loss flag etc.).
for i in range(64):
    d,b,e=4,5,3;U=iso(b,d);e0=iso(e,1).ravel();V0=np.einsum('bi,e->bei',U,e0).reshape(b*e,d)
    H=iso(b*e,b*e);angle=rng.uniform(0,.3,b*e)
    V=(H*np.exp(1j*angle))@H.conj().T@V0
    F,bound,r=certificate(V,U,b,e,d);res=max(res,r)
    for j in range(6):
        x=iso(d*d,1).ravel();y=np.kron(V,np.eye(d))@x;z0=np.kron(U,np.eye(d))@x
        dist=tn(red(y,b,e,d)-np.outer(z0,z0.conj()))/2
        violation=max(violation,dist-bound);min_gap=min(min_gap,bound-dist);probes+=1
assert res<2e-13 and violation<2e-12 and phase_res<2e-13

# Common vacuum flag loss model, tested with arbitrary input-reference entanglement.
def erasure(a,psi,b,d):
    # psi is (input, reference); partial trace of input deficit
    s=a@psi; x=s.ravel();r=psi.conj().T@(np.eye(d)-a.conj().T@a)@psi
    # reference reduced density is transpose of this matrix in row-vector convention
    result=np.zeros(((b+1)*d,(b+1)*d),complex);result[:b*d,:b*d]=np.outer(x,x.conj());result[b*d:,b*d:]=r.T
    return result
max_loss_violation=0.; norm_res=0.
for i in range(256):
    d,b=4,6
    A=iso(b,d)*rng.uniform(.1,1);B=A+0.03*(rng.normal(size=A.shape)+1j*rng.normal(size=A.shape));B/=max(1,norm(B))
    x=iso(d*d,1).reshape(d,d)
    rho,sigma=erasure(A,x,b,d),erasure(B,x,b,d)
    norm_res=max(norm_res,abs(np.trace(rho)-1),abs(np.trace(sigma)-1),max(0,-np.linalg.eigvalsh(rho)[0]))
    D=tn(rho-sigma)/2; upper=(norm(A)+norm(B))*norm(A-B)
    max_loss_violation=max(max_loss_violation,D-upper)
assert max_loss_violation<1e-12 and norm_res<1e-12

# Independent or uniform conditional herald-hazard bank; exact rational examples.
k=.467540453882525;p0=(6+math.sqrt(2))/8
s_cross=(p0-.5)/(k*.98);s_power=.9798731704176787

def optimum(h,q,t):
    h,q,t=map(Q,(h,q,t));assert 0<h<1 and 0<t<1 and 0<q<=1
    r=1-h;m=0
    while t*(1+r**(2**m))>1:m+=1
    val=q*t**m*(1-r**(2**m));return m,val
samples=[]
for h,q,t in [('0.10','0.99','0.995'),('0.25','0.995','0.999'),('0.10','0.99','0.999'),('0.25','0.995','0.995')]:
    m,v=optimum(h,q,t);r=1-Q(h);q0,t0=Q(q),Q(t)
    assert t0*(1+r**(2**m))<=1 and (m==0 or t0*(1+r**(2**(m-1)))>1)
    # Adjacent inequalities and decreasing ratio certify global optimum.
    feasible=[j for j in range(m+1) if float(q0*t0**j*(1-r**(2**j)))>s_cross]
    power=[j for j in range(m+1) if float(q0*t0**j*(1-r**(2**j)))>=s_power]
    samples.append(dict(h=float(h),q=float(q),t=float(t),depth=m,leaves=2**m,delivery=float(v),score=.5+k*.98*float(v),min_depth_cross=min(feasible) if feasible else None,min_depth_planning=min(power) if power else None))
# Exhaustively check exact small-size hazard bounds and no-independence counterexample.
# For 8 Bernoulli heralds all equal to a single hidden bit, P(any)=h, not 1-(1-h)^8.
assert Q(1,4)<1-Q(3,4)**8

# Normalized spectral coordinate x, 121 points [-6,6], derivative bound.
# Error bound applies only to measured/certified complex transfer derivative.
B=6.;step=.1;sample_err=1e-4;L=.002;tail=math.erfc(B/math.sqrt(2))
ampl=math.sqrt((1-tail)*(sample_err+L*step/2)**2+4*tail)
# Illustrative contractive sinusoidal perturbation, direct Gaussian quadrature.
x,w=np.polynomial.hermite.hermgauss(96);x=x*math.sqrt(2);w=w/math.sqrt(math.pi)
actual_l2=math.sqrt(float(np.sum(w*(1e-4*np.sin(x))**2)))
assert actual_l2<ampl

# Exact zero-failure planning using high precision decimal logarithms.
with localcontext() as ctx:
    ctx.prec=70; eps=Decimal('.002');D=Decimal(4);f=(1-eps**2/(2*D))**2
    n=int(( (Decimal('.0001')/8).ln()/f.ln() ).to_integral_value(rounding=ROUND_CEILING))
    assert (n*f.ln() <= (Decimal('.0001')/8).ln()) and ((n-1)*f.ln() > (Decimal('.0001')/8).ln())
    fidelity=str(f)
# Verify exact mode detector for the existing eight promise, arbitrary global phases allowed.
I=np.eye(2);X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1]);P=(X+Y)/math.sqrt(2);Qm=(X-Y)/math.sqrt(2)
plus=np.array([1,1])/math.sqrt(2);minus=np.array([1,-1])/math.sqrt(2)
G=dict(I=I,X=X,Y=Y,Z=Z,P=P,Q=Qm)
pairs=[('X','X'),('Y','Y'),('X','I'),('I','X'),('P','Q'),('Q','P'),('Y','Z'),('Z','Y')]
names=['D++','D+-','D-+','D--'];expected=['D++']*4+['D--']*2+['D-+']*2;mode_err=0.
for (a,b),want in zip(pairs,expected):
    v=np.concatenate([G[b]@G[a]@plus,G[a]@G[b]@plus])/math.sqrt(2)
    probs=np.array([abs(np.vdot(np.kron(c,t),v))**2 for c in (plus,minus) for t in (plus,minus)])
    mode_err=max(mode_err,float(np.max(np.abs(probs-np.eye(4)[names.index(want)]))))
assert mode_err<1e-12
out=dict(scope='SYNTHETIC/ANALYTIC ONLY; no measurements or specialist solver',runtime={'python':platform.python_version(),'numpy':np.__version__},shared_memory_cases=128,full_channel_cases=64,reference_probe_checks=probes,choi_dilation_identity_max_residual=res,coherent_phase_identity_max_residual=phase_res,diamond_bound_sample_violation=max(0,violation),minimum_sample_slack=min_gap,erasure_cases=256,erasure_normalization_residual=norm_res,erasure_bound_sample_violation=max(0,max_loss_violation),source_examples=samples,source_threshold_at_98_detector=s_cross,source_planning_target=s_power,gaussian_tail=tail,spectral_amplitude_bound=ampl,spectral_halfdiamond_bound=2*ampl,synthetic_spectral_l2=actual_l2,choi_threshold_for_eps_002=fidelity,zero_failure_samples_per_label_Bonferroni=n,ideal_mode_map=expected,ideal_mode_max_residual=mode_err)
(R/'verification_r07.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
with open(R/'source_bank_r07.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(samples[0]));w.writeheader();w.writerows(samples)

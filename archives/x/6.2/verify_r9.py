"""R9 verification. Exact rational certificates and explicitly labeled floating checks.
Run: OPENBLAS_NUM_THREADS=1 python verify_r9.py
No external solver or remote resources. No fabricated chip data.
"""
from fractions import Fraction as F
from math import comb, pi, sqrt, log2, exp
from pathlib import Path
import platform, json
import numpy as np
import scipy
from scipy.linalg import expm, solve_continuous_lyapunov, eigvalsh
from scipy.optimize import minimize_scalar
from scipy.integrate import solve_ivp
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply

# A. Exact harmonic quantum host: independently invert the full block and Schur complement.
def matmul(a,b): return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
def trans(a): return list(map(list,zip(*a)))
def add(a,b): return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]
def scale(a,c): return [[c*x for x in r] for r in a]
def ident(n): return [[F(int(i==j)) for j in range(n)] for i in range(n)]
def inv(a):
    n=len(a); m=[list(map(F,r))+s for r,s in zip(a,ident(n))]
    for j in range(n):
        k=next(k for k in range(j,n) if m[k][j]);m[j],m[k]=m[k],m[j]
        m[j]=[v/m[j][j] for v in m[j]]
        for k in range(n):
            if k!=j:
                c=m[k][j];m[k]=[x-c*y for x,y in zip(m[k],m[j])]
    return [r[n:] for r in m]
Kf=[[F(4),F(0)],[F(0),F(9)]]; Km=[[F(1),F(0)],[F(0),F(4)]]
C=[[F(1),F(1,2)],[F(1,3),F(1)]]; Ct=trans(C)
Kff=add(Kf,matmul(matmul(C,inv(Km)),Ct)); K=[r+s for r,s in zip(Kff,scale(C,-1))]+[r+s for r,s in zip(scale(Ct,-1),Km)]
z2=F(-1,4)
Gfull=[r[:2] for r in inv(add(K,scale(ident(4),-z2)))[:2]]
chi=matmul(matmul(matmul(C,inv(Km)),inv(add(Km,scale(ident(2),-z2)))),Ct)
Gschur=inv(add(Kf,scale(add(ident(2),chi),-z2)))
assert Gfull==Gschur
Knp=np.array(K,float); eig=np.linalg.eigvalsh(Knp);assert min(eig)>0
z=.8+.3j; zz=z*z
Cnp=np.array(C,float); Kn=np.array(Km,float); Kfn=np.array(Kf,float)
chi_np=Cnp@np.linalg.inv(Kn)@np.linalg.inv(Kn-zz*np.eye(2))@Cnp.T
Gnp=np.linalg.inv(Kfn-zz*(np.eye(2)+chi_np))
vals,U=np.linalg.eigh(Knp); Gspectral=((U[:2,:]/(vals-zz))@U[:2,:].T)
assert np.linalg.norm(Gnp-Gspectral)<1e-12
harmonic={'exact_z_squared':str(z2),'exact_full_and_schur_G':[[str(x) for x in r] for r in Gfull], 'minimum_K_eigenvalue_float':float(min(eig)),'spectral_resolvent_float_difference':float(np.linalg.norm(Gnp-Gspectral))}

# B. Open mean-field limit and stationary pitchfork. All simulations in this group floating point.
h=.6; w=1.; kap=.3; gam=.2; D=.05; g=.85
Kcrit=h+gam**2/(4*h); K=2*g*g*w/(w*w+kap*kap)-2*D
gcrit=sqrt((Kcrit+2*D)*(w*w+kap*kap)/(2*w))

def rhs(t,u,g=g,D=D):
    x,y,mx,my,mz=u; b=g*x+2*D*mx
    return np.array([w*y-kap*x,-w*x-kap*y-2*g*mx,-2*h*my-gam*mx,2*h*mx-2*b*mz-gam*my,2*b*my-gam*(mz+1)])
mx=sqrt(h/K*(1-Kcrit/K)); my=-gam*mx/(2*h); mz=-Kcrit/K
x=-2*g*w*mx/(w*w+kap*kap); y=kap*x/w
fixed=np.array([x,y,mx,my,mz]); assert np.linalg.norm(rhs(0,fixed))<1e-12
assert abs(mx*mx+my*my+mz*mz-Kcrit/K)<1e-12

def normal_eigs(g,D):
    A=np.array([[-kap,w,0,0,0],[-w,-kap,-2*g,0,0],[0,0,-gam,-2*h,0],[2*g,0,2*h+4*D,-gam,0],[0,0,0,0,-gam]])
    return np.linalg.eigvals(A)
normal_below=max(normal_eigs(.9*gcrit,D).real); normal_above=max(normal_eigs(1.1*gcrit,D).real)
assert normal_below<0<normal_above
assert max(normal_eigs(g,g*g/w).real)<0
# Quantum dynamics comparison at fixed time, includes local resets and photon Lindblad loss.
I=sp.identity(2,format='csr',dtype=complex); sx=sp.csr_matrix([[0,1],[1,0]],dtype=complex); sy=sp.csr_matrix([[0,-1j],[1j,0]]); sz=sp.csr_matrix([[1,0],[0,-1]],dtype=complex)
reset=[sp.csr_matrix([[0,0],[1,0]],dtype=complex),sp.csr_matrix([[0,0],[0,1]],dtype=complex)]

def kron_all(xs):
    v=sp.csr_matrix([[1]],dtype=complex)
    for a in xs:v=sp.kron(v,a,format='csr')
    return v

def quantum(N,M,T=1.):
    dimf=M+1; ids=sp.identity(2**N,format='csr',dtype=complex); idf=sp.identity(dimf,format='csr',dtype=complex)
    a=sp.diags(np.sqrt(np.arange(1,dimf)),1,shape=(dimf,dimf),format='csr',dtype=complex)
    S=[sum((kron_all([op if j==i else I for j in range(N)]) for i in range(N)),start=sp.csr_matrix((2**N,2**N),dtype=complex)) for op in (sx,sy,sz)]
    H=sp.kron(ids,w*(a.getH()@a),format='csr')+sp.kron(h*S[2]+D/N*(S[0]@S[0]),idf,format='csr')+g/sqrt(N)*sp.kron(S[0],a+a.getH(),format='csr')
    d=H.shape[0]; idd=sp.identity(d,format='csr',dtype=complex)
    L=-1j*(sp.kron(idd,H,format='csr')-sp.kron(H.T,idd,format='csr'))
    jumps=[sqrt(2*kap)*sp.kron(ids,a,format='csr')]
    for i in range(N):
        for op in reset:jumps.append(sqrt(gam)*sp.kron(kron_all([op if j==i else I for j in range(N)]),idf,format='csr'))
    for J in jumps:
        A=J.getH()@J;L+=sp.kron(J.conjugate(),J,format='csr')-.5*(sp.kron(idd,A,format='csr')+sp.kron(A.T,idd,format='csr'))
    # alpha=sqrt(N)*0.2 (x0=.4), product spin down.
    psi_f=np.ones(dimf,complex); alpha=sqrt(N)*.2
    for n in range(1,dimf):psi_f[n]=psi_f[n-1]*alpha/sqrt(n)
    psi_f/=np.linalg.norm(psi_f); psi_s=np.zeros(2**N,complex);psi_s[-1]=1
    psi=np.kron(psi_s,psi_f);rho=np.outer(psi,psi.conj())
    rhoT=expm_multiply(L*T,rho.ravel(order='F')).reshape((d,d),order='F')
    u=solve_ivp(rhs,(0,T),[.4,0,0,0,-1],rtol=1e-11,atol=1e-13).y[:,-1]
    ops=[sp.kron(ids,a+a.getH(),format='csr')/sqrt(N),sp.kron(ids,1j*(a.getH()-a),format='csr')/sqrt(N)]+[sp.kron(s,idf,format='csr')/N for s in S]
    avg=np.array([np.trace(O@rhoT).real for O in ops]); V=sum(np.trace((O@O-2*u0*O+u0*u0*idd)@rhoT).real for O,u0 in zip(ops,u))
    assert abs(np.trace(rhoT)-1)<1e-9 and V>=0
    return {'N':N,'M':M,'T':T,'means':avg.tolist(),'mean_field':u.tolist(),'mean_error':float(np.linalg.norm(avg-u)),'V':float(V),'N_times_V':float(N*V),'trace_error':float(abs(np.trace(rhoT)-1))}
checks=[quantum(N,16) for N in (1,2,3,4)]
ref=quantum(4,20); cutoff_delta=float(np.linalg.norm(np.array(ref['means'])-checks[-1]['means']));assert cutoff_delta<1e-7
assert checks[-1]['mean_error']<checks[0]['mean_error']
phase={'h':h,'omega':w,'kappa':kap,'gamma':gam,'D':D,'g':g,'K':K,'Kc':Kcrit,'gcrit':gcrit,'ordered_fixed_point_x_y_mxyz':fixed.tolist(),'fixed_point_residual':float(np.linalg.norm(rhs(0,fixed))),'normal_max_real_below':float(normal_below),'normal_max_real_above':float(normal_above),'gauge_counterterm_normal_max_real':float(max(normal_eigs(g,g*g/w).real)),'quantum_dynamics':checks+[ref],'cutoff_mean_difference':cutoff_delta}

# C. Arbitrary-block W-sector code lower bounds. n=2 known Filippov construction, n>2 explicit extension.
def ent(v):return -sum(float(x)*log2(float(x)) for x in v if x>0)
def ci(p,e1,e2):
    a=p*e1;b=(1-p)*e2;c=p*(1-e1);d=(1-p)*(1-e2)
    return ent([a,b,c+d])-ent([c,d,a+b])

def delta(k,d,c): return ent([d]*k)-ent([d+(k-1)*c]+[max(0,d-c)]*(k-1))
def W_rate(n,p,e1,e2):
    q=1-p; ell=p*(1-e1)+q*(1-e2);s=1-ell
    res=n*ci(p,e1,e2)
    for k in range(2,n+1):
        db=p*e1*(q*e2)**(k-1)*ell**(n-k);cb=p*q**(n-1)*e1*e2**(k-1)*(1-e2)**(n-k)
        de=p*(1-e1)*(q*(1-e2))**(k-1)*s**(n-k);ce=p*q**(n-1)*(1-e1)*(1-e2)**(k-1)*e2**(n-k)
        res+=comb(n,k)*(delta(k,de,ce)-delta(k,db,cb))
    return res/n
# Independent direct channel calculation for n=2,3,4 using Stinespring output pattern blocks.
def direct_W(n,p,e1,e2):
    from itertools import product
    rho=np.diag([p**(n-sum(bits))*(1-p)**sum(bits) for bits in product((0,1),repeat=n)]).astype(complex)
    inds=[sum(1<<(n-1-j) for j in range(n) if j!=i) for i in range(n)]
    for i in inds:
        for j in inds:rho[i,j]=p*(1-p)**(n-1)
    def entropy_out(eta):
        vals=[];a=np.diag(np.sqrt(eta)); b=[np.array([[sqrt(1-eta[0]),0]]),np.array([[0,sqrt(1-eta[1])]])]
        # Orthogonal erasure pattern blocks; sum over lost rail labels.
        for pattern in product((0,1),repeat=n):
            lost=[i for i,z in enumerate(pattern) if z==0];k=sum(pattern);out=np.zeros((2**k,2**k),complex)
            for lab in product((0,1),repeat=len(lost)):
                bidx=dict(zip(lost,lab));M=np.array([[1.]])
                for i,z in enumerate(pattern):M=np.kron(M,a if z else b[bidx[i]])
                out+=M@rho@M.conj().T
            vals.extend(np.maximum(0,np.linalg.eigvalsh(out)))
        assert abs(sum(vals)-1)<1e-12
        return ent(vals)
    return (entropy_out([e1,e2])-entropy_out([1-e1,1-e2]))/n
for n in (2,3,4):assert abs(direct_W(n,.3,.8,.1)-W_rate(n,.3,.8,.1))<1e-12
assert abs(W_rate(2,.3,.8,.1)-ci(.3,.8,.1)-.3*.7*(1-.8-.1))<1e-12
# Sample two relevant channels, optimize scalar p numerically, retain exact rational certificates of chosen inputs.
# Rigorous log2 interval on rational probabilities.
def ln_bounds_unit(x,n=28):
    assert 1<=x<=2
    t=(x-1)/(x+1); s=2*sum((t**(2*j+1)/F(2*j+1) for j in range(n)),F(0));return s,s+2*t**(2*n+1)/(F(2*n+1)*(1-t*t))
l2,u2=ln_bounds_unit(F(2))
def lg(x):
    k=0
    while x<1:x*=2;k-=1
    while x>2:x/=2;k+=1
    l,u=ln_bounds_unit(x);return F(k)+l/u2,F(k)+u/l2

def H(v):
    l=u=F(0)
    for x in v:
        assert x>=0
        if x:a,b=lg(x);l-=x*b;u-=x*a
    return l,u

def plus(a,b):return a[0]+b[0],a[1]+b[1]
def minus(a,b):return a[0]-b[1],a[1]-b[0]
def mul(a,c):return (a[0]*c,a[1]*c) if c>=0 else (a[1]*c,a[0]*c)
def ci_exact(p,e,f):
    a=p*e;b=(1-p)*f;c=p*(1-e);d=(1-p)*(1-f)
    return minus(H([a,b,c+d]),H([c,d,a+b]))
def de_exact(k,d,c):return minus(H([d]*k),H([d+(k-1)*c]+[d-c]*(k-1)))
def W_exact(n,p,e,f):
    q=1-p;ell=p*(1-e)+q*(1-f);s=1-ell
    R=mul(ci_exact(p,e,f),n)
    for k in range(2,n+1):
        db=p*e*(q*f)**(k-1)*ell**(n-k);cb=p*q**(n-1)*e*f**(k-1)*(1-f)**(n-k)
        de=p*(1-e)*(q*(1-f))**(k-1)*s**(n-k);ce=p*q**(n-1)*(1-e)*(1-f)**(k-1)*f**(n-k)
        R=plus(R,mul(minus(de_exact(k,de,ce),de_exact(k,db,cb)),comb(n,k)))
    return mul(R,F(1,n))

def sample_cap(e,f):
    data=[]
    for n in range(1,13):
        opt=minimize_scalar(lambda p:-W_rate(n,p,float(e),float(f)),bounds=(1e-8,1-1e-8),method='bounded',options={'xatol':1e-12})
        p=F(round(opt.x*10000),10000);data.append({'n':n,'p':str(p),'float_rate':W_rate(n,float(p),float(e),float(f))})
    best=max(data,key=lambda d:d['float_rate']);lo,hi=W_exact(best['n'],F(best['p']),e,f)
    assert hi-lo<F(1,10**18)
    return {'eta':[str(e),str(f)],'scans':data,'best':best,'certified_rate_interval_float': [float(lo),float(hi)],'certified_rate_decimal_enclosure':[str(F(lo.numerator*10**10//lo.denominator,10**10)),str(F(hi.numerator*10**10//hi.denominator+1,10**10))]}
cap1=sample_cap(F(4,5),F(1,10));cap2=sample_cap(F(99,100),F(1,5))
assert cap1['best']['n']>=2
# Positivity check on fixed two-mode inputs near pure, nonzero lower at a severe loss example.
# No exhaustive search or general capacity equality is claimed.
capacity={'W_reference':cap1,'W_R8_chip':cap2,'direct_stinespring_comparisons_n':[2,3,4]}

# D. Exact port extraction optimization and dimensional targets. Rates here in cycles/s MHz, angular rates are 2*pi times these.
gf=F(100);af=F(201,10);gf_loss=F(1,10);B=af+gf_loss;C=af+gf*gf/gf_loss
x2=B*C
xstar=sqrt(float(x2));xlo=F(int(xstar*10**6),10**6);xhi=xlo+F(1,10**6);assert xlo*xlo<x2<xhi*xhi
# Pmax=g²/[gamma*(B+C+2 sqrt(BC))]. exact rational enclosure.
plo=gf*gf/(gf_loss*(B+C+2*xhi));phi=gf*gf/(gf_loss*(B+C+2*xlo));assert 0<plo<phi<1
pmax=float((plo+phi)/2)
G=2*pi*float(gf)*1e6;a=2*pi*float(af)*1e6;gamma=2*pi*float(gf_loss)*1e6;x=2*pi*xstar*1e6;kapout=a+x
A=np.array([[-gamma,-G],[G,-kapout]]);start=np.array([1.,0.]);Pmat=solve_continuous_lyapunov(A.T,-np.diag([0.,2*x]));pint=float(start@Pmat@start);assert abs(pint-pmax)<1e-10
# exact analytic remaining useful probability through Gramian (floating numerical check)
rows=[]
for t_ns in [5,10,20,30,40,50,80,100]:
    state=expm(A*t_ns*1e-9)@start; tail=float(state@Pmat@state);remaining=float(state@state);assert -1e-13<=tail<=remaining+1e-13
    rows.append({'time_ns':t_ns,'extracted_probability':pint-tail,'residual_excitation':remaining,'remaining_useful_probability':tail})
c0=299792458.;lam=1550e-9;R=20e-6;ng=2.;freq=c0/lam;tau=2*pi*R*ng/c0
intrinsic_amp=exp(-a*tau);self_out=exp(-x*tau);power_out=1-self_out*self_out; xstore=2*pi*.1e6;power_store=-np.expm1(-2*xstore*tau);qload=2*pi*freq/(2*kapout)
# Ring amplitude recurrence at arbitrary phases, check power conservation including the intrinsic loss port.
ring_max_err=0.
for ph in np.linspace(-pi,pi,1001):
    z=np.exp(1j*ph);amp=(self_out-intrinsic_amp*z)/(1-self_out*intrinsic_amp*z)
    absorb=(1-self_out**2)*(1-intrinsic_amp**2)/abs(1-self_out*intrinsic_amp*z)**2
    ring_max_err=max(ring_max_err,abs(abs(amp)**2+absorb-1))
assert ring_max_err<1e-10
# No free heralding: extracted photon probability is common attenuation of both rails.
# Use strictly lower rational source efficiency certified above; monotonicity supplies valid achievable rate.
eff=F(int(float(plo)*100000),100000);assert eff<plo
qlo,qhi=ci_exact(F(57,160),eff*F(99,100),eff*F(1,5))
assert qlo>0
# upper R8 unchanged for cascaded source and rails; no claim exact capacity.
optical_energy=6.62607015e-34*freq
port={'g_MHz':float(gf),'a_MHz':float(af),'gamma_MHz':float(gf_loss),'x_star_squared_MHz2':str(x2),'x_star_MHz':xstar,'x_star_rational_enclosure':[str(xlo),str(xhi)],'Pmax':pmax,'Pmax_rational_enclosure':[str(plo),str(phi)],'lyapunov_probability':pint,'capture_curve':rows,'R_m':R,'ng':ng,'lambda_m':lam,'roundtrip_s':tau,'FSR_Hz':1/tau,'intrinsic_Q':2*pi*freq/(2*a),'loaded_Q_extract':qload,'storage_x_MHz_limit':.1,'storage_coupler_power_limit':float(power_store),'extraction_coupler_power':power_out,'required_power_dynamic_range_dB':10*log2(power_out/power_store)/log2(10),'intrinsic_roundtrip_power_loss':1-intrinsic_amp**2,'ring_passivity_residual':ring_max_err,'optical_photon_J':optical_energy,'source_efficiency_lower_rational':str(eff),'source_and_R8_rails_CI_lower':float(qlo),'ideal_optical_only_R8_upper_qubits_per_J':.4056852315/optical_energy,'reference_optical_only_source_lower_qubits_per_J':float(qlo)/optical_energy}
# Verify phase exponent convention and output maximum as a real port model, not a Maxwell field solve.
assert power_store<power_out<1 and qload>0

out={'version':'R9','environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'groups_passed':4,'harmonic_quantum_Maxwell':harmonic,'open_collective_mean_field':phase,'mixed_loss_capacity':capacity,'port_extraction':port,'disclaimer':'Fractions certify algebraic/logarithmic intervals; finite Lindblad simulation and ring/extraction waveforms are floating checks. No FEM/FDTD, measured chip or external specialist solver.'}
Path(__file__).with_name('results_r9.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))

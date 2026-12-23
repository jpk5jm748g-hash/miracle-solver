"""V8: exact rational certificates, independent local numerical diagnostics.
No actual device field solve, measured material, or external specialist run.
"""
import json, math, platform, sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, expm
from scipy.constants import c, m_e, e, hbar, epsilon_0
import mpmath as mp
P=Path(__file__).resolve().parent

def v7_audit():
    source=(P/'verify_v7.py').read_text()
    patched=source.replace('C=e*c/(2*hbar*w)*np.sqrt','bound_prefactor=e*c/(2*hbar*w)*np.sqrt').replace('cap=C/iv(0,alpha*amin/2)','cap=bound_prefactor/iv(0,alpha*amin/2)').replace('area_bound_prefactor=C,','area_bound_prefactor=bound_prefactor,')
    assert source!=patched
    ns={'__file__':str(P/'verify_v7.py'),'__name__':'v7corrected'};exec(compile(patched,'verify_v7.py','exec'),ns)
    prior=json.loads((P/'verification_v7.json').read_text())
    rows=[]
    for old in prior['geometry']:
        new=ns['geometry'](old['K_eV']); assert new['outer_Ez_residual']<1e-8
        assert abs(new['g_rad_per_s']/old['g_rad_per_s']-1)<1e-12
        rows.append(dict(K_eV=old['K_eV'],old_logged_residual=old['outer_Ez_residual'],corrected_residual=new['outer_Ez_residual'],g=new['g_rad_per_s']))
    return rows

def exact_gate(g,k):
    # Units delta=1. v:w:Omega = 40:399:401; gap=4.
    h=Q(40,399); b=Q(401,399)*g; x=Q(3,2)*g
    assert Q(2)+h*h/9<Q(9,4) and h/4<Q(3,2)
    assert Q(9,4)**2>5
    T=Q(11,7)/g # upper bound pi/(2g)
    eps=2*x+T*((Q(9,4)*b+g)*x+k*(1+2*x)/2)
    loss=k*b*b*T**3/3
    F=max(Q(0),1-loss-eps*eps)
    return dict(g_over_delta=str(g),kappa_over_delta=str(k),eps_upper=str(eps),survival_loss_upper=str(loss),F_lower_exact=str(F),F_lower=float(F),eps=float(eps),loss=float(loss))

def network_diagnostic(g,k,M=6):
    # Shared longitudinal recoil harmonic, d_n=n(n-1)/2. No fit to real Maxwell fields.
    ratio=40/399; G=4.; v=G*40/401; w=G*399/401
    hmat=np.array([[0,v,0],[v,0,w],[0,w,0.]])
    evals,U=eigh(hmat); assert np.max(np.abs(evals-[-4,0,4]))<1e-12
    coeff=g*(401/399)*U[0,:]; coeff[1]=abs(coeff[1]); assert abs(coeff[1]-g)<1e-12
    states=[(i,j,l) for i in range(M+1) for j in range(M+1-i) for l in range(M+1-i-j)]
    index={s:i for i,s in enumerate(states)}; N=np.array([sum(s) for s in states]); H=np.diag([n*(n-1)/2+np.dot(s,evals) for n,s in zip(N,states)])
    for s in states:
        for j in range(3):
            t=list(s);t[j]+=1;t=tuple(t)
            if t in index:
                H[index[t],index[s]]=H[index[s],index[t]]=coeff[j]*math.sqrt(t[j])
    T=math.pi/(2*g); initial=index[(0,0,0)]; target=index[(0,1,0)]
    # exact finite-dimensional no-jump exponential via diagonalization (normal lossless, nonnormal lossy)
    A=-1j*H-k*np.diag(N)/2
    vals,vec=np.linalg.eig(A); psi=vec@(np.exp(vals*T)*np.linalg.solve(vec,np.eye(len(N))[:,initial]))
    F=float(abs(psi[target])**2); exact=exact_gate(Q(str(g)),Q(str(k)))
    assert F+1e-9>=exact['F_lower']
    return dict(g_over_delta=g,kappa_over_delta=k,cutoff=M,dimension=len(N),F_diagnostic=F,norm2=float(np.vdot(psi,psi).real),eigen_residual=float(np.linalg.norm(A@vec-vec*vals)),certified_lower=exact['F_lower'])

def common_drive():
    r=1.; d=1/8.348832999099027; T=math.pi/2
    H=np.array([[0,1,1],[1,0,0],[1,0,d]])
    state=expm(-1j*H*T)[:,0]; bound=(1+math.sin(d*T))/2
    assert abs(state[1])**2<=bound+1e-12
    return dict(assumed_equal_vertices=True,detuning_over_g=d,deltaT=d*T,upper=bound,constant_drive_probability=float(abs(state[1])**2))

def sqrtb(q):
    S=10**30; n=isqrt(q.numerator*S*S//q.denominator); lo,hi=Q(n,S),Q(n+1,S);assert lo*lo<=q<hi*hi;return lo,hi

def metrology():
    u=Q(19,20); v=Q(99,100)**2; r=u*v; lam=Q(50)
    def J(m):
        A=u**m; k=1-A; C=4*m*m*v**m*A
        if lam*k>=C:return (Q(0),Q(0)),0.,0.,0.
        B=C/k**2; l,h=sqrtb((B-lam)*B*A); lo=B*(1+A)-lam-2*h; hi=B*(1+A)-lam-2*l
        x=math.sqrt(float(A/(1-lam/B))); s=(1-x)/float(k); F=float(C)*s*(1-s)/(1-float(k)*s)
        return (lo,hi),s,1-x,F
    M=100; rows={m:J(m) for m in range(1,M+1)}
    a,b=rows[25][0],rows[26][0]; mu=(b[0]-a[1],b[1]-a[0]); H=(a[0]-25*mu[1],a[1]-25*mu[0]); assert mu[0]>0 and H[0]>0
    other=max([Q(0)]+[rows[m][0][1]-m*mu[0] for m in rows if m not in (25,26)])
    tail=4*(M+1)**2*r**(M+1); assert r*Q(M+2,M+1)**2<1 and tail<H[0] and other<H[0]
    return dict(lambda_dose=50,mu_interval=list(map(str,mu)),intercept_interval=list(map(str,H)),mu=float(mu[0]),intercept=float(H[0]),strict_margin_lower=float(H[0]-max(other,tail)),last_scanned=M,tail_upper=float(tail),active=[dict(m=m,s=rows[m][1],dose=rows[m][2],F=rows[m][3]) for m in (25,26)],mean_passes=25.5,mean_dose=(rows[25][2]+rows[26][2])/2,mean_F=(rows[25][3]+rows[26][3])/2)

def covariant():
    from scipy.integrate import quad
    from scipy.special import erf
    # Dimensionless Gaussian r/sigma, U0=1/(2 sqrt(pi)) in Coulomb energy units.
    rho=lambda r: math.exp(-r*r/2)/(2*math.pi)**1.5
    field=lambda r:(erf(r/math.sqrt(2))-math.sqrt(2/math.pi)*r*math.exp(-r*r/2))/r**2 if r>1e-5 else math.sqrt(2/math.pi)*r/3
    U=quad(lambda r:field(r)**2*r*r/2,0,np.inf,epsabs=1e-10)[0]
    pressure_integral=-4*math.pi/3*quad(lambda r:r**3*rho(r)*field(r),0,np.inf,epsabs=1e-11)[0]
    assert abs(U-1/(2*math.sqrt(math.pi)))<1e-10 and abs(pressure_integral/U+1/3)<1e-10
    rows=[]
    for beta in [.1,.5,.8,.95]:
        gam=1/math.sqrt(1-beta*beta); ue=gam*(1+beta*beta/3); pe=gam*beta*4/3; um=1/(3*gam)
        assert abs(ue+um-gam*4/3)<1e-13
        rows.append(dict(beta=beta,EM_energy_over_U0=ue,c_EM_momentum_over_U0=pe,matter_energy_over_U0=um,total_energy_over_U0=ue+um))
    return dict(U_dimensionless=U,integrated_pressure_over_U0=pressure_integral/U,minimum_sigma_m=e*e/(6*math.pi**1.5*epsilon_0*m_e*c*c),boosts=rows)

def radiation():
    mp.mp.dps=65; C=mp.mpf(str(c)); m=mp.mpf(str(m_e)); E=mp.mpf(str(e)); eps0=mp.mpf(str(epsilon_0)); tau=E**2/(6*mp.pi*eps0*m*C**3)
    # prescribed collinear path, unconstrained Fmax; finite-time kinetic-minus-radiated objective.
    rows=[]
    for K,T in [(50000,mp.mpf('1.55e-8')),(50000,mp.mpf('1e-12')),(200000,mp.mpf('1e-12'))]:
        KJ=K*E; p0=mp.sqrt(KJ*(KJ+2*m*C*C))/C; A=tau/(m*T)
        p=mp.findroot(lambda p:p*C*C/mp.sqrt((m*C*C)**2+(p*C)**2)-2*A*(p0-p),(0,p0/100))
        rad=A*(p0-p)**2; rem=mp.sqrt((m*C*C)**2+(p*C)**2)-m*C*C
        rows.append(dict(K_eV=K,T_s=float(T),p_final_over_initial=float(p/p0),radiation_eV=float(rad/E),residual_K_eV=float(rem/E),loss_fraction=float((rad+rem)/KJ),sup_efficiency=str(1-(rad+rem)/KJ)))
    return dict(tau_e_s=float(tau),cases=rows)

if __name__=='__main__':
    cert=[exact_gate(Q(1,1000),Q(1,10**8)),exact_gate(Q(1,10000),Q(1,10**11)),exact_gate(Q(1,100000),Q(1,10**14))]
    data=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__,platform=platform.platform()),scope='Regulated analytic models; no full device certification',v7_correction=v7_audit(),common_drive=common_drive(),gate_certificates=cert,network_checks=[network_diagnostic(.01,1e-5,4),network_diagnostic(.001,1e-8,5),network_diagnostic(.001,1e-8,7)],covariant=covariant(),radiation=radiation(),metrology=metrology())
    (P/'verification_v8.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))

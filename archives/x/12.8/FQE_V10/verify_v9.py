"""V9 local computations: analytic certificates evaluated with nominal SI constants;
finite matrix checks and rational calculations, not full-wave or full QED runs."""
import json, math, platform, sys
from pathlib import Path
from fractions import Fraction
import numpy as np
import scipy
from scipy.constants import c, m_e, e, hbar, epsilon_0
from scipy.linalg import expm
from scipy.integrate import quad
from scipy.special import erf
from numpy.polynomial.laguerre import laggauss
import mpmath as mp
P=Path(__file__).resolve().parent
mp.mp.dps=60
old=json.loads((P/'verification_v8.json').read_text())

def packet():
    mc2=mp.mpf(str(m_e))*mp.mpf(str(c))**2/mp.mpf(str(e)); E=mc2+50000
    p=mp.sqrt(E**2-mc2**2); Q=p-mp.sqrt((E-1)**2-mc2**2)
    de=mp.sqrt(mc2**2+(p-2*Q)**2)-E+2
    delta=float(de)*e/hbar; q=float(Q)*e/c; v=c*float(p/E); w=e/hbar
    rows=[]
    for r in old['gate_certificates']:
        g=float(Fraction(r['g_over_delta']))*delta; k=float(Fraction(r['kappa_over_delta']))*delta
        b=g*401/399; T=math.pi/(2*g); B=q/(m_e*hbar)*(b*T*T/2+b*b*T**3/3)
        F0=float(Fraction(r['F_lower_exact'])); sigma=(math.sqrt(F0)-math.sqrt(.99))/B
        assert sigma>0
        release_rate=1000*k; Tr=10/(k+release_rate); R=release_rate/(k+release_rate)*(-math.expm1(-10))
        # Alternative gated port: half the storage loss budget is reserved for residual port loss.
        ki=k/2; off=k/2; on=.01*delta; Tf=10/(ki+on); Rf=on/(ki+on)*(-math.expm1(-10))
        sf=(math.sqrt(F0)-math.sqrt(.99/Rf))/B
        rows.append(dict(g=g,delta=delta,kappa=k,T=T,length=v*T,Q_quality=w/k,velocity=v,momentum_transfer=q,recoil_eV=float(de),sigma_p_max_99=sigma,linearized_sigma_E_eV=v*sigma/e,sigma_z_min=hbar/(2*sigma),sigma_z_over_length=hbar/(2*sigma*v*T),release_time=Tr,R=R,ideal_central_gate_and_release_lower=F0*R,packet_gate_and_release_lower=.99*R,fast_release=dict(kappa_i=ki,kappa_off_max=off,kappa_on=on,extinction_min_dB=10*math.log10(on/off),internal_Q=w/ki,release_time=Tf,R=Rf,central_total_lower=F0*Rf,packet_sigma_energy_eV_for_99_combined=v*sf/e)))
    return rows

def packet_test():
    # finite 3-mode test, quadratic recoil energy plus p-dependent linear detuning;
    # dimensionless g=1 and delta=100. no physical field solve.
    from itertools import product
    M=4; states=[s for s in product(range(M+1),repeat=3) if sum(s)<=M]; idx={s:i for i,s in enumerate(states)}
    N=np.array([sum(s) for s in states]); b=401/399; h=40/399/math.sqrt(2)
    H=np.diag([50*n*(n-1)+400*(s[2]-s[0]) for s,n in zip(states,N)]).astype(float)
    for i,s in enumerate(states):
        for j,g in enumerate([h,1,h]):
            u=list(s);u[j]+=1;u=tuple(u)
            if u in idx:H[i,idx[u]]=H[idx[u],i]=g*math.sqrt(u[j])
    T=math.pi/2; k=.0001; initial=np.eye(len(states))[:,idx[(0,0,0)]]
    state=lambda x:expm((-1j*(H+x*np.diag(N))-k*np.diag(N)/2)*T)@initial
    ref=state(0); rows=[]
    for x in [-.1,-.01,.01,.1]:
        diff=np.linalg.norm(state(x)-ref); bound=abs(x)*(b*T*T/2+b*b*T**3/3)
        assert diff<=bound+1e-10;rows.append(dict(detuning=x,observed_norm_difference=diff,bound=bound))
    return rows

def ports():
    # Exact ideal port projection and finite one-excitation diagnostics;
    # normalize total ideal release rate to one, gap=4e5 approximately.
    a=399/401; b=40/401; z=np.array([a,0,-b]); assert abs(z@z-1)<1e-15
    rows=[]
    for gap,ki in [(4e5,1/1001),(400/(1+5e-7),5e-7/(1+5e-7))]:
      M=np.array([[0,gap*b,0],[gap*b,0,gap*a],[0,gap*a,0]])
      ke=1-ki; T=10.; R=ke*(-math.expm1(-T))
      for ph in [0,.001,.01,.1]:
        u=np.array([a,0,-b*np.exp(1j*ph)]); ov=np.vdot(u,z); u=u*np.exp(1j*np.angle(ov)); ct=abs(ov); st=2*a*b*abs(math.sin(ph/2))
        A=-1j*M-(ki*np.eye(3)+ke*np.outer(u,u.conj()))/2
        vals,U=np.linalg.eig(A); coef=np.sqrt(ke)*(u.conj()@U)*np.linalg.solve(U,z)
        integ=lambda l:np.expm1(l*T)/l if abs(l)>1e-14 else T
        out=sum(coef[i]*coef[j].conjugate()*integ(vals[i]+vals[j].conjugate()) for i in range(3) for j in range(3)).real
        overlap=sum(coef[i]*math.sqrt(ke/R)*integ(vals[i]-.5) for i in range(3))
        bound=max(0,math.sqrt(R)-math.sqrt(ke*T)*st-(1-ct)*math.sqrt(R))**2
        assert abs(overlap)**2+1e-9>=bound and out+1e-9>=abs(overlap)**2
        rows.append(dict(gap_over_total_loss=gap,phase_rad=ph,instantaneous_target_fraction=ct**2,desired_temporal_mode_probability=float(abs(overlap)**2),analytic_lower=bound,total_port_probability=float(out)))
    return rows

def radiation():
    # Dimensionless proper time u=s/T, prescribed rapidity derivative -A exp(-u^2/2).
    # m=c=T=1; t_e/T=r. Verify exact LAD energy balance on the full Gaussian history.
    y0=.5; A=.15; yr=lambda u:y0-A*math.sqrt(math.pi/2)*(1+erf(u/math.sqrt(2)))
    ydot=lambda u:-A*math.exp(-u*u/2)
    ydd=lambda u:-u*ydot(u)
    rows=[]
    for r in [.1,.01,.001]:
        f=lambda u:ydot(u)-r*ydd(u)
        work=quad(lambda u:f(u)*math.sinh(yr(u)),-12,12,epsabs=1e-13)[0]
        rad=quad(lambda u:r*ydot(u)**2*math.cosh(yr(u)),-12,12,epsabs=1e-13)[0]
        dk=math.cosh(yr(12))-math.cosh(yr(-12)); err=abs(work-rad-dk);assert err<1e-12
        nodes,weights=laggauss(64); maxerr=0
        for u in [-2,-1,0,1,2]:
            restored=sum(w*f(u+r*x) for x,w in zip(nodes,weights));maxerr=max(maxerr,abs(restored-ydot(u)))
        assert maxerr<1e-12
        rows.append(dict(tau_over_T=r,work=work,kinetic_change=dk,radiated_energy=rad,balance_residual=err,nonrunaway_convolution_residual=maxerr))
    return rows

def cascade():
    N=50000; rows=[]
    for row in old['gate_certificates']:
        p=mp.mpf(Fraction(row['F_lower_exact']).numerator)/Fraction(row['F_lower_exact']).denominator
        rows.append(dict(stage_probability_lower=float(p),all_steps_lower=float(p**N),mean_kinetic_fraction_lower=float(p*(1-p**N)/(N*(1-p)))))
    required=mp.mpf('.99')**(mp.mpf(1)/N)
    root=mp.findroot(lambda x:x*(1-x**N)/(N*(1-x))-mp.mpf('.99'),(mp.mpf('.9999995'),mp.mpf('.9999997')))
    return dict(N=N,rows=rows,required_stage_for_all_99=float(required),required_stage_for_mean_99=float(root))

def metrology():
    eta=Fraction(19,20); J=4*eta/(1-eta)**2; assert J==1520
    # independent finite-channel Kraus checks
    th=.37; s=float(eta); K0=np.array([[1,0],[0,math.sqrt(s)*np.exp(1j*th)],[0,0]])
    K1=np.array([[0,0],[0,0],[0,math.sqrt(1-s)*np.exp(-1j*s*th/(1-s))]])
    d0=K0.copy();d0[0,0]=0;d0*=1j;d1=-1j*s/(1-s)*K1
    B=K0.conj().T@d0+K1.conj().T@d1; A=d0.conj().T@d0+d1.conj().T@d1
    assert np.linalg.norm(B)<1e-12 and np.linalg.norm(A-np.diag([0,s/(1-s)]))<1e-12
    D=old['metrology']['mean_dose'];F=old['metrology']['mean_F'];return dict(per_absorption_bound=str(J),dose=D,adaptive_QFI_upper=float(J)*D,V8_achieved_F=F,Kraus_beta_residual=float(np.linalg.norm(B)))

if __name__=='__main__':
    data=dict(scope='Analytic and reduced-model calculations only',environment=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,mpmath=mp.__version__),packet=packet(),packet_checks=packet_test(),ports=ports(),radiation=radiation(),cascade=cascade(),metrology=metrology())
    (P/'verification_v9.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))

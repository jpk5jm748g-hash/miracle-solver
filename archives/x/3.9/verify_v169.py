#!/usr/bin/env python3
"""V169 independent deterministic equations and Fourier character checks.
These are algebra/differential diagnostics, not thermodynamic-limit proofs.
"""
from pathlib import Path
import json, math
import numpy as np

NU2, OM2, G, T = 0.64, 1.69, 0.41, 1.0

def f(r): return OM2*r + G*r**3
def fp(r): return OM2 + 3*G*r**2
def potential(r): return OM2*r*r/2 + G*r**4/4

def hamiltonian_force(q):
    b=NU2*q.copy()
    for a in range(3):
        r=np.roll(q,-1,axis=a)-q
        fe=f(r)
        b+=np.roll(fe,1,axis=a)-fe
    return -b

def local_energy(q,p):
    h=(p*p+NU2*q*q)/2
    for a in range(3):
        r=np.roll(q,-1,axis=a)-q
        h+=0.5*(potential(r)+np.roll(potential(r),1,axis=a))
    return h

def current(q,p,a):
    return -0.5*(p+np.roll(p,-1,axis=a))*f(np.roll(q,-1,axis=a)-q)

def Lj_edge(q,p,a):
    b=-hamiltonian_force(q)
    r=np.roll(q,-1,axis=a)-q
    return 0.5*(b+np.roll(b,-1,axis=a))*f(r) - 0.5*(np.roll(p,-1,axis=a)**2-p*p)*fp(r)

def gradpsi(psi,a):return np.roll(psi,-1,axis=a)-psi

def B(q,p,psi):return float(np.sum(psi*local_energy(q,p)))
def A(q,p,psi):return float(sum(np.sum(gradpsi(psi,a)*current(q,p,a)) for a in range(3)))
def LA(q,p,psi):return float(sum(np.sum(gradpsi(psi,a)*Lj_edge(q,p,a)) for a in range(3)))

def conditional_var_A(q,psi):
    """Integrate the true physical currents against exact Gibbs momentum Gaussian."""
    coef=np.zeros_like(q)
    for a in range(3):
        r=np.roll(q,-1,axis=a)-q
        w=gradpsi(psi,a)*f(r)
        coef+=w+np.roll(w,1,axis=a)
    return float(0.25*T*np.sum(coef**2))

def conditional_power_Jk(q,k):
    """Exact momentum contraction for physical Fourier edge current."""
    r=np.roll(q,-1,axis=0)-q
    ff=f(r)
    n=q.shape[0]
    grid=np.arange(n)[:,None,None]
    phase=np.exp(1j*k*grid)
    coef=phase*ff + np.roll(phase*ff,1,axis=0)
    return float(0.25*T*np.sum(np.abs(coef)**2))

def constants():
    D=2*T/NU2;beta=1/T
    CH=NU2+6*OM2+36*G*T/NU2
    B_W=OM2**2*D+6*OM2*G*D**2+15*G**2*D**3
    C0=5*T*T/2+72*T*B_W/NU2
    CE=3*T*B_W
    cE=OM2**2/(12*beta**2*CH)
    c83=OM2**2/(2*beta**2*(2*CH-NU2))
    w4=3**.25*OM2*D**.5+10395**.25*G*D**1.5
    wp4=OM2+3*105**.25*G*D
    x4=3**.25*math.sqrt(NU2*T)+6*w4
    qstar=(NU2+6*wp4)*w4+x4*wp4+6*G*T*D**.5
    C4=588*T/NU2*qstar*qstar+12*T*T*wp4*wp4
    return {'V11_c_E':cE,'V83_c_83':c83,'V12_C_E':CE,
            'V12_C_0':C0,'V12_C4_energy':C4,
            'improvement_in_second_moment':c83/cE,
            'improvement_in_memory_at_eta_1':(c83/cE)**2*(CE+C4)/(c83+C4),
            'old_t_down':math.sqrt(3*cE/C4),
            'improved_t_169':math.sqrt(3*c83/C4),
            'time_window_factor':math.sqrt(c83/cE)}


rng=np.random.default_rng(169)
checks=0; max_abs=0.0; max_rel=0.0
examples=[]
for n in (3,4,5,7):
    x=np.arange(n)[:,None,None]
    for ell in (1,2):
        k=2*np.pi*ell/n
        L=n//math.gcd(n,ell)
        if L<3:continue
        for rep in range(22):
            q=rng.normal(0,.34,(n,n,n))
            p=rng.normal(0,.51,(n,n,n))
            theta=rng.uniform(-np.pi,np.pi)
            psi=np.broadcast_to(np.cos(k*x+theta),(n,n,n)).copy()
            delta=2.0e-6
            force=hamiltonian_force(q)
            a=A(q,p,psi); la=LA(q,p,psi)
            bder=(B(q+delta*p,p+delta*force,psi)-B(q-delta*p,p-delta*force,psi))/(2*delta)
            ader=(A(q+delta*p,p+delta*force,psi)-A(q-delta*p,p-delta*force,psi))/(2*delta)
            checks+=2
            for v,w in [(a,bder),(la,ader)]:
                absdiff=abs(v-w);reldiff=absdiff/max(1,abs(v),abs(w))
                max_abs=max(max_abs,absdiff);max_rel=max(max_rel,reldiff)
                assert reldiff<5e-7,('flow derivative',n,ell,v,w)
            j=current(q,p,0)
            phase=np.exp(1j*k*x)
            jk=np.sum(j*phase)
            acomplex=np.real(np.exp(1j*theta)*(np.exp(1j*k)-1)*jk)
            checks+=1
            err=abs(a-acomplex)/max(1,abs(a),abs(acomplex))
            max_rel=max(max_rel,err)
            assert err<1e-11,('character',n,ell,a,acomplex)
            gamma=sum(np.sum(gradpsi(psi,axis)**2) for axis in range(3))
            expected=2*n**3*np.sin(k/2)**2
            checks+=1
            assert abs(gamma-expected)<1e-10*max(1,gamma)
            # Exact momentum conditional covariance after exhaustive translation orbit
            # removes all nonzero twice-wavevector characters (L>=3).
            ca=sum(conditional_var_A(np.roll(q,s,axis=0),psi) for s in range(n))/n
            cj=conditional_power_Jk(q,k)
            ctarget=2*np.sin(k/2)**2*cj
            err=abs(ca-ctarget)/max(1,abs(ca),abs(ctarget))
            max_rel=max(max_rel,err)
            checks+=1
            assert err<1e-11,('orbit moment identity',n,ell,ca,ctarget)
            if rep==0:examples.append({'N':n,'ell':ell,'L':L,'A':a,'LA':la,'conditional_local_A2_orbit':ca,'conditional_Jk_power':cj})

out={
  'version':'V169', 'date_kst':'2026-11-05', 'model':'original deterministic 3D pinned quartic',
  'parameters':{'nu_squared':NU2,'Omega_squared':OM2,'g':G,'T':T},
  'theorem':'strict cross-ledger improvement of inherited Liouvillian, Mori and fast-mode bounds',
  'analytic_proof':'V169_CROSS_LEDGER_SHARPENING_ADDITION.tex',
  'finite_graph_N':[3,4,5,7],
  'tests':{'total_checks':checks,'max_abs_diagnostic':max_abs,
           'max_relative_diagnostic':max_rel, 'result':'PASS'},
  'explicit_constants':constants(),
  'examples':examples,
  'note':'Algebraic/deterministic differential diagnostics; new bound derives from the inherited V12, V21, V22, V83 analytic theorems.',
  'physical_DC_status':'NOT_CLOSED',
  'nonlinear_Fourier_N2_status':'NOT_CLOSED'
}
c=constants()
assert c['improvement_in_second_moment']>3
assert c['V12_C_E']>c['V83_c_83']
for eta in np.geomspace(1e-7,1e7,101):
    improved=(eta*c['V83_c_83']**2/(c['V12_C_0']*(eta**2*c['V83_c_83']+c['V12_C4_energy'])))
    old=(eta*c['V11_c_E']**2/(c['V12_C_0']*(eta**2*c['V12_C_E']+c['V12_C4_energy'])))
    assert improved>9*old
    checks+=1
out['tests']['total_checks']=checks
out['tests']['cross_ledger_regulator_checks']=101
Path(__file__).with_name('V169_VERIFICATION.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
print(json.dumps({k:out[k] for k in ('tests','explicit_constants')},indent=2))

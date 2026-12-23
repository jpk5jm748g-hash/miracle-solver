#!/usr/bin/env python3
"""Independent exact tensor polynomial checks and angular finite-difference tests."""
import sys, json, math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from casimir_torque_numeric import *
import sympy as sp

def angular_coeffs(d_m=2e-6,temp=300.,m=1,Ns=128,Nr=32,Nt=128,N=24):
    xx,yy,zz,ny,nz,nx,wx=ribbon_nodes(Ns,Nr,Nt,m=m)
    dx=d_m-xx;dy=-yy;dz=-zz;rr=np.sqrt(dx**2+dy**2+dz**2)
    hx=dx/rr;hy=dy/rr;hz=dz/rr;ndoth=nx*hx+ny*hy+nz*hz
    syy,szz,syz=0.,0.,0.
    for j in range(N+1):
        xi=2*math.pi*KB*temp*j/H_BAR;x=xi*rr/C0
        ef=np.exp(-x)/rr**3; aa=a_poly(x);bb=3+3*x+x*x
        Ay=ef*(bb*ndoth*hy-aa*ny);Az=ef*(bb*ndoth*hz-aa*nz)
        factor=lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)*(.5 if j==0 else 1)
        syy+=factor*float(np.dot(wx,Ay**2));szz+=factor*float(np.dot(wx,Az**2));syz+=factor*float(np.dot(wx,Ay*Az))
    pref=KB*temp*chi_a/(4*math.pi)*beta_b
    return {'torque_sin2_Nm':pref*(szz-syy),'torque_cos2_Nm':pref*2*syz,
        'free_energy_pref':pref, 'Syy_m_minus3':syy,'Szz_m_minus3':szz,'Syz_m_minus3':syz}

def main(out):
    x=sp.symbols('x',nonnegative=True)
    aa=1+x+x**2;bb=3+3*x+x**2
    I13=sp.integrate(sp.exp(-2*x)*aa**2,(x,0,sp.oo))
    I23=sp.integrate(sp.exp(-2*x)*(2*aa**2+(bb-aa)**2),(x,0,sp.oo))
    assert I13==sp.Rational(13,4)
    assert I23==sp.Rational(23,2)
    # angular tensor M_{m}: n(s)=cos(s/2) er + m sin(s/2) ez
    t=sp.symbols('t',real=True)
    for m in (-1,1):
        n=sp.Matrix([sp.cos(t/2)*sp.cos(t),sp.cos(t/2)*sp.sin(t),m*sp.sin(t/2)])
        M=sp.simplify(sp.integrate(n*n.T,(t,0,2*sp.pi))/(2*sp.pi))
        expected=sp.Matrix([[sp.Rational(1,4),0,0],[0,sp.Rational(1,4),sp.Rational(m,4)],[0,sp.Rational(m,4),sp.Rational(1,2)]])
        assert M==expected,(M,expected)
    checks={'retarded_transverse_integral_exact':str(I13),'isotropic_coefficient_integral_exact':str(I23)}
    coeffs=[]
    for d in (2.,4.,6.):
        p=angular_coeffs(d*1e-6)
        mneg=angular_coeffs(d*1e-6,m=-1)
        p['d_um']=d
        p['m_reversal_sin_error_Nm']=p['torque_sin2_Nm']-mneg['torque_sin2_Nm']
        p['m_reversal_cos_error_Nm']=p['torque_cos2_Nm']+mneg['torque_cos2_Nm']
        dip=dipole_born_thermal(d*1e-6,300)[0]
        p['dipole_tau0_Nm']=dip
        p['full_to_dipole_ratio']=p['torque_cos2_Nm']/dip
        print('ANGULAR',p,flush=True)
        assert abs(p['m_reversal_sin_error_Nm'])<1e-12*abs(p['torque_cos2_Nm'])
        assert abs(p['m_reversal_cos_error_Nm'])<1e-12*abs(p['torque_cos2_Nm'])
        assert abs(p['torque_cos2_Nm']-ribbon_born_torque(d*1e-6,300,128,32,128,m=1)[0])<1e-12*abs(p['torque_cos2_Nm'])
        coeffs.append(p)
    checks['angular']=coeffs
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    (out/'verification.json').write_text(json.dumps(checks,indent=2)+'\n')
if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 'results')

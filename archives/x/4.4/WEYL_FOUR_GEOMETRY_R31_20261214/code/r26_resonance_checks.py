"""Exact finite-path checks and abstract measure diagnostics for R26.
No fixed-disorder dc extrapolation, and no ill-conditioned eigenpair claim.
"""
from r24_hermite_moments import Z, ZM, ONE, ZERO, DIRS, hop, mat, sc, insert, plus
from fractions import Fraction as Q
from math import log, sqrt, pi, exp, ceil
from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
I=(ONE,ZERO,ZERO,ONE)

def path_check(d,x0):
    # Exact scaled kernel: every bond carries 2h; every intermediate onsite -4 sigma_z.
    a=(x0,0,0); b=(x0,0,d); endpoints={a,b}; q=2*d
    def inside(p):
        x,y,z=p
        return abs(x-x0)+abs(y)+max(0,-z,z-d)<=q
    row={}
    for j,sg,e in DIRS:
        p=plus(a,e)
        if p not in endpoints and inside(p):insert(row,p,hop(a[0],j,sg))
    coeff=[]
    for n in range(d):
        out=ZM
        for j,sg,e in DIRS:
            p=plus(b,e)
            # Row at p, column b uses the opposite direction.
            if p in row:
                from r24_hermite_moments import add
                out=add(out,mat(row[p],hop(p[0],j,-sg)))
        coeff.append(out)
        if n<d-2:assert out==ZM
        if n==d-2:assert out==I
        nxt={}
        for p,A in row.items():
            insert(nxt,p,mat(A,sc(Z,(-4,0))))
            for j,sg,e in DIRS:
                r=plus(p,e)
                if r not in endpoints and inside(r):insert(nxt,r,mat(A,hop(p[0],j,sg)))
        row=nxt
    return {'d':d,'magnetic_origin':x0,'leading_scaled_coefficient':coeff[d-2],'lower_orders_zero':True,'next_coefficient':coeff[d-1]}

def constants_check(d):
    M=4096*32**d; b=Q(1,2**d*M**(d-1)); delta=b/512; q=2*d
    # Exact rational comparisons used in proof; E <= 2b.
    tail=Q(25*7**(d-1)*2**d,1)/(M*(1-Q(7,M)))
    shift=25*(2*b+delta)/((M-7-2*b-delta)*(M-7)*b)
    exterior=Q(50*8**(q-1)*2**(2*d),M*M)
    high=5/(M-7-delta-2*b)
    assert tail < Q(1,512) and shift < Q(1,512) and exterior < Q(1,128) and high < Q(1,512)
    align2=2*(Q(1,252)**2+high**2)
    assert align2<Q(1,128**2)
    # projection loss <= b/14; cluster current >= (31/16)*(d/2 - 5d/128) b.
    current=Q(31,16)*(Q(d,2)-Q(5*d,128))-Q(1,14)
    assert current>1
    N=sum(abs(x)+abs(y)+max(0,-z,z-d)<=q for x in range(-q,q+1) for y in range(-q,q+1) for z in range(-q,d+q+1))
    assert N<= (5*d+1)**3
    return {'d':d,'M_min':str(M),'b_max':str(b),'N':N,'tail_over_b':float(tail),'energy_shift_over_b':float(shift),'exterior_over_b_squared':float(exterior),'certified_current_over_b':float(current)}

def ray_check():
    # symmetric unit mass on the four same-sign rays, u in (0,1).
    # g_epsilon = triangular symmetric normalized mollifier.
    eps_values=[.25,.025,.0025,.00025]
    out=[]
    for eps in eps_values:
        # Evaluate using u=eps*x so arbitrarily small eps is harmless.
        def F(x):
            z=min(1,max(0,x));return z-z*z/2
        def qscaled(x):return (F(2*x)-F(x))/x if x else 1.
        mass=quad(qscaled,0,1,points=[.5],epsabs=1e-12)[0]/2
        first=eps*quad(lambda x:x*qscaled(x),0,1,points=[.5],epsabs=1e-12)[0]/2
        assert abs(mass-log(2)/4)<1e-12
        assert first<=eps*mass
        out.append({'epsilon':eps,'mass':mass,'first_frequency_moment':first})
    for z in [.2,.02,.002,-.002]:
        az=abs(z);mass=quad(lambda u:1/(4*u),az/2,az)[0]
        assert abs(mass-log(2)/4)<1e-12
    return {'m_at_zero':log(2)/4,'diagonal_joint_mass':0,'smooth_checks':out}

def tangent_checks():
    # Homogeneous quadratic tangent measure with nonconstant angular density.
    # F(x,y)=1+0.5*(x+y)^2/(x*x+y*y), away from origin; symmetric and positive.
    # In straddling triangle x=-u*w,y=(1-u)*w, frequency density is constant.
    fun=lambda u:1+.5*(1-2*u)**2/(u*u+(1-u)**2)
    L=quad(fun,0,1,epsabs=1e-12)[0]
    expected=2-pi/4 # check algebra: ratio=(1-2u)^2/(u^2+(1-u)^2)=2-1/(u^2+(1-u)^2); integral pi/2
    assert abs(L-expected)<1e-12
    # Bounded density but oscillatory infrared slope (same as optical density on straddling triangle).
    # f(w)=1+0.5 sin(log(1/w)); primitive/r=1+(sin L+cos L)/4.
    osc=[]
    for L0 in [2*pi,2*pi+pi,4*pi,4*pi+pi]:
        r=exp(-L0); val=1+(np.sin(L0)+np.cos(L0))/4
        numerical=quad(lambda u:1+.5*np.sin(L0-log(u)),0,1,epsabs=1e-9,limit=300)[0]
        assert abs(val-numerical)<1e-8
        osc.append({'r':r,'ratio':float(val)})
    return {'nonconstant_angular_tangent_slope':L,'expected':expected,'oscillatory_checks':osc}

def clean_bloch_check():
    # qz=pi/2, magnetic cell four sites, transverse k=0.
    from r24_hermite_moments import T, PH
    def cm(a):return np.array([complex(*v) for v in a]).reshape(2,2)/2
    sz=np.diag([1.,-1.]);H=np.kron(np.eye(4),-2*sz).astype(complex)
    for x in range(4):
        sl=slice(2*x,2*x+2); nx=(x+1)%4; sx=slice(2*nx,2*nx+2)
        tx=cm(T[0]);ty=cm(hop(x,1,1))
        H[sl,sx]+=tx;H[sx,sl]+=tx.conj().T;H[sl,sl]+=ty+ty.conj().T
    K=-np.kron(np.eye(4),sz)
    E,U=np.linalg.eigh(H);vel=np.real(np.einsum('ij,ij->j',U.conj(),K@U))
    assert abs(np.trace(H@K).real-16)<1e-12
    assert max(abs(vel))>=1/3 and np.max(abs(E))<=6+1e-12
    return {'eigenvalues':E.tolist(),'diagonal_velocities':vel.tolist(),'max_velocity':float(max(abs(vel))),'trace_HK':float(np.trace(H@K).real)}

if __name__=='__main__':
    path=[path_check(d,x) for d in [2,4,6,8] for x in range(4)]
    const=[constants_check(d) for d in [2,4,6,8,16]]
    obj={'scope':'Exact Gaussian-integer paths and rational inequalities; scalar quadrature and clean Bloch diagonalization are floating-point diagnostics. No metallic dc proof or eigenvalue computation at the very small resonance energies.', 'paths':path,'constants':const,'ray_example':ray_check(),'tangent_examples':tangent_checks(),'clean_bloch':clean_bloch_check()}
    (ROOT/'data/r26_verification.json').write_text(json.dumps(obj,indent=2)+'\n')
    print('PASS',len(path),'exact path groups;',len(const),'rational constant groups; ray, tangent, clean Bloch checks')

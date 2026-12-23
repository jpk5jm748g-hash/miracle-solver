"""V16 elementary rational checks and finite-matrix numerical diagnostics.
No specialist solver, continuum viscosity, or measured data.
"""
from fractions import Fraction as F
from pathlib import Path
import itertools, json, math
import numpy as np
OUT=Path(__file__).resolve().parent

def screening_constants():
    d=F(1,96); eps=F(1,256)
    assert 6*d+8*eps<F(1,8)
    g=(F(1,2)-5*eps-3*d)/6
    assert g>F(1,16)
    # case |sin u|<=1/4 and its complement, in the proof
    assert 4*(F(15,16)-F(3,4)-F(1,16))==F(1,2)
    assert 4*(1-F(13,16)**2-F(1,16))>F(1,2)
    # beta=1, using pi>3, pi+log3<6, exp(d)<2
    j=F(128,3); jp=F(16,3)*(64*(96+F(3,2))+512*586)
    A=2*j; D=2*jp+j
    C=6*A+2*d*D+16/d**2
    radius=F(1,500000)
    assert C*radius<F(1,2) and radius<d/2
    return {'energy_strip':str(d),'transfer_box_halfwidth':str(eps),
            'derivative_lower':str(g),'J_upper':str(j),'Jprime_upper':str(jp),
            'Pi_lipschitz_upper':str(C),'screening_radius':str(radius),
            'dielectric_perturbation_upper':float(C*radius),'beta':1,'Vmax':1}

def geometry_check():
    rng=np.random.default_rng(1601)
    n=200000
    k=rng.uniform(-np.pi,np.pi,(n,2))
    q=np.array([np.pi,np.pi/2])+rng.uniform(-1/256,1/256,(n,2))
    f=lambda k:1+np.exp(1j*k[:,0])+np.exp(1j*k[:,1])
    p=f(k); pp=f(k+q); x,y=(k+q/2).T
    a,b,c=np.sin(q[:,0]/2),np.sin(q[:,1]/2),np.sin((q[:,0]-q[:,1])/2)
    sq=-4*(a*np.sin(x)+b*np.sin(y)+c*np.sin(x-y))
    err=float(np.max(np.abs(np.abs(pp)**2-np.abs(p)**2-sq)))
    assert err<3e-14
    strip=np.abs(np.abs(pp)-np.abs(p))<=1/96
    def df(k):return 1j*(np.exp(1j*k[:,0])+.5*np.exp(1j*k[:,1]))
    dif=np.real(np.conj(pp)*df(k+q)/np.abs(pp)-np.conj(p)*df(k)/np.abs(p))
    assert np.count_nonzero(strip)>100
    assert np.min(np.abs(dif[strip]))>1/16
    assert np.min(np.minimum(np.abs(p[strip]),np.abs(pp[strip])))>1/32
    assert np.min(np.abs(pp)+np.abs(p))>1/96
    return {'random_samples':n,'in_strip':int(np.count_nonzero(strip)),
            'min_abs_directional_derivative_in_strip':float(np.min(np.abs(dif[strip]))),
            'min_leg_energy_in_strip':float(np.min(np.minimum(np.abs(p[strip]),np.abs(pp[strip])))),
            'max_squared_energy_identity_error':err,
            'interpretation':'floating-point diagnostic; analytic proof covers the complete box'}

def energy_cancellation():
    # Check exact Lipschitz cancellation for phi(E)=E^2, energies [-3,3].
    count=0; maxratio=F(0)
    vals=[F(i,4) for i in range(-12,13)]
    for a,b,c in itertools.product(vals,repeat=3):
        d=a+b-c
        if abs(d)>3: continue
        E=c-a; delta=a*a+b*b-c*c-d*d
        assert abs(delta)<=12*abs(E)
        if E: maxratio=max(maxratio,abs(delta/E))
        count+=1
    # exact angular counterexample: h(p)=-1,h(p')=1, even h
    return {'rational_energy_cases':count,'largest_abs_delta_over_transfer':str(maxratio),
            'Lipschitz_constant':6,'angular_counterexample_delta':-4}

def dressed():
    rng=np.random.default_rng(1602)
    n=14; rows=[]; maxerr=0.; count=0
    for j in range(12):
        D=np.diag(rng.uniform(-2,2,n)); B=(rng.normal(size=(n,2))+1j*rng.normal(size=(n,2)))/np.sqrt(n)
        C=(rng.normal(size=(n,3))+1j*rng.normal(size=(n,3)))/np.sqrt(n)
        J=rng.normal(size=(3,3)); J=(J+J.T)/2
        for e in (.03,.1,.4,1.):
            R=np.diag(1/(e+1j*np.diag(D))); H=C.conj().T@R@C
            norm=lambda x:float(np.linalg.norm(x,2))
            lam=.25/(1+norm(J)*norm(H))
            exact=B.conj().T@np.linalg.solve(e*np.eye(n)+1j*(D+lam*C@J@C.conj().T),B)
            base=B.conj().T@R@B
            approx=base-1j*lam*(B.conj().T@R@C)@J@np.linalg.solve(np.eye(3)+1j*lam*H@J,C.conj().T@R@B)
            bound=lam*norm(J)*norm(B.conj().T@R@C)*norm(C.conj().T@R@B)/(1-lam*norm(J)*norm(H))
            err=norm(exact-approx); delta=norm(exact-base)
            assert err<1e-11 and delta<=bound+1e-11
            maxerr=max(maxerr,err);count+=1
            rows.append({'case':j,'e':e,'lambda':lam,'actual_difference':delta,'bound':bound,'identity_error':err})
    return {'cases':count,'max_identity_error':maxerr,'rows':rows,'interpretation':'finite-matrix algebra, not physical spectral approximation'}

def contact():
    count=0; worst=F(0); best=None
    reflections=[(F(0),F(1)),(F(3,5),F(4,5)),(F(4,5),F(3,5)),(F(12,13),F(5,13)),(F(399,401),F(40,401))]
    for (r0,d0),(r1,d1),K,b0,b1,j in itertools.product(reflections,reflections,(F(1),F(2),F(3)),(F(0),F(1,5)),(F(-1,3),F(0),F(2,7)),(F(-2,7),F(0),F(1,4))):
        c0,c1=1-r0,1-r1; kap=K*K
        delta=(b0/c0-b1/c1+K*j)/(kap+1/c0+1/c1-1)
        y0=(b0-delta)/c0; y1=y0-kap*delta+K*j+delta
        x0=y0+delta; x1=y1-delta
        assert x0==r0*y0+b0 and x1==r1*y1+b1
        assert d0*d0==1-r0*r0 and d1*d1==1-r1*r1
        h0=r0*b0/d0; h1=r1*b1/d1; te=K*delta
        lhs=2*(te-j/2)**2+(d0*y0-h0)**2+(d1*y1-h1)**2
        rhs=j*j/2+b0*b0+b1*b1+h0*h0+h1*h1
        assert lhs==rhs
        # A passive reservoir map with V=diag(c0,c1) satisfies V*V<=D_c.
        slack=(d0*y0)**2+(d1*y1)**2-(c0*y0)**2-(c1*y1)**2
        assert slack>=0
        worst=max(worst,slack);best=slack if best is None else min(best,slack);count+=1
    return {'exact_rational_cases':count,'min_passivity_slack':str(best),'max_passivity_slack':str(worst)}

if __name__=='__main__':
    result={'scope':'V16 analytic regular-transfer patch, energy-sector, finite-rank spectral identity, passive contact residual', 'screening':screening_constants(),'geometry':geometry_check(),'energy':energy_cancellation(),'dressed':dressed(),'contact':contact()}
    (OUT/'premeasurement_v16.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({**result,'dressed':{k:v for k,v in result['dressed'].items() if k!='rows'}},indent=2))

#!/usr/bin/env python3
"""R15 independent finite-matrix audit, not a continuum FEM interval certificate.

Mathematical theorems are proven in paper.tex.  This script checks the
12x12 passive benchmark with high precision and verifies symbolic algebra.
No smooth-torus B, tau or c_j are assigned numerical values.
"""
from pathlib import Path
import sys,json
import sympy as s
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'src'))
from r13_weak_seam_splitting import run_exact


def run():
    symbols=s.symbols('k d t a x',positive=True)
    k,d,t,a,x=symbols
    H=s.Matrix([[k*d,a*k*d],[a*k*d,t+a*a*k*d]])
    char=s.factor((H-x*s.eye(2)).det())
    assert s.simplify(char-(x*x-(t+k*d*(1+a*a))*x+k*d*t))==0
    assert s.simplify(H.det()-k*d*t)==0
    # Exact global-in-k block check via determinant/trace: for a
    # positive 2x2 matrix, lambda_min >= det/trace. B2>=a2*d/t.
    lower= k*d*t/(t+k*d*(1+a*a))
    assert s.simplify(lower-H.det()/s.trace(H))==0

    slopes,_=run_exact()
    assert len(slopes)==6
    mp.mp.dps=90
    ds=[mp.mpf(str(s.N(v,85))) for v in slopes]
    assert all(ds[i]<ds[i+1] for i in range(5))
    tau=mp.mpf(2); alpha=mp.mpf('0.5')
    Bsq=alpha**2*ds[-1]/tau
    strengths=['0.001','0.01','0.1','0.4','1','4','10','100']
    rows=[]
    allroots=[]
    for km in strengths:
        kp=mp.mpf(km)
        low=[];up=[];lo=[]
        for dv in ds:
            tr=tau+kp*dv*(1+alpha**2)
            det=kp*dv*tau
            disc=tr**2-4*det
            ev=2*det/(tr+mp.sqrt(disc))
            lb=kp*dv/(1+kp*Bsq+kp*dv/tau)
            ub=kp*dv
            assert lb<=ev<=ub
            low.append(ev);lo.append(lb);up.append(ub)
        assert all(low[i]<=low[i+1] for i in range(5))
        assert all(v<tau for v in low)
        allroots.append(low)
        rows.append({'kappa':km,'lambda_1':mp.nstr(low[0],24),'lambda_6':mp.nstr(low[-1],24),
                     'lower_1':mp.nstr(lo[0],24),'lower_6':mp.nstr(lo[-1],24),
                     'sum_6':mp.nstr(sum(low),24),
                     'strict_bound_pass':True})
    assert len(rows)==8

    # A fixed finite benchmark has exact radical roots. These numerical
    # checks are supplementary to (not substitutes for) min-max proof.
    midpoint_checks=0
    points=[('0.001','0.01','0.1'),('0.01','0.1','0.4'),
            ('0.1','1','10'),('0.4','4','100'),('1','10','100')]
    def roots(kp):
        out=[]
        for dv in ds:
            tr=tau+kp*dv*(1+alpha**2)
            det=kp*dv*tau
            out.append(2*det/(tr+mp.sqrt(tr**2-4*det)))
        return out
    for astr,bstr,cstr in points:
        ka,kb,kc=map(mp.mpf,[astr,bstr,cstr])
        p=(kc-kb)/(kc-ka)
        ra=roots(ka);rb=roots(kb);rc=roots(kc)
        for j in range(1,7):
            Fa=sum(ra[:j]);Fb=sum(rb[:j]);Fc=sum(rc[:j])
            assert Fb >= p*Fa+(1-p)*Fc-mp.mpf('1e-80')
            assert Fa<=Fb<=Fc
            midpoint_checks+=1
    for kp in [mp.mpf('0.01'),mp.mpf('0.1'),mp.mpf('1')]:
        for theta in [mp.mpf('1.1'),mp.mpf('2'),mp.mpf('10')]:
            r0=roots(kp);r1=roots(theta*kp)
            for j in range(1,7):
                ratio=sum(r1[:j])/sum(r0[:j])
                assert mp.mpf('1')<=ratio<=theta

    # Small-k weak curvature c_j^*=alpha^2 d_j^2/tau.
    for kp in [mp.mpf('1e-4'),mp.mpf('1e-5'),mp.mpf('1e-6')]:
        rr=roots(kp)
        for j,dv in enumerate(ds):
            cj=alpha**2*dv**2/tau
            numerical=(kp*dv-rr[j])/(kp**2)
            assert abs(numerical/cj-1)<mp.mpf('0.01')

    ks=np.geomspace(0.001,100,240)
    fig,ax=plt.subplots(figsize=(7.4,4.6))
    for j in range(6):
        dnum=float(ds[j]); b2=float(Bsq); tn=float(tau)
        trs=tn+ks*dnum*(1+float(alpha**2))
        dets=ks*dnum*tn
        eig=2*dets/(trs+np.sqrt(trs*trs-4*dets))
        lower=ks*dnum/(1+ks*b2+ks*dnum/tn)
        line=ax.plot(ks,eig,label=f'Mode {j+1}')[0]
        ax.plot(ks,lower,linestyle='--',color=line.get_color(),alpha=.62)
    ax.set_xscale('log');ax.set_xlabel('Interface stiffness κ (normalized)')
    ax.set_ylabel('Eigenvalue λ, exact matrix vs global lower bound')
    ax.set_title('Six rigid-origin eigenvalues: all-stiffness enclosure')
    ax.grid(alpha=.2);ax.legend(ncol=3,fontsize=8)
    fig.tight_layout()
    (root/'figures').mkdir(exist_ok=True)
    fig.savefig(root/'figures'/'fig30_r15_global_bounds.pdf')
    fig.savefig(root/'figures'/'fig30_r15_global_bounds.png',dpi=150)
    plt.close(fig)
    res={
        'version':'R15',
        'scope':'Independent 12x12 passive Galerkin matrix; not certified smooth-torus FEM',
        'symbolic_characteristic':'PASS',
        'symbolic_det_over_trace_lower_bound':'PASS',
        'R13_six_exact_slopes':'PASS',
        'tau_star':'2', 'alpha':'1/2',
        'B_star_squared':mp.nstr(Bsq,32),
        'global_all_strength_checks':48,
        'Ky_Fan_concavity_midpoint_checks':midpoint_checks,
        'Ky_Fan_scaling_checks':54,
        'rows':rows,
        'continuum_proof':'Analytic min-max/Korn/trace proof in R15 paper section',
        'continuum_B_tau_numeric':'Not certified',
        'fabricated_device_efficiency':'Not measured',
    }
    (root/'results'/'r15_global_certificate.json').write_text(json.dumps(res,indent=2))
    print('R15 symbolic identity: PASS')
    print('R15 48 finite-matrix bound comparisons: PASS')
    print('R15 30 Ky Fan concavity comparisons: PASS')
    print('R15 54 Ky Fan scaling comparisons: PASS')
    print('R15 c_j weak-limit comparisons: PASS')
    print('No numerical continuum Korn constants or physical throughput claimed')
    return res

if __name__=='__main__': run()

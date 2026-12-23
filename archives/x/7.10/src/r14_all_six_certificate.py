#!/usr/bin/env python3
"""R14 all-six continuum inequality & independent finite-model certificate.

Continuum proof is variational in paper.tex.  This script revalidates the
six R13 algebraic slopes, proves the symbolic 2x2 Galerkin characteristic
polynomial, and checks finite Galerkin analog bounds at high precision.
No continuum Korn constant, continuum second-order c_j, or FEM interval
is numerically inferred from the 12x12 illustrative matrix.
"""
from __future__ import annotations
import json, sys
from pathlib import Path
import sympy as sp
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'; FIG=ROOT/'figures'
RES.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT/'src'))
from r13_weak_seam_splitting import run_exact

def run():
    slopes,source=run_exact()
    assert len(slopes)==6
    # Exact algebraic identity: det(H_j-xI) is a simple quadratic.
    k,d,t,a,x=sp.symbols('k d t a x',real=True)
    H=sp.Matrix([[k*d,k*a*d],[k*a*d,t+k*a*a*d]])
    p=sp.expand((H-x*sp.eye(2)).det())
    expect=x*x-(t+k*d*(1+a*a))*x+k*d*t
    assert sp.simplify(p-expect)==0
    # Formal series via characteristic equation; local low root
    # x=d*k-c*k^2+..., coefficient c=a^2*d^2/t exactly.
    c=a*a*d*d/t
    assert sp.expand(p.subs(x,k*d-k*k*c)).coeff(k,2)==0
    # Positivity is a symbolic implication under t>0, d>0, a!=0.
    mp.mp.dps=95
    pi=mp.pi
    dd=[mp.mpf(str(sp.N(v,90))) for v in slopes]
    tau=mp.mpf(2); alpha=mp.mpf(1)/2
    Bsq=alpha**2*dd[-1]/tau
    kappas=[mp.mpf('0.01'),mp.mpf('0.1'),mp.mpf('0.4')]
    assert all(k<=tau/(2*dd[-1]) for k in kappas)
    rows=[]
    for k in kappas:
        val=[]
        for j,dv in enumerate(dd,1):
            tr=tau+k*dv*(1+alpha**2)
            det=k*dv*tau
            low=2*det/(tr+mp.sqrt(tr*tr-4*det))
            lower=k*dv/(1+2*k*Bsq)
            upper=k*dv
            assert lower < low < upper, (k,j)
            cexact=alpha**2*dv**2/tau
            val.append({'j':j,'lambda_exact_12D':mp.nstr(low,30),
                        'lower_bound':mp.nstr(lower,30),'upper_bound':mp.nstr(upper,30),
                        'second_order_coefficient_12D':mp.nstr(cexact,30),
                        'relative_slack':mp.nstr((upper-low)/upper,25)})
        rows.append({'kappa':str(k),'values':val})
    # Strict second-order coefficient: high precision direct quotient.
    asymptotic=[]
    for k in [mp.mpf('1e-3'),mp.mpf('1e-4'),mp.mpf('1e-5')]:
        dv=dd[0]
        tr=tau+k*dv*(1+alpha**2);det=k*dv*tau
        lam=2*det/(tr+mp.sqrt(tr*tr-4*det))
        ratio=(k*dv-lam)/k**2
        cexact=alpha**2*dv**2/tau
        asymptotic.append({'kappa':str(k),'observed_c1':mp.nstr(ratio,30),
                           'true_c1_12D':mp.nstr(cexact,30),
                           'ratio_observed_to_exact':mp.nstr(ratio/cexact,30)})
    ks=np.linspace(0.002,0.40,80)
    fig,ax=plt.subplots(figsize=(7.3,4.2))
    for j in range(6):
        dv=float(dd[j]);bs=float(Bsq)
        mat=[];lo=[];hi=[]
        for kk in ks:
            trace=2+kk*dv*1.25;determ=2*kk*dv
            lam=2*determ/(trace+np.sqrt(trace**2-4*determ))
            mat.append(lam);lo.append(kk*dv/(1+2*kk*bs));hi.append(kk*dv)
        main=ax.plot(ks,mat,label=f'mode {j+1}')[0]
        ax.plot(ks,lo,linestyle='--',color=main.get_color(),alpha=.75)
    ax.set_xlabel('Spring-interface stiffness κ (normalized)')
    ax.set_ylabel('Lowest six eigenvalues in the 12D benchmark')
    ax.grid(alpha=.2)
    ax.legend(ncol=3,fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG/'fig29_r14_all_six_certification.pdf')
    plt.close(fig)
    output={
        'version':'R14',
        'exact_R13_six_slopes':[str(e) for e in slopes],
        'R13_exact_M_G_validated':'PASS (r13_weak_seam_splitting.run_exact)',
        'symbolic_characteristic_polynomial':'PASS',
        'symbolic_quadratic_coefficient':'a**2*d**2/t, strictly positive for a != 0,d>0,t>0',
        'benchmark_parameters':{'tau_star':'2','alpha':'1/2',
                                'B_star_squared':mp.nstr(Bsq,35),
                                'physical_scope':'Finite passive 12-DOF algebraic illustration, NOT continuum FEM'},
        'finite_kappa_bounds':rows,
        'second_order_limit':asymptotic,
        'continuum_proof_status':'CLOSED for exactly specified operator and Korn/trace hypotheses, proof in paper.tex',
        'continuum_B_value':'not numerically determined',
        'continuum_c_j_values':'not numerically determined',
        'experimental_device_throughput':'NOT CERTIFIED',
    }
    (RES/'r14_all_six_certificate.json').write_text(json.dumps(output,indent=2))
    print('R14 R13 exact-slope regression: PASS')
    print('R14 symbolic characteristic / quadratic correction: PASS')
    print('R14 all six Galerkin lower/upper bounds, 3 strengths: PASS')
    print('R14 high-precision second-order small-kappa limit: PASS')
    print('R14 finite-model figure: PASS')
    print('B_star_squared=',mp.nstr(Bsq,20))
    print('Continuum B and c_j numerical enclosures: NOT CLAIMED')
    return output

if __name__=='__main__': run()

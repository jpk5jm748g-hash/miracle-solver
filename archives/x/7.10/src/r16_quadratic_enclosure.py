#!/usr/bin/env python3
"""R16: symbolic sharp quadratic eigenvalue enclosure and independent
12x12 passive matrix audit. This is NOT an interval-certified smooth-torus FEM.
From package root: python src/r16_quadratic_enclosure.py
"""
from pathlib import Path
import json, sys
import sympy as sp
import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'src'))
from r13_weak_seam_splitting import run_exact


def run():
    k,d,t,b2,L,x,alpha = sp.symbols('k d t b2 L x alpha', positive=True)
    A = t*(1+k*b2)+k*d
    f = sp.expand(x**2-A*x+k*d*t)
    # Formal factorization of the min-max threshold equation:
    # L*(1-L/t+k*b2) = k*d*(1-L/t)
    assert sp.simplify(t*(L*(1-L/t+k*b2)-k*d*(1-L/t))+f.subs(x,L)) == 0
    # A precisely positive two-mode analogue saturates the comparison
    H = sp.Matrix([[k*d, k*alpha*d], [k*alpha*d, t+k*alpha**2*d]])
    assert sp.expand((H-x*sp.eye(2)).det() - f.subs(b2,alpha**2*d/t)) == 0
    # Local expansion of the comparison lower root to order two.
    c2,c3=sp.symbols('c2 c3')
    series=sp.expand(f.subs(x,k*d+c2*k**2+c3*k**3))
    assert sp.simplify(series.coeff(k,2).subs(c2,-b2*d))==0
    assert sp.simplify(sp.expand(f).subs(x,k*d).factor()+k*k*t*b2*d)==0
    assert sp.simplify(sp.expand(f).subs(x,t).factor()+k*b2*t*t)==0
    slopes,_=run_exact()
    mp.mp.dps=90
    ds = [mp.mpf(str(sp.N(q,85))) for q in slopes]
    tau=mp.mpf(2); alpha_m=mp.mpf('0.5')
    B2=alpha_m**2*ds[-1]/tau
    strengths=['0.001','0.01','0.1','0.4','1','4','10','100']
    audits=[]
    for ka in strengths:
        kk=mp.mpf(ka)
        for j,dj in enumerate(ds,1):
            Aj=tau*(1+kk*B2)+kk*dj
            disc=Aj*Aj-4*kk*dj*tau
            new=2*kk*dj*tau/(Aj+mp.sqrt(disc))  # cancellation-free
            old=kk*dj*tau/Aj
            tj=tau+kk*dj*(1+alpha_m**2)
            actual=2*kk*dj*tau/(tj+mp.sqrt(tj*tj-4*kk*dj*tau))
            assert old <= new + mp.mpf("1e-75") and new <= actual + mp.mpf("1e-75") and actual <= kk*dj + mp.mpf("1e-75")
            if j==6: assert mp.almosteq(new,actual,rel_eps=mp.mpf('1e-70'))
            if j==1: assert new > old
            audits.append(dict(kappa=ka,j=j,R15=mp.nstr(old,24),R16=mp.nstr(new,24),exact_matrix=mp.nstr(actual,24),
                               R16_improvement=mp.nstr(new-old,24)))
    # Numerical weak-coupling second-order check for each j
    for d_j in ds:
        for kk in [mp.mpf('1e-4'), mp.mpf('1e-5')]:
            Aj=tau*(1+kk*B2)+kk*d_j
            new=2*kk*d_j*tau/(Aj+mp.sqrt(Aj*Aj-4*kk*d_j*tau))
            ratio=(kk*d_j-new)/(kk*kk*B2*d_j)
            assert abs(ratio-1)<mp.mpf('0.01')
    fig,ax=plt.subplots(figsize=(8.0,4.7))
    ks=np.geomspace(.001,100,250)
    for j in [0,2,5]:
        dj=float(ds[j]); b=float(B2); tt=float(tau)
        aa=tt*(1+ks*b)+ks*dj
        new=2*ks*dj*tt/(aa+np.sqrt(aa*aa-4*ks*dj*tt))
        old=ks*dj*tt/aa
        tr=tt+ks*dj*(1+float(alpha_m**2))
        exact=2*ks*dj*tt/(tr+np.sqrt(tr*tr-4*ks*dj*tt))
        curve=ax.plot(ks,exact,label=f'mode {j+1}: exact 12D')[0]
        ax.plot(ks,new,color=curve.get_color(),linestyle='--',label=f'mode {j+1}: R16 bound')
        ax.plot(ks,old,color=curve.get_color(),linestyle=':',label=f'mode {j+1}: R15 bound')
    ax.set(xlabel='Seam stiffness $\\kappa$ (normalized)', ylabel='Squared angular frequency $\\lambda$',
           title='R16 quadratic lower bounds versus R15 and the exact 12D example')
    ax.set_xscale('log');ax.grid(alpha=.2);ax.legend(ncol=2,fontsize=7)
    fig.tight_layout()
    (ROOT/'figures').mkdir(exist_ok=True)
    fig.savefig(ROOT/'figures'/'fig31_r16_quadratic_improvement.pdf',bbox_inches='tight')
    fig.savefig(ROOT/'figures'/'fig31_r16_quadratic_improvement.png',dpi=160,bbox_inches='tight')
    plt.close(fig)
    out={'version':'R16','scope':'symbolic general proof ingredients and independent 12D exact-radical comparison; no certified smooth curved torus FEM',
         'symbolic_threshold_identity':'PASS','symbolic_2x2_sharpness':'PASS','small_k_quadratic_coefficient':'-B_squared*d_j',
         'R13_six_slopes_reproduced':'PASS','B_squared_in_12D':mp.nstr(B2,25),
         'R15_vs_R16_vs_exact_matrix_checks':len(audits),'R16_exact_sharpness_for_highest_slope':'PASS',
         'continuum_B_or_tau_numerical_interval':'NOT CERTIFIED',
         'device_transfer_efficiency':'NOT MEASURED',
         'selected_rows':[r for r in audits if r['kappa'] in ['1','100']]}
    (ROOT/'results'/'r16_quadratic_certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    assert len(audits)==48
    print('PASS: threshold polynomial, 2x2 exact saturation, second-order coefficient')
    print('PASS: 48 R15 <= R16 <= exact 12D <= kappa*d comparisons')
    print('PASS: R16 saturated for mode six in the defined 12D example')
    print('R16 does not certify numerical smooth-continuum eigenvalues or measured transmission')
    return out

if __name__=='__main__':
    run()

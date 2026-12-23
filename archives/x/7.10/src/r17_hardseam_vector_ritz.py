#!/usr/bin/env python3
"""R17: symbolic 3D vector Hooke Ritz and independent hard-spring penalty audit.

Only standard isotropic Hooke energy, exact cut torus geometry, positivity,
and finite-dimensional symmetric generalized eigenproblems are used.
The R17 continuum theorem is proved in paper.tex, not inferred from tests.
"""
from pathlib import Path
import argparse, json
import sympy as sp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

def audit_symbolic():
    phi = sp.symbols('phi', real=True)
    R, a, mu, lam, rho = sp.symbols('R a mu lambda rho', positive=True)
    disc = sp.sqrt(R**2-a**2)
    # Cartesian basis: cos(phi/2)*(ex,ey,ez), then sin(phi/2)*(ex,ey,ez)
    basis = [f * sp.eye(3)[:,i] for f in (sp.cos(phi/2),sp.sin(phi/2)) for i in range(3)]
    ephi = sp.Matrix([-sp.sin(phi),sp.cos(phi),0])
    I0 = sp.zeros(6)
    I1 = sp.zeros(6)
    mass = sp.zeros(6)
    for i in range(6):
        d1 = basis[i].diff(phi)
        for j in range(i,6):
            d2 = basis[j].diff(phi)
            v0 = sp.trigsimp(sp.integrate(d1.dot(d2),(phi,0,2*sp.pi)))
            v1 = sp.trigsimp(sp.integrate((ephi.dot(d1))*(ephi.dot(d2)),(phi,0,2*sp.pi)))
            vm = sp.trigsimp(sp.integrate(basis[i].dot(basis[j]),(phi,0,2*sp.pi)))
            I0[i,j]=I0[j,i]=v0
            I1[i,j]=I1[j,i]=v1
            mass[i,j]=mass[j,i]=vm
    assert mass==sp.pi*sp.eye(6), 'mass matrix not expected diagonal'
    assert I0==sp.pi/4*sp.eye(6), 'gradient matrix is not expected diagonal'
    assert I1==sp.diag(sp.pi/8,sp.pi/8,0,sp.pi/8,sp.pi/8,0), 'divergence matrix not expected diagonal'
    disk_weight = 2/(R*(R+disc))
    Kmassnormal = sp.simplify(disk_weight*(mu*I0+(mu+lam)*I1)/(rho*sp.pi))
    Ez = mu/(2*rho*R*(R+disc))
    Exy = (3*mu+lam)/(4*rho*R*(R+disc))
    assert sp.simplify(Kmassnormal-sp.diag(Exy,Exy,Ez,Exy,Exy,Ez))==sp.zeros(6)
    vals={"E_z":sp.simplify(Ez.subs({R:2,a:sp.Rational(1,2),mu:1,lam:1,rho:1})),
          "E_xy":sp.simplify(Exy.subs({R:2,a:sp.Rational(1,2),mu:1,lam:1,rho:1}))}
    assert sp.simplify(vals['E_xy']-2*vals['E_z'])==0
    return {"ritz_mass_matrix_over_pi":str(mass/sp.pi),
            "ritz_gradient_matrix_over_pi":str(I0/sp.pi),
            "ritz_divergence_matrix_over_pi":str(I1/sp.pi),
            "E_z_exact":str(vals['E_z']),"E_xy_exact":str(vals['E_xy']),
            "E_z_float":float(vals['E_z'].evalf(25)),
            "E_xy_float":float(vals['E_xy'].evalf(25))}

def audit_finite():
    # Independent R15/R16 positive block benchmark; NO continuum calibration.
    # 6 blocks, two noncommuting coordinates each; penalty q= tau*w^2 +k*d*(r+alpha*w)^2
    tau=2.; alpha=.5
    ds=[(66-sp.sqrt(4289))/(67*sp.pi),
        (201-sp.sqrt(39297))/(138*sp.pi),2/(69*sp.pi),1/sp.pi,
        (66+sp.sqrt(4289))/(67*sp.pi),(201+sp.sqrt(39297))/(138*sp.pi)]
    d=np.array([float(q.evalf(30)) for q in ds])
    # fixed basis and hard-limit projection matrix
    H0=np.diag(np.tile([0.,tau],6))
    V=np.zeros((12,12))
    for j,dj in enumerate(d):
        idx=2*j
        V[idx:idx+2,idx:idx+2]=dj*np.array([[1,alpha],[alpha,alpha*alpha]])
    # hard constraint r+alpha*w = 0, v=(-alpha,1)/sqrt(1+alpha^2)
    hard_eig=tau/(1+alpha*alpha)
    Ainf=np.zeros((12,12))
    for j in range(6):
        a=np.array([-alpha,1])/np.sqrt(1+alpha*alpha)
        Ainf[2*j:2*j+2,2*j:2*j+2]=np.outer(a,a)/(1+hard_eig)
    res=[]
    for k in [sp.Rational(1,10),1,10,100,1000,10000]:
        kk=float(k)
        H=H0+kk*V
        e,vec=np.linalg.eigh(H)
        assert e[0]>0
        assert max(e[:6])<=hard_eig+2e-12
        Rk=np.linalg.inv(H+np.eye(12))
        err=float(np.linalg.norm(Rk-Ainf,2))
        seam=[]
        for j in range(6):
            v=vec[:,j]
            seam.append(float(np.dot(v,V@v)))
            # spectral penalty bound k*b[u] <= eigenvalue <= hard limit
            assert kk*seam[-1]<=hard_eig+5e-10
        res.append({"kappa":kk,"norm_resolvent_error":err,
                    "lambda1":float(e[0]),"lambda6":float(e[5]),
                    "max_low_seam_norm_squared":max(seam)})
    assert all(res[i+1]['norm_resolvent_error']<res[i]['norm_resolvent_error'] for i in range(len(res)-1))
    return {"independent_12D_hard_seam_eigenvalue":hard_eig,"samples":res,
            "note":"finite matrix diagnostic ONLY; no continuum rate or FEM error asserted"}

def plot_figure(num):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    vals=[num['E_z_float']]*2+[num['E_xy_float']]*4
    fig,ax=plt.subplots(figsize=(8.4,3.9))
    ax.plot(range(1,7),vals,marker='o',linewidth=2,drawstyle='steps-post',color='#204b73')
    for j,v in enumerate(vals,1):
        ax.text(j,v+0.004,f'{v:.6f}',ha='center',va='bottom',fontsize=8)
    ax.set(xlabel='Eigenvalue index j',ylabel=r'Certified Ritz upper limit for $\omega_j^2$',
           title='R17 smooth 3D torus: exact six-mode upper bounds')
    ax.set_ylim(0,0.16);ax.set_xlim(.75,6.35)
    ax.set_xticks(range(1,7));ax.grid(alpha=.25)
    ax.text(.015,.06,'R = 2, a = 0.5, ρ = μ = λ = 1',transform=ax.transAxes,fontsize=9)
    fig.tight_layout()
    path=ROOT/'figures'/'fig32_r17_six_continuum_ritz.pdf'
    fig.savefig(path,bbox_inches='tight')
    plt.close(fig)
    return str(path)

def main():
    s=audit_symbolic()
    f=audit_finite()
    fig=plot_figure(s)
    out={"status":"PASS","symbolic":s,"matrix_audit":f,"figure":str(Path(fig).relative_to(ROOT)),
         "rigorous_scope":"symbolic integral identity plus finite-matrix check; continuum convergence proven separately in manuscript"}
    (ROOT/'results').mkdir(exist_ok=True)
    (ROOT/'results'/'r17_exact_vector_ritz.json').write_text(json.dumps(out,indent=2,ensure_ascii=False))
    print('R17 CHECKS PASS, reference Ez=',s['E_z_float'],'Exy=',s['E_xy_float'],'matrix norm error:',f['samples'][-1]['norm_resolvent_error'])
if __name__=='__main__': main()

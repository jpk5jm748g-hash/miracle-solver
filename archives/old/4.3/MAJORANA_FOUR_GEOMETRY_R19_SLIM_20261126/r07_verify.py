#!/usr/bin/env python3
"""R07 parity-resolved thermal theorem: direct Fock-space and singular-value verification.
Independent of r02-r06 solvers. Model: exact signed hopping-and-pairing Kitaev ring.
"""
import json
import math
from pathlib import Path
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent

def block(mu, g, s):
    L = len(mu)
    B = -np.diag(np.asarray(mu,dtype=float))
    for j in range(L-1):
        B[j+1,j] = g[j]
    B[0,L-1] = s*g[-1]
    return B

def canonical(mu, g, s, beta):
    B = block(mu,g,s)
    en = np.sort(np.linalg.svd(B,compute_uv=False))
    Z = float(np.prod(2*np.cosh(beta*en/2)))
    d = np.linalg.det(B)
    m = float(np.sign(d) * np.prod(np.tanh(beta*en/2))) if d else 0.0
    # analytic representation at crossing for exact determinant near 0
    f = np.where(en>1e-10, np.tanh(beta*en/2)/np.maximum(en,1e-300), beta/2)
    m_det = float(d*np.prod(f))
    return {'Z':Z,'m':m,'m_det':m_det,'E':en,'Z_plus':Z*(1+m)/2,'Z_minus':Z*(1-m)/2}

def jordan_wigner(mu,g,s):
    L = len(mu); dim=2**L
    eye=np.eye(2,dtype=complex); z=np.diag([1.,-1.]).astype(complex)
    ann=np.array([[0.,1.],[0.,0.]],dtype=complex)
    c=[]
    for j in range(L):
        mats=[z if k<j else ann if k==j else eye for k in range(L)]
        v=mats[0]
        for m in mats[1:]: v=np.kron(v,m)
        c.append(v)
    a=[q+q.conj().T for q in c]
    b=[-1j*(q-q.conj().T) for q in c]
    gam=a+b
    B=block(mu,g,s)
    A=np.block([[np.zeros((L,L)),B],[-B.T,np.zeros((L,L))]])
    H=np.zeros((dim,dim),complex)
    for i in range(2*L):
        for j in range(i+1,2*L):
            H += 0.5j*A[i,j]*(gam[i]@gam[j])
    parity=np.eye(dim,dtype=complex)
    for j in range(L):parity=parity@(-1j*a[j]@b[j])
    assert np.max(np.abs(H-H.conj().T))<3e-12
    assert np.max(np.abs(parity@parity-np.eye(dim)))<3e-12
    assert np.max(np.abs(H@parity-parity@H))<3e-12
    return H,parity

def fock_values(mu,g,s,beta):
    H,P=jordan_wigner(mu,g,s)
    ev, U=np.linalg.eigh(H)
    occup=np.exp(-beta*ev)
    par=np.real(np.diag(U.conj().T@P@U))
    Z=float(occup.sum()); m=float(np.dot(par,occup)/Z)
    Zp=float(np.dot((1+par)/2,occup)); Zm=float(np.dot((1-par)/2,occup))
    return {'Z':Z,'m':m,'Z_plus':Zp,'Z_minus':Zm}

def exact_algebra():
    rows=[]
    for L in (3,4,5,6):
        mu=[sp.Rational(((-1)**j)*(j+2),j+6) for j in range(L)]
        g=[sp.Rational(3*j+5,j+3) for j in range(L)]
        sstar=sp.prod(mu)/sp.prod(g)
        B=sp.diag(*[-x for x in mu])
        for j in range(L-1): B[j+1,j]=g[j]
        B[0,L-1]=sp.Symbol('s')*g[-1]
        assert sp.expand(B.det()-(-1)**L*(sp.prod(mu)-sp.Symbol('s')*sp.prod(g)))==0
        rows.append({'L':L,'s_star_exact':str(sstar),'determinant_affine':True})
    return rows

def trace_checks():
    cases=[]; maxerr=0.0
    for L in (3,4,5,6):
        mu=np.array([(.35+.095*j)*(-1)**j for j in range(L)])
        g=np.array([1.9+.1*j for j in range(L)])
        sstar=float(np.prod(mu/g))
        for s in (sstar-.22,sstar,sstar+.17):
            for beta in (0.6,2.0,5.0):
                ca=canonical(mu,g,s,beta)
                fc=fock_values(mu,g,s,beta)
                err=max(abs(ca[key]-fc[key])/max(1,abs(fc[key])) for key in ('Z','m','Z_plus','Z_minus'))
                maxerr=max(maxerr,err)
                assert err<8e-11,(L,s,beta,err)
                assert abs(ca['m']-ca['m_det'])<1e-9
                cases.append({'L':L,'seam':round(s,10),'beta':beta,'relative_residual':err})
    return cases,maxerr

def profile(mu,g):
    L=len(mu);u=np.ones(L);v=np.ones(L)
    for j in range(1,L): u[j]=u[j-1]*mu[j-1]/g[j-1]
    for j in range(L-2,-1,-1):v[j]=v[j+1]*mu[j+1]/g[j]
    return u,v

def force_check():
    mu=np.array([.4,-.65,.55,.7,-.47,.62],dtype=float)
    g=np.array([1.8,2.1,1.9,2.0,1.85,2.15])
    L=len(mu);sstar=float(np.prod(mu/g))
    B=block(mu,g,sstar)
    en=np.sort(np.linalg.svd(B,compute_uv=False))
    gamma=float(en[1]);assert en[0]<1e-12
    u,v=profile(mu,g); kappa=float(g[-1]/(np.linalg.norm(u)*np.linalg.norm(v)))
    assert np.linalg.norm(B.T@u)<1e-10 and np.linalg.norm(B@v)<1e-10
    reports=[]
    for beta in (1.5,4.,12.):
        D=float(np.prod(np.tanh(beta*en[1:]/2)))
        mprime_expected=(-1)**(L+1)*beta*kappa*D/2
        force_expected=-2*mprime_expected/beta
        h=1e-5
        cm=canonical(mu,g,sstar-h,beta)
        cp=canonical(mu,g,sstar+h,beta)
        mprime=(cp['m']-cm['m'])/(2*h)
        dp=(-np.log(cp['Z_plus'])/beta+np.log(cm['Z_plus'])/beta)/(2*h)
        dm=(-np.log(cp['Z_minus'])/beta+np.log(cm['Z_minus'])/beta)/(2*h)
        force_fd=dp-dm
        assert abs(mprime-mprime_expected)<1e-7
        assert abs(force_fd-force_expected)<1e-7
        bound=max(0.,1-2*(L-1)*math.exp(-beta*gamma))
        assert D>=bound-1e-12
        reports.append({'beta':beta,'D_spectators':D,'certified_lower':bound,
            'mprime_exact':mprime_expected,'mprime_finite_difference':mprime,
            'force_contrast_exact':force_expected,'force_contrast_finite_difference':force_fd})
    return {'L':L,'s_star':sstar,'gamma':gamma,'kappa':kappa,'reports':reports}

def confidence():
    L=64;rho=.75;g=2.; kmin=g*(1-rho**2); gamma_min=g*(1-rho-rho**L)
    beta=40.
    D_lower=1-2*(L-1)*math.exp(-beta*gamma_min)
    slope_lower=(beta*kmin/2)*D_lower
    force_lower=kmin*D_lower
    sigma=.2; mu0=.45
    pbound=1-2*L*math.exp(-((rho*g-mu0)**2)/(2*sigma**2))
    assert .999<pbound<1 and .999<D_lower<1
    return {'L':L,'g':g,'rho':rho,'beta':beta,'kappa_lower':kmin,
      'gamma_lower':gamma_min,'spectator_contrast_lower':D_lower,
      'abs_thermal_parity_slope_lower':slope_lower,
      'abs_parity_force_contrast_lower':force_lower,
      'joint_Gaussian_event_probability_lower':pbound,
      'beta_units':'inverse t, with t=1 in displayed example'}

def figures(f):
    mu=np.array([.4,-.65,.55,.7,-.47,.62],dtype=float)
    g=np.array([1.8,2.1,1.9,2.0,1.85,2.15])
    sstar=f['s_star'];xs=np.linspace(sstar-.25,sstar+.25,401)
    fig,ax=plt.subplots(figsize=(7.3,3.5))
    for beta in (1.5,4.,12.):
        vals=[canonical(mu,g,s,beta)['m'] for s in xs]
        ax.plot(xs-sstar,vals,label=rf'$\beta t={beta}$')
    ax.set(xlabel=r'$s-s_\ast$ (dimensionless signed seam)',ylabel=r'$\langle P_{\rm phys}\rangle_\beta$')
    ax.axhline(0,lw=.8,ls=':');ax.grid(alpha=.22);ax.legend(frameon=False)
    fig.tight_layout();fig.savefig(ROOT/'figures'/'r07_thermal_parity.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.3,3.5))
    betas=np.linspace(0.25,35,300)
    en=np.sort(np.linalg.svd(block(mu,g,sstar),compute_uv=False))[1:]
    contrast=np.array([np.prod(np.tanh(b*en/2)) for b in betas])
    lower=np.maximum(0.,1-2*(len(mu)-1)*np.exp(-betas*f['gamma']))
    ax.plot(betas,contrast,label='Exact spectator factor')
    ax.plot(betas,lower,ls='--',label='Certified lower bound')
    ax.set(xlabel=r'$\beta t$',ylabel=r'$D_\beta$ (parity-force visibility)',ylim=(-.04,1.04))
    ax.grid(alpha=.22);ax.legend(frameon=False)
    fig.tight_layout();fig.savefig(ROOT/'figures'/'r07_visibility_bound.pdf');plt.close(fig)

if __name__=='__main__':
    rows=exact_algebra()
    trace,err=trace_checks()
    force=force_check()
    cert=confidence()
    figures(force)
    out={'scope':'quadratic R05/R06 finite signed-seam ring, canonical total physical parity',
     'exact_determinants':rows,'direct_fock_partition_tests':{'count':len(trace),'max_relative_residual':err,'cases':trace},
     'force_contrast':force,'correlated_Gaussian_event':cert,
     'limitations':['Parity contrast is not alone a Majorana identifier',
     'No inference of an unmeasured phase-to-seam calibration or parity readout fidelity',
     'T uses energy units k_B=1; full thermal equilibrium within each parity sector is assumed for projected free energies'],
     'status':'PASS'}
    (ROOT/'r07_verification_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS R07, independent Fock traces=',len(trace),'maximum relative residual=',err)
    print('force checks:',force['reports'])
    print('correlated Gaussian certification:',cert)

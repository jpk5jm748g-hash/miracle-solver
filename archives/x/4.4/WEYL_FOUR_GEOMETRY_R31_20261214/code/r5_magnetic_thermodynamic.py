#!/usr/bin/env python3
"""R5: exact 2D magnetic-supercell determinant + unbounded Gaussian spectral-flow density.

Theorems are proved in the cumulative LaTeX source. The 459-point exact
Gaussian-rational certificate proves the new 3-variable determinant polynomial
identity by degree interpolation; numerical checks independently use the
original Peierls hopping matrix, not a continuum Weyl Hamiltonian.
"""
from __future__ import annotations
import csv, json, math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT/'data'; FIGS = ROOT/'figures'
DATA.mkdir(exist_ok=True); FIGS.mkdir(exist_ok=True)
SX=np.array([[0,1],[1,0]],complex)
SY=np.array([[0,-1j],[1j,0]],complex)
SZ=np.diag([1.,-1.]).astype(complex)
TX=(SZ-1j*SX)/2
TY=(SZ-1j*SY)/2
GAMMA = 2*(7/24)**3.5

def magnetic_block(ky:float, qz:float, theta_x:float=0.0)->np.ndarray:
    H=np.zeros((8,8),complex)
    for x in range(4):
        i=2*x; j=2*((x+1)%4)
        q=ky+x*np.pi/2
        H[i:i+2,i:i+2]+=np.sin(q)*SY+(np.cos(q)+np.cos(qz)-2)*SZ
        b=TX*(np.exp(1j*theta_x) if x==3 else 1)
        H[i:i+2,j:j+2]+=b;H[j:j+2,i:i+2]+=b.conj().T
    return H

def determinant_formula(m:float,ky:float,theta_x:float)->float:
    s=m*m;c=np.cos(4*ky);d=np.cos(theta_x)
    return float(s*(s**3-2*s*(1+c)+2*(c-1))+(1-d)*(2*s*(s-1)+(1-c)/4))

def rational_certificate():
    I=sp.I;sz=sp.diag(1,-1);sx=sp.Matrix([[0,1],[1,0]]);sy=sp.Matrix([[0,-I],[I,0]])
    tx=(sz-I*sx)/2
    assert tx.rank()==1
    mvals=[sp.Integer(j) for j in range(-4,5)]
    zvals=[sp.Rational(j+2,5) for j in range(17)]
    wvals=[sp.Rational(2,3),sp.Rational(5,4),sp.Rational(7,3)]
    tests=0
    for m in mvals:
        for z in zvals:
            c=(z+1/z)/2;ss=(z-1/z)/(2*I)
            ys=[(c,ss),(-ss,c),(-c,-ss),(ss,-c)]
            for w in wvals:
                h=sp.zeros(8)
                for x in range(4):
                    ii=2*x;jj=2*((x+1)%4)
                    cc,syy=ys[x]
                    diag=syy*sy+(cc+m)*sz
                    b=tx*(w if x==3 else 1)
                    bd=tx.conjugate().T*(1/w if x==3 else 1)
                    for a in range(2):
                        for b2 in range(2):
                            h[ii+a,ii+b2]+=diag[a,b2]
                            h[ii+a,jj+b2]+=b[a,b2]
                            h[jj+a,ii+b2]+=bd[a,b2]
                C=(z**4+z**(-4))/2
                D=(w+w**(-1))/2
                s=m*m
                target=s*(s**3-2*s*(1+C)+2*(C-1))+(1-D)*(2*s*(s-1)+(1-C)/4)
                assert sp.factor(h.det(method='domain-ge')-target)==0, ('identity',m,z,w)
                tests+=1
    assert tests==9*17*3
    return {'checks':tests,'mass_degree_at_most':8,'z_laurent_exponents':[-8,8],
            'w_laurent_exponents':[-1,1], 'w_degree_reason':'x-seam hopping matrix rank one',
            'identity_exact':True,'gamma_lower_bound':GAMMA}

def realspace_transverse(mx:int,ly:int,qz:float,theta_x=0.,theta_y=0.,potential=None)->np.ndarray:
    lx=4*mx;n=lx*ly
    if potential is None: potential=np.zeros(n)
    potential=np.asarray(potential)
    assert potential.shape==(n,)
    H=np.zeros((2*n,2*n),complex)
    for x in range(lx):
        for y in range(ly):
            a=x*ly+y; i=2*a
            H[i:i+2,i:i+2]+=(np.cos(qz)-2)*SZ+potential[a]*np.eye(2)
            for dx,dy,T,phase in [
                (1,0,TX,np.exp(1j*theta_x) if x==lx-1 else 1),
                (0,1,TY,np.exp(1j*(x*np.pi/2+(theta_y if y==ly-1 else 0))))
            ]:
                xx=(x+dx)%lx; yy=(y+dy)%ly
                j=2*(xx*ly+yy)
                b=T*phase
                H[i:i+2,j:j+2]+=b
                H[j:j+2,i:i+2]+=b.conj().T
    return H

def negcount(H):
    e=eigvalsh(H,check_finite=False)
    return int(np.count_nonzero(e<0)),float(np.min(abs(e)))

def crossing_root(ky:float,theta_x:float)->tuple[float,float]:
    f=lambda s:determinant_formula(-np.sqrt(s),ky,theta_x)
    s=brentq(f,1,9,xtol=1e-13)
    q=np.arccos(2-np.sqrt(s))
    return float(s),float(q)

def main():
    print('R5 exact certificate: starting 459 8x8 rational determinants',flush=True)
    rec={'exact_algebra':rational_certificate()}
    print('R5 exact certificate PASS',flush=True)
    rng=np.random.default_rng(20261116)
    checks=[]
    for mx,ly,thx,thy in [(1,3,0.,0.),(2,3,0.67,1.12),(2,4,np.pi,np.pi),(3,4,1.2,2.3)]:
        H0=realspace_transverse(mx,ly,0,thx,thy)
        Hp=realspace_transverse(mx,ly,np.pi,thx,thy)
        eig0=eigvalsh(H0,check_finite=False)
        eigp=eigvalsh(Hp,check_finite=False)
        expected=[]
        for j in range(mx):
            tx=(thx+2*np.pi*j)/mx
            for n in range(ly):
                ky=(thy+2*np.pi*n)/ly
                expected.extend(eigvalsh(magnetic_block(ky,0,tx),check_finite=False))
        maxdiff=float(np.max(abs(np.sort(eig0)-np.sort(expected))))
        assert maxdiff<3e-12,(mx,ly,maxdiff)
        neg0,g0=negcount(H0); negpi,gpi=negcount(Hp)
        assert neg0==5*mx*ly and negpi==4*mx*ly,(mx,ly,neg0,negpi)
        assert g0>=GAMMA-1e-10 and gpi>=1.-1e-10
        checks.append({'mx':mx,'ly':ly,'theta_x':thx,'theta_y':thy,'n_flux':mx*ly,
                       'n_minus_0':neg0,'n_minus_pi':negpi,'spectral_flow':neg0-negpi,
                       'min_endpoint_0':g0,'min_endpoint_pi':gpi,'bloch_finite_unitary_max_energy_error':maxdiff})
    rec['full_2d_clean_tori']=checks
    print('R5 full 2D clean Peierls finite torus counts PASS',flush=True)
    # The exact determinant root is simple for *all* transverse momenta, including x twists.
    rows=[]
    for thx in np.linspace(-np.pi,np.pi,19):
        for ky in np.linspace(-np.pi,np.pi,25,endpoint=False):
            s,q=crossing_root(float(ky),float(thx))
            es=eigvalsh(magnetic_block(float(ky),q,float(thx)))
            d=determinant_formula(-np.sqrt(s),float(ky),float(thx))
            assert abs(d)<3e-10 and min(abs(es))<1e-10
            assert sum(abs(es)<1e-8)==1
            rows.append([thx,ky,s,q,min(abs(es))])
    with (DATA/'r5_twisted_magnetic_crossings.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['theta_x','ky','s_root','qz_positive_root','abs_closest_energy']);w.writerows(rows)
    rec['double_twist_roots']={'grid_points':len(rows), 'maximum_energy_residual':float(max(x[-1] for x in rows)),
                               'minimum_qroot':float(min(x[3] for x in rows)),
                               'maximum_qroot':float(max(x[3] for x in rows))}
    print('R5 twisted qz roots PASS',flush=True)
    # Finite samples with *unbounded* Gaussian draws in both independent transverse directions.
    b=.95*GAMMA
    disordered=[]
    for mx,ly,thx,thy,sigma,seed in [(2,3,0.,0.,.012,1001),(2,4,.67,1.12,.015,1002),(3,4,np.pi,np.pi,.008,1003)]:
        nsites=4*mx*ly
        v=np.random.default_rng(seed).normal(0,sigma,nsites)
        vclip=np.clip(v,-b,b)
        k=int(np.count_nonzero(abs(v)>b))
        counts=[]
        for vtest in [vclip,v]:
            n0,g0=negcount(realspace_transverse(mx,ly,0,thx,thy,vtest))
            np_,gp=negcount(realspace_transverse(mx,ly,np.pi,thx,thy,vtest))
            counts.append({'n_minus_0':n0,'n_minus_pi':np_,'flow':n0-np_,'gap_0':g0,'gap_pi':gp})
        assert counts[0]['flow']==mx*ly
        assert abs(counts[1]['flow']-mx*ly)<=4*k
        disordered.append({'mx':mx,'ly':ly,'sigma':sigma,'seed':seed,'theta_x':thx,'theta_y':thy,
                           'clipping_threshold':b,'number_exceeding_threshold':k,'rank_error_bound':4*k,
                           'clipped':counts[0],'gaussian':counts[1],
                           'gaussian_max_abs':float(max(abs(v)))})
    rec['Gaussian_full_2d_examples']=disordered
    print('R5 full 2D Gaussian rank/interlacing checks PASS',flush=True)
    conf=.001
    gaussian=[]
    for sigma in [.002,.003,.005,.008,.012,.018,.03,.06]:
        p=math.erfc(b/(math.sqrt(2)*sigma))
        for nflux in [6,24,96,384,1536]:
            finite=16*(p+math.sqrt(math.log(1/conf)/(8*nflux)))
            gaussian.append({'sigma':sigma,'n_flux':nflux,'n_sites':4*nflux,
                             'tail_probability':p,'expected_normalized_error_cap':16*p,
                             'high_probability_error_cap':finite,'event_probability_at_least':1-conf})
    rec['concentration_table']=gaussian
    with (DATA/'r5_gaussian_density_bounds.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(gaussian[0]));w.writeheader();w.writerows(gaussian)
    # Monte Carlo checks on a small but truly 2D torus for transparency, not for proof.
    mc=[];mx,ly=2,3;nf=mx*ly;n=4*nf;thx=.67;thy=1.12
    for sigma in [.008,.015,.03,.06,.12]:
        flow=[];bad=[]
        for _ in range(200):
            v=rng.normal(0,sigma,n)
            k=int(np.count_nonzero(abs(v)>b))
            n0,_=negcount(realspace_transverse(mx,ly,0,thx,thy,v))
            np_,_=negcount(realspace_transverse(mx,ly,np.pi,thx,thy,v))
            sf=n0-np_
            assert abs(sf-nf)<=4*k
            flow.append(sf);bad.append(k)
        mc.append({'sigma':sigma,'samples':len(flow),'n_flux':nf,'sample_avg_spectral_flow':float(np.mean(flow)),
                   'sample_avg_normalized_abs_error':float(np.mean(abs(np.array(flow)/nf-1))),
                   'sample_max_normalized_abs_error':float(np.max(abs(np.array(flow)/nf-1))),
                   'sample_avg_number_large_sites':float(np.mean(bad)),
                   'tail_prob':float(math.erfc(b/(math.sqrt(2)*sigma))),'proven_expected_error_cap':float(16*math.erfc(b/(math.sqrt(2)*sigma)))})
    rec['monte_carlo']=mc
    print('R5 Gaussian Monte Carlo and deterministic rank bound PASS',flush=True)
    # Plot exact magnetic roots against transverse x twist for several ky slices.
    f,ax=plt.subplots(figsize=(6.2,3.8))
    x=np.linspace(-np.pi,np.pi,160)
    for ky in [0,np.pi/8,np.pi/4,3*np.pi/8]:
        yr=[crossing_root(ky,float(xv))[1] for xv in x]
        ax.plot(x/np.pi,np.array(yr)/np.pi,label=f'$k_y a={ky/np.pi:.3f}\\pi$')
    ax.set(xlabel=r'$\theta_x /\pi$',ylabel=r'$q_z^{*}/\pi$',title=r'Exact magnetic-root shift for both transverse twists')
    ax.legend(loc='best',fontsize=8);ax.grid(alpha=.25)
    f.tight_layout();f.savefig(FIGS/'r5_two_twist_exact_roots.png',dpi=185);plt.close(f)
    f,ax=plt.subplots(figsize=(6.2,3.8))
    sig=np.geomspace(.0015,.055,240)
    p=np.array([math.erfc(b/(math.sqrt(2)*x)) for x in sig]);bd=16*p
    ax.semilogy(sig,bd,label=r'Exact proof bound $16\Pr(|V|>b)$')
    ax.semilogy([d['sigma'] for d in mc], [max(d['sample_avg_normalized_abs_error'],1e-12) for d in mc],
                'o',label=r'Finite 2D-torus sample mean (200 draws)')
    ax.axvline(b,color='.6',lw=1,ls=':',label=r'$b/t$')
    ax.set(xlabel=r'Gaussian strength $\sigma/t$',ylabel='normalized spectral-flow error',
           title='Unbounded Gaussian disorder: rigorous density envelope',ylim=(1e-12,40))
    ax.grid(alpha=.25,which='both');ax.legend(fontsize=7.5)
    f.tight_layout();f.savefig(FIGS/'r5_gaussian_thermodynamic_index.png',dpi=185);plt.close(f)
    with (DATA/'r5_magnetic_thermodynamic.json').open('w') as f:
        json.dump(rec,f,indent=2)
    print('R5 completed. gamma=',GAMMA,'b=',b,'sigma=.005 p=',math.erfc(b/(math.sqrt(2)*.005)),flush=True)

if __name__=='__main__':main()

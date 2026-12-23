#!/usr/bin/env python3
"""Analytic Cauchy/trapezoid + Gauss-Legendre + Matsubara-tail upper bounds.
The discretization bounds are valid in exact arithmetic; an independently reported
floating-point allowance is *not* a formally verified MPFR/interval rounding proof.
"""
import sys, math, csv, json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from casimir_torque_numeric import *

SIGMA=0.25
RHO=2.0
N_S=N_T=128
N_R=32
DELTA=.60 # um; explicit rigorous bound for complexified ribbon, documented in manuscript

def geo_mom_tail(q,N,p):
    # sum_{n>N} q^n sum_{k=0}^4 p[k] n^k
    s=[1/(1-q), q/(1-q)**2, q*(1+q)/(1-q)**3,
       q*(1+4*q+q*q)/(1-q)**4,
       q*(1+11*q+11*q*q+q**3)/(1-q)**5]
    n=N+1
    return math.fsum(p[k]*q**n*sum(math.comb(k,j)*n**(k-j)*s[j] for j in range(k+1)) for k in range(5))

def bound_ribbon(d_um,temp,N):
    # Complex domain: |Im(phi)|, |Im(psi)|<=.25, Bernstein ellipse of parameter rho=2 for 2r-1.
    # rmax<=1.125, R_eff_max<.553 um, |X|^2<=.35 um^2, hence |X|<.60 um.
    g2=d_um*d_um-2*d_um*DELTA-DELTA*DELTA
    if g2<=0: raise ValueError('complex-domain analyticity not certified')
    h=math.sqrt(g2)
    rmax=1.125
    radial=(R/1e-6 + (a+b)/1e-6*rmax*math.cosh(SIGMA)*math.cosh(SIGMA/2))
    z_max=((a+b)/1e-6*rmax*math.cosh(SIGMA)*math.cosh(SIGMA/2))
    if radial**2*math.cosh(2*SIGMA)+z_max**2>=DELTA**2:
        raise ValueError('analytic strip X bound fails')
    Jmax=(a*b/1e-12)*rmax*radial
    nvec=math.cosh(SIGMA/2)*math.sqrt(math.cosh(2*SIGMA)+1)
    ncomponent=math.cosh(SIGMA/2)*math.cosh(SIGMA)
    egrid=2/math.expm1(SIGMA*N_S)+2/math.expm1(SIGMA*N_T)+8*RHO**(-2*N_R)
    pref=2*KB*temp*chi_a/(4*math.pi)*beta_b/(1e-6)**3
    lam=2*math.pi*KB*temp/(H_BAR*C0)*1e-6 # kappa_1 per um
    Msum=0.
    for n in range(N+1):
        kap=n*lam
        xmax=kap*(d_um+DELTA)
        aa=1+xmax+xmax*xmax
        bb=3+3*xmax+xmax*xmax
        A_bound=math.exp(-kap*h)/h**3 *(
            bb*(nvec*(d_um+DELTA)*DELTA/h**2)+aa*ncomponent)
        M_n=Jmax*A_bound*A_bound
        xi=2*math.pi*KB*temp*n/H_BAR
        ff=lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)
        Msum+=M_n*ff*(.5 if n==0 else 1.)
    quad_abs=pref*(2*math.pi)**2*Msum*egrid
    # Bound omitted Matsubara modes for real geometry. Conservative bounding polynomials.
    g=(d_um-R/1e-6-max(a,b)/1e-6)
    D=(d_um+R/1e-6+max(a,b)/1e-6)
    t=lam*D
    q=math.exp(-2*lam*g)
    pol=[16,32*t,32*t*t,16*t**3,4*t**4]
    tail_sum=geo_mom_tail(q,N,pol)
    spectral_abs=(2*KB*temp*chi_a/(4*math.pi)*beta_b*V_a/(g*1e-6)**6)*tail_sum
    # Heuristic float cushion, not formal validated arithmetic:
    rounding_allowance=1e-11 * pref*(2*math.pi)**2*Msum
    return {'d_um':d_um,'T_K':temp,'N_modes':N,'Ns':N_S,'Nt':N_T,'Nr':N_R,
            'quadrature_Cauchy_bound_Nm':quad_abs,'spectral_tail_bound_Nm':spectral_abs,
            'rounding_allowance_heuristic_Nm':rounding_allowance,
            'complex_radius_lower_um':h,'strip_sigma':SIGMA,'Bernstein_rho':RHO,
            'grid_error_factor':egrid,'Msum_um_minus3':Msum,
            'actual_radial_complex_bound_um':math.sqrt(radial**2*math.cosh(2*SIGMA)+z_max**2)}

def main(out):
    rows=[]
    for d_um in [2.,4.,6.]:
        N={2.:32,4.:20,6.:16}[d_um]
        start=__import__('time').perf_counter()
        val,_=ribbon_born_torque(d_um*1e-6,300.,N_S,N_R,N_T)
        bnd=bound_ribbon(d_um,300.,N)
        # The numerical ribbon routine uses internal N chosen by point-kernel tail.
        # That truncation is not N above, so compute with matched fixed-N for exact certification.
        from casimir_torque_numeric import ribbon_nodes
        xx,yy,zz,ny,nz,nx,wx=ribbon_nodes(N_S,N_R,N_T,m=1)
        dx=d_um*1e-6-xx;dy=-yy;dz=-zz
        rr=np.sqrt(dx**2+dy**2+dz**2)
        hx=dx/rr;hy=dy/rr;hz=dz/rr
        ndoth=nx*hx+ny*hy+nz*hz
        terms=[]
        for j in range(N+1):
            xi=2*math.pi*KB*300*j/H_BAR
            x=xi*rr/C0
            aa=1+x+x*x;bb=3+3*x+x*x
            ef=np.exp(-x)/rr**3
            Ay=ef*(bb*ndoth*hy-aa*ny)
            Az=ef*(bb*ndoth*hz-aa*nz)
            term=np.dot(wx,Ay*Az)*lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)*(.5 if j==0 else 1.)
            terms.append(float(term))
        val=(2*KB*300*chi_a/(4*math.pi)*beta_b)*math.fsum(terms)
        res={'torque_Nm':val,**bnd,'time_seconds':__import__('time').perf_counter()-start}
        rows.append(res);print('CERTIFIED QUAD',res,flush=True)
    Path(out).mkdir(parents=True,exist_ok=True)
    (Path(out)/'geometry_bounds.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (Path(out)/'geometry_bounds.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else 'results')

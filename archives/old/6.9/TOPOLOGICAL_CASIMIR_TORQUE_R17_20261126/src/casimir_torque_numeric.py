#!/usr/bin/env python3
"""Reproducible quantum electrodynamic two-body interaction, Gaussian/Mobius/T^3/Solid-torus geometry.
SI units, no fitted material values. Dipole (mathematically certified spectral tail)
vs extended ribbon - point-probe Born term (convergence study only).
"""
import argparse, json, csv, math, time, hashlib
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy import constants as c
from scipy.integrate import quad
from scipy.special import gammaincc
from mpmath import mp

R, a, b, r_probe = .5e-6, .03e-6, .015e-6, .06e-6
chi_a, chi_b = .02, .02
omega_a, gamma_a = 1.5e15, .12e15
omega_b, gamma_b = 1.8e15, .14e15
V_a=2*math.pi**2*R*a*b
V_b=4*math.pi*r_probe**3/3
beta_a=V_a*chi_a/(4*math.pi)
beta_b=V_b*chi_b/(4*math.pi)
H_BAR, C0, KB=c.hbar,c.c,c.k

# epsilon(i xi) = 1 + chi * L(i xi) nn; passive causal Lorentz oscillator.
def lorentz(xi, omega, gamma):
    return omega**2 / (omega**2+gamma*xi+xi**2)

def a_poly(x):
    return 1+x+x*x

def nmax_for(d_m, temp, tolerance=1e-20):
    if temp==0: return 0
    h=2*math.pi*KB*temp*d_m/(H_BAR*C0)
    # q^n*(1+nx+n^2x^2)^2 for n≥1 bounded by monotonically eventually.
    N=8
    while True:
        z=(N+1)*h
        if math.exp(-2*z)*a_poly(z)**2< tolerance and z>8:
            return N
        N+=1
        if N>10000: raise ValueError('too many terms')

def spectral_bound_tail(temp, d_m, N):
    # Bound the sum over n>N of exp(-2n h)(1+n h+n^2 h^2)^2 via exact geometric moments.
    if not temp: raise ValueError('positive temperature required')
    h = 2*math.pi*KB*temp*d_m/(H_BAR*C0)
    q = math.exp(-2*h)
    if q == 0: return 0.0
    s=[1/(1-q), q/(1-q)**2, q*(1+q)/(1-q)**3,
       q*(1+4*q+q*q)/(1-q)**4,
       q*(1+11*q+11*q*q+q**3)/(1-q)**5]
    n=N+1
    sums=[q**n*sum(math.comb(k,j)*n**(k-j)*s[j] for j in range(k+1)) for k in range(5)]
    return sums[0]+2*h*sums[1]+3*h*h*sums[2]+2*h**3*sums[3]+h**4*sums[4]

def dipole_born_thermal(d_m, temp, N=None):
    if temp==0:
        fn=lambda x: math.exp(-2*x)*a_poly(x)**2*lorentz(C0*x/d_m,omega_a,gamma_a)*lorentz(C0*x/d_m,omega_b,gamma_b)
        integral,err=quad(fn,0.,60.,epsabs=1e-13,epsrel=2e-13,limit=500)
        # beyond 60 integral less than tail of frequency-independent positive W, negligible
        torque=H_BAR*C0*beta_a*beta_b*integral/(4*math.pi*d_m**7)
        # Analytic tail from the undisplaced static-permittivity majorant,
        # ∫_X^∞ e^-2x (1+x+x^2)^2 dx=e^-2X Q(X).
        X=60.
        Q=lambda X: .5*X**4+2*X**3+4.5*X**2+5.5*X+3.25
        spectral_tail=H_BAR*C0*beta_a*beta_b/(4*math.pi*d_m**7)*math.exp(-2*X)*Q(X)
        return torque, spectral_tail, integral, 0
    N=nmax_for(d_m,temp) if N is None else N
    n=np.arange(N+1,dtype=float)
    xi=2*math.pi*KB*temp*n/H_BAR
    x=xi*d_m/C0
    q=np.exp(-2*x)*a_poly(x)**2*lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)
    q[0]*=.5
    s=math.fsum(q.tolist())
    pref=KB*temp*beta_a*beta_b/(2*d_m**6)
    tail=pref*spectral_bound_tail(temp,d_m,N)
    return pref*s, tail, s, N

def dipole_born_thermal_mp(d_m,temp,precision=55,N=None):
    if temp<=0: raise ValueError('only T>0')
    with mp.workdps(precision):
        d=mp.mpf(str(d_m)); t=mp.mpf(str(temp))
        hb=mp.mpf(str(H_BAR)); k=mp.mpf(str(KB)); cc=mp.mpf(str(C0))
        ba=mp.mpf(str(beta_a)); bb=mp.mpf(str(beta_b))
        om_a=mp.mpf(str(omega_a)); ga=mp.mpf(str(gamma_a))
        om_b=mp.mpf(str(omega_b)); gb=mp.mpf(str(gamma_b))
        h=2*mp.pi*k*t*d/(hb*cc)
        if N is None: N=nmax_for(d_m,temp)
        total=mp.mpf(0)
        for n in range(N+1):
            xi=2*mp.pi*k*t*n/hb; x=h*n
            v=mp.exp(-2*x)*(1+x+x*x)**2 *om_a**2/(om_a**2+ga*xi+xi**2)*om_b**2/(om_b**2+gb*xi+xi**2)
            total+=v*(mp.mpf('0.5') if n==0 else 1)
        return float(k*t*ba*bb/(2*d**6)*total)

def dipole_resummed_thermal(d_m,temp,N=None):
    if temp==0: return float('nan')
    if N is None: N=nmax_for(d_m,temp)
    n=np.arange(N+1,dtype=float)
    xi=2*math.pi*KB*temp*n/H_BAR
    x=xi*d_m/C0
    interaction=beta_a*beta_b/d_m**6*np.exp(-2*x)*a_poly(x)**2*lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)
    # u(0)=ey, M_yy=1/4, (u^T M u)'|0 = m/2
    # dipole-resummed free energy log(1 - interaction*u^T M u)
    if np.any(interaction*.5>=1): raise ValueError('invalid point-scattering truncation')
    terms=(interaction*.5)/(1-interaction*.25)
    terms[0]*=.5
    return KB*temp*math.fsum(terms.tolist())

# Extended solid torus quadrature, B is treated as a point dipole with beta_b;
# A treated as a continuous uniaxial medium in first Born order.
def ribbon_nodes(Ns, Nr, Nt, m=1):
    s=(np.arange(Ns)+.5)*(2*math.pi/Ns) # midpoint; no boundary seam issue after disk integration
    t=(np.arange(Nt)+.5)*(2*math.pi/Nt)
    radial_nodes, radial_weights=leggauss(Nr)
    rr=(radial_nodes+1)/2
    wrr=radial_weights/2
    sg=s[:,None,None]; rr=rr[None,:,None]; tg=t[None,None,:]
    co=np.cos(sg); si=np.sin(sg)
    half_co=np.cos(sg/2); half_si=np.sin(sg/2)
    u=a*rr*np.cos(tg); v=b*rr*np.sin(tg)
    rad=R+u*half_co-m*v*half_si
    zz=m*u*half_si+v*half_co
    xx=rad*co+np.zeros_like(tg)
    yy=rad*si+np.zeros_like(tg)
    zz=zz+np.zeros_like(sg)
    nx=half_co*co+np.zeros_like(u)
    ny=half_co*si+np.zeros_like(u)
    nz=m*half_si+np.zeros_like(u)
    wx=(2*math.pi/Ns)*(2*math.pi/Nt)*wrr[None,:,None]*rr*rad*a*b
    wx=np.broadcast_to(wx, xx.shape)
    return (xx.ravel(), yy.ravel(),zz.ravel(),ny.ravel(),nz.ravel(),nx.ravel(),wx.ravel())

def ribbon_born_torque(d_m,temp,Ns=128,Nr=8,Nt=32,m=1):
    if temp<=0: raise ValueError('Use positive temperature')
    xx,yy,zz,ny,nz,nx,wx=ribbon_nodes(Ns,Nr,Nt,m=m)
    dx=(d_m-xx); dy=-yy; dz=-zz
    rr=np.sqrt(dx*dx+dy*dy+dz*dz)
    hx=dx/rr; hy=dy/rr; hz=dz/rr
    ndoth=nx*hx+ny*hy+nz*hz
    N=nmax_for(d_m,temp,1e-18)
    integral_sum=0.
    pref=(2*KB*temp *chi_a/(4*math.pi) * beta_b)
    for j in range(N+1):
        xi=2*math.pi*KB*temp*j/H_BAR
        x=xi*rr/C0
        aa=a_poly(x); bq=(3+3*x+x*x)
        ef=np.exp(-x)/rr**3
        Ay=ef*(bq*ndoth*hy-aa*ny)
        Az=ef*(bq*ndoth*hz-aa*nz)
        value=float(np.dot(wx,Ay*Az))
        factor=lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)
        integral_sum+=value*factor*(.5 if j==0 else 1.)
    return pref*integral_sum, N

def make_report(folder):
    out=Path(folder);out.mkdir(parents=True,exist_ok=True)
    data={'model':{
        'R_m':R,'a_m':a,'b_m':b,'probe_radius_m':r_probe,
        'V_A_m3':V_a,'V_B_m3':V_b,'betaA_m3':beta_a,'betaB_m3':beta_b,
        'chi_a':chi_a,'chi_b':chi_b,'omega_a_rads':omega_a,'gamma_a_rads':gamma_a,
        'omega_b_rads':omega_b,'gamma_b_rads':gamma_b,
        'c_m_s':C0,'hbar_J_s':H_BAR,'kB_J_K':KB},'data':[]}
    ds=[2.,4.,6.]
    ts=[0.,77.,300.,600.]
    for D in ds:
        d_m=D*1e-6
        for T in ts:
            val,tail,integral,N=dipole_born_thermal(d_m,T)
            mp_ref= dipole_born_thermal_mp(d_m,T) if T else None
            resum=dipole_resummed_thermal(d_m,T) if T else None
            rec={'d_um':D,'temperature_K':T,'point_Born_torque_Nm':val,'tail_bound_Nm':tail,
                 'spectral_value':integral,'N':N,'mpmath_torque_Nm':mp_ref,
                 'dipole_resummed_torque_Nm':resum}
            print('POINT',rec)
            data['data'].append(rec)
    results=[]
    for D in ds:
        for ns,nr,nt in [(48,6,16),(96,8,24),(192,12,32),(384,16,48)]:
            val,N=ribbon_born_torque(D*1e-6,300.,ns,nr,nt)
            rec={'d_um':D,'temperature_K':300.,'Ns':ns,'Nr':nr,'Nt':nt,
                 'ribbon_point_probe_torque_Nm':val,'N':N}
            print('GEOMETRY',rec)
            results.append(rec)
    data['ribbon_data']=results
    (out/'results.json').write_text(json.dumps(data,indent=2,ensure_ascii=False)+'\n')
    with (out/'point_dipole.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(data['data'][0]));wr.writeheader();wr.writerows(data['data'])
    with (out/'ribbon_point_probe.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(results[0]));wr.writeheader();wr.writerows(results)
    return data

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--out',default='results')
    args=ap.parse_args()
    make_report(args.out)

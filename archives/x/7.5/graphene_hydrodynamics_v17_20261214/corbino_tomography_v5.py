#!/usr/bin/env python3
"""V5 exact-model Corbino response-profile identification.

Reconstructs four dimensionless coefficients (A,D,L_a,L_b) from
four weak moments of a single spatially resolved theta-flow profile.
Numerical experiments are synthetic and not real graphene measurements.
The continuum Coulomb collision operator is not solved here.
"""
from __future__ import annotations
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.special import iv, kv
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR=Path(__file__).resolve().parent
R=3.0
p_true=np.array([1.,1.,2.,2.]) # A,D,L_a,L_b


def bessel_profile(A=1., D=1., La=2., Lb=2.):
    k=math.sqrt(A/D)
    def fund(t):
        return iv(1,k*t),kv(1,k*t)
    def strain_fund(t):
        return k*iv(0,k*t)-2*iv(1,k*t)/t,-k*kv(0,k*t)-2*kv(1,k*t)/t
    mat=[]; vec=[]
    for t, s, L in ((1.,-1.,La),(R,1.,Lb)):
        f1,f2=fund(t)
        g1,g2=strain_fund(t)
        mat.append([s*D*g1+L*f1,s*D*g2+L*f2])
        # Y_part=1/(A*t), QY_part=-2/(A*t*t).
        vec.append(2*s*D/(A*t*t)-L/(A*t))
    c=np.linalg.solve(np.array(mat),np.array(vec))
    def Y(t):
        t=np.asarray(t,dtype=float)
        return 1/(A*t)+c[0]*iv(1,k*t)+c[1]*kv(1,k*t)
    def DY(t):
        t=np.asarray(t,dtype=float)
        return -2/(A*t*t)+c[0]*(k*iv(0,k*t)-2*iv(1,k*t)/t) \
                     +c[1]*(-k*kv(0,k*t)-2*kv(1,k*t)/t)
    return Y,DY,c

Y,DY,coeff=bessel_profile(*p_true)

# All tests fixed in advance, independent of the unknown profile.
def h1(x): return (x-1)*(R-x)
def d1(x): return (R+1-2*x)-h1(x)/x
def h2(x): return h1(x)*(x-2)
def d2(x): return (R+1-2*x)*(x-2)+h1(x)-h2(x)/x
def h3(x): return (R-x)/(R-1)
def d3(x): return -1/(R-1)-h3(x)/x
def h4(x): return (x-1)/(R-1)
def d4(x): return 1/(R-1)-h4(x)/x
hlist=[h1,h2,h3,h4]
dlist=[d1,d2,d3,d4]


def moment_matrix(y,dy):
    rows=[]
    for h, dh in zip(hlist,dlist):
        rows.append([
            quad(lambda x:x*float(y(x))*h(x),1,R,epsabs=1e-12,epsrel=1e-12)[0],
            quad(lambda x:x*float(dy(x))*dh(x),1,R,epsabs=1e-12,epsrel=1e-12)[0],
            float(y(1))*h(1),R*float(y(R))*h(R)
        ])
    return np.array(rows)

M=moment_matrix(Y,DY)
b=np.array([quad(h,1,R)[0] for h in hlist])
assert np.linalg.norm(M@p_true-b,np.inf)<1e-12
sv=np.linalg.svd(M,compute_uv=False)
p_hat=np.linalg.solve(M,b)
assert abs(np.linalg.det(M))>1e-3
assert np.max(np.abs(p_hat-p_true))<1e-12

# Independent collocation solution; compare Bessel profile and velocity gradient.
xnodes=np.linspace(1,R,250)
s=solve_bvp(lambda x,w:np.vstack((w[1],-w[1]/x+w[0]/x**2 +(p_true[0]*w[0]-1/x)/p_true[1])),
            lambda wa,wb:np.array([-p_true[1]*(wa[1]-wa[0])+p_true[2]*wa[0],
                                p_true[1]*(wb[1]-wb[0]/R)+p_true[3]*wb[0]]),
            xnodes,np.vstack([np.full_like(xnodes,.15),np.zeros_like(xnodes)]),
            tol=1e-11,max_nodes=50000)
assert s.success,s.message
mesh=np.linspace(1,R,530)
err_bvp=float(max(np.max(np.abs(s.sol(mesh)[0]-Y(mesh))),
                  np.max(np.abs(s.sol(mesh)[1]-(DY(mesh)+Y(mesh)/mesh)))))
assert err_bvp < 5e-9,err_bvp

# Independent high-precision special-function quadrature of the four moments.
mp.mp.dps=42
k=mp.mpf(1);RR=mp.mpf(3)
def ii(z):return mp.besseli(1,z)
def kk(z):return mp.besselk(1,z)
def di(z):return mp.besseli(0,z)-2*mp.besseli(1,z)/z
def dk(z):return -mp.besselk(0,z)-2*mp.besselk(1,z)/z
MM=mp.matrix([[-di(1)+2*ii(1),-dk(1)+2*kk(1)],
              [di(3)+2*ii(3),dk(3)+2*kk(3)]])
# Boundary rhs at t=3 equals 2/9-2/3 = -4/9.
cc=mp.lu_solve(MM,mp.matrix([-4,mp.mpf(2)/9-mp.mpf(2)/3]))
def y_mp(x):
    x=mp.mpf(x)
    return 1/x+cc[0]*mp.besseli(1,x)+cc[1]*mp.besselk(1,x)
def d_mp(x):
    x=mp.mpf(x)
    return -2/x**2+cc[0]*di(x)+cc[1]*dk(x)
def hs_mp(x):return [(x-1)*(3-x),(x-1)*(3-x)*(x-2),(3-x)/2,(x-1)/2]
def dhs_mp(x):
    hs=hs_mp(x)
    return [4-2*x-hs[0]/x,
            (4-2*x)*(x-2)+hs[0]-hs[1]/x,
            -mp.mpf('.5')-hs[2]/x,
            mp.mpf('.5')-hs[3]/x]
# Fixed 64-point Gaussian quadrature at 42-digit precision; the smooth Bessel
# integrands have exponentially convergent quadrature. This is an independent
# numerical cross-check, not a validated interval enclosure.
xis, wis=mp.gauss_quadrature(64,'legendre')
M_mp=[[mp.mpf(0) for _ in range(4)] for __ in range(4)]
for z,w in zip(xis,wis):
    x=mp.mpf(2)+z  # affine map [-1,1] --> [1,3]
    yy=y_mp(x); dyy=d_mp(x)
    hs=hs_mp(x); dhs=dhs_mp(x)
    for j in range(4):
        M_mp[j][0]+=w*x*yy*hs[j]
        M_mp[j][1]+=w*x*dyy*dhs[j]
for j in range(4):
    M_mp[j][2]=y_mp(1)*hs_mp(mp.mpf(1))[j]
    M_mp[j][3]=3*y_mp(3)*hs_mp(mp.mpf(3))[j]

max_highprec_difference=max(abs(float(M_mp[i][j])-M[i,j]) for i in range(4) for j in range(4))
assert max_highprec_difference<2e-12,max_highprec_difference
mp_resid=mp.matrix(M_mp)*mp.matrix([1,1,2,2])-mp.matrix([mp.mpf(4)/3,0,1,1])
assert max(abs(w) for w in mp_resid)<mp.mpf('1e-34'),list(mp_resid)

# Deterministic H^1-profile error bound for fixed tests:
# ||e||_*^2 = int x(|e|^2 + |e'-e/x|^2) dx.
#  C_tr=1/sqrt(R-1)+sqrt(2*(R-1)), valid for both endpoint traces.
C_tr=1/math.sqrt(R-1)+math.sqrt(2*(R-1))
K2=sum(quad(lambda x:x*(h(x)**2+dh(x)**2),1,R,epsabs=1e-12)[0]
       + C_tr**2*(h(1)**2+R**2*h(R)**2)
       for h,dh in zip(hlist,dlist))
K=math.sqrt(K2)
K2_exact=1033/105+20*math.sqrt(2)+(95/2)*math.log(3)
assert abs(K2-K2_exact)<5e-12,(K2,K2_exact)

# Smooth perturbation, including contact-amplitude errors.
def g(x):return 0.4+np.sin(np.pi*(x-1)/2)+0.3*np.cos(np.pi*(x-1))
def gp(x):return np.pi/2*np.cos(np.pi*(x-1)/2)-0.3*np.pi*np.sin(np.pi*(x-1))
gnorm=math.sqrt(quad(lambda x:x*(g(x)**2+(gp(x)-g(x)/x)**2),1,R,epsabs=1e-12)[0])


def perturbed_data(epsilon):
    y=lambda x:Y(x)+epsilon*g(x)/gnorm
    dy=lambda x:DY(x)+epsilon*(gp(x)-g(x)/x)/gnorm
    mat=moment_matrix(y,dy)
    sing=float(np.linalg.svd(mat,compute_uv=False)[-1])
    inferred=np.linalg.solve(mat,b)
    directerr=float(np.linalg.norm(inferred-p_true))
    # A posteriori error estimate using ONLY observed matrix singular value,
    # a known deterministic H1 profile tolerance, and the inferred parameters.
    assert sing>K*epsilon
    bound=K*epsilon/(sing-K*epsilon)*float(np.linalg.norm(inferred))
    assert directerr<=bound+1e-12,(directerr,bound)
    return dict(eps=epsilon,params=inferred.tolist(),singular_value=sing,
                norm_error=directerr,proven_norm_upper=bound)

demo=perturbed_data(1e-6)
scans=[perturbed_data(z) for z in np.geomspace(1e-8,1e-4,20)]
assert abs(demo['params'][0]-1)<3e-4
assert abs(demo['params'][1]-1)<3e-4

# Graphs (all synthetic): profile, moment matrix, and uniform stability bound.
fig,axs=plt.subplots(1,3,figsize=(12.3,3.45))
xx=np.linspace(1,R,350)
axs[0].plot(xx,Y(xx),label=r'$Y(x)$: tangential response',linewidth=2)
axs[0].plot(xx,1/xx,linestyle='--',label=r'$f(x)=1/x$')
axs[0].set(xlabel=r'$x=r/a$',ylabel='Dimensionless response',title='Profile breaks rank-one limit')
axs[0].legend(fontsize=7)
axs[1].imshow(M,cmap='PuBu',aspect='auto')
for i in range(4):
    for j in range(4):
        axs[1].text(j,i,f'{M[i,j]:.3f}',ha='center',va='center',fontsize=8,
                    color='black')
axs[1].set_xticks(range(4),[r'$A$',r'$D$',r'$L_a$',r'$L_b$'])
axs[1].set_yticks(range(4),['$h_1$','$h_2$','$h_3$','$h_4$'])
axs[1].set_title('Four weak moments / four unknowns')
axs[2].loglog([s['eps'] for s in scans],[s['norm_error'] for s in scans],
              label='Recovered parameter error')
axs[2].loglog([s['eps'] for s in scans],[s['proven_norm_upper'] for s in scans],
              linestyle='--',label='Theorem error ceiling')
axs[2].set(xlabel=r'Assigned profile $H^1_*$ error $\varepsilon$',
           ylabel=r'$\|\widehat p-p\|_2$',title='Deterministic stability')
axs[2].legend(fontsize=7)
fig.tight_layout()
fig.savefig(DIR/'figure_tomography_v5.pdf',bbox_inches='tight')
fig.savefig(DIR/'figure_tomography_v5.png',dpi=185,bbox_inches='tight')
plt.close(fig)

out={
    'title':'Four-coefficient Corbino profile tomography, cumulative V5',
    'synthetic':True,'geometry_ratio':R,'fixed_tests':['(x-1)(3-x)','(x-1)(3-x)(x-2)','(3-x)/2','(x-1)/2'],
    'true_dimless_params':p_true.tolist(),'recovered_exact_model':p_hat.tolist(),
    'moment_matrix':M.tolist(),'rhs':b.tolist(),'singular_values':sv.tolist(),
    'matrix_determinant_floating':float(np.linalg.det(M)),
    'H1_error_constant_K':K,'H1_error_constant_K2':K2,
    'K2_analytic':'1033/105 + 20 sqrt(2) + (95/2) ln(3)',
    'Bessel_collocation_max_deviation':err_bvp,
    'mpmath_42digit_gauss64_max_difference':max_highprec_difference,
    'boundary_profile_Y':[float(Y(1)),float(Y(R))],
    'synthetic_H1_error_demo':demo,'error_scan':scans,
    'status':{'continuous_four_parameter_identifiability':'exact global theorem',
              'adaptive_four_test_full_rank':'exact positive weighted CS determinant',
              'fixed_four_test_reference':'numerical nonzero singular value, not interval certified',
              'profile_stability':'exact a posteriori bound, under specified H1 error',
              'actual_experiment':'not performed',
              'continuous_Coulomb_collision_inversion':'not performed'}
}
(DIR/'tomography_v5.json').write_text(json.dumps(out,indent=2)+'\n')
print('V5 PASS: determinant=',out['matrix_determinant_floating'],'sigma_min=',sv[-1],
      'K=',K,'max high-precision difference=',max_highprec_difference,
      'a-posteriori bound=',demo['proven_norm_upper'],'observed error=',demo['norm_error'])

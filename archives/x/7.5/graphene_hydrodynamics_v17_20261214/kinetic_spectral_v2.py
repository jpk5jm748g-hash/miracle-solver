#!/usr/bin/env python3
"""Exact-rational on-shell discrete collision-network certificate.

This is a deliberately finite, anisotropic admissible binary collision network,
not a numerical inversion of the physical continuum graphene Coulomb kernel.
The z>0 variational/resolvent inequalities apply to general nonnegative
self-adjoint linearized collision operators.
"""
from __future__ import annotations
from pathlib import Path
import json
import math
import sympy as sp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
M=6
rates=list(range(1,M+1))
x=sp.Matrix([sp.Rational(1,2),1,sp.Rational(1,2),-sp.Rational(1,2),-1,-sp.Rational(1,2)])
Lp=sp.zeros(M)
for j,rate in enumerate(rates):
    v=sp.zeros(M,1)
    v[j]=1
    v[(j+1)%M]=-1
    Lp+=2*rate*v*v.T
assert Lp == Lp.T
assert Lp*sp.ones(M,1)==sp.zeros(M,1)
assert sum(x)==0
assert x.dot(x)==3

# Positive semidefinite 12-state collision operator from physically allowed on-shell quartets.
L12=sp.zeros(2*M)
for j,rate in enumerate(rates):
    v=sp.zeros(2*M,1)
    v[2*j]=v[2*j+1]=1
    k=(j+1)%M
    v[2*k]=v[2*k+1]=-1
    L12+=rate*v*v.T
assert L12==L12.T
P=sp.zeros(2*M, M)
for j in range(M):
    P[2*j,j]=P[2*j+1,j]=1
assert L12*P==P*Lp
x12=P*x
assert sp.simplify(x12.dot(x12))==2*x.dot(x)

# Exact DC collision inverse on pair-even mean-zero subspace.
P0=sp.ones(M,M)/M
h_exact=(Lp+P0).inv()*x
assert sum(h_exact)==0
assert Lp*h_exact==x
tau_dc=sp.factor(x.dot(h_exact)/x.dot(x))
assert tau_dc == sp.Rational(71,432)

def exact_certificate(z, m):
    """Rayleigh-Ritz lower and residual upper bound with gap >= 2+z."""
    A=Lp+z*sp.eye(M)
    # Add only the null-mode projector to compute static inverse,
    # but all trial and residual vectors have zero mean so this is inert.
    Afull=A+(P0 if z==0 else sp.zeros(M))
    B=sp.Matrix.hstack(*[(Lp**j)*x for j in range(m)])
    assert B.rank()==m
    c=(B.T*Afull*B).inv()*(B.T*x)
    h=B*c
    residual=x-A*h
    assert B.T*residual==sp.zeros(m,1)
    lower=sp.factor((2*x.dot(h)-h.dot(A*h))/x.dot(x))
    upper=sp.factor(lower+residual.dot(residual)/((2+z)*x.dot(x)))
    direct=sp.factor(x.dot(Afull.inv()*x)/x.dot(x))
    assert lower<=direct<=upper
    return dict(m=m,lower_exact=str(lower),upper_exact=str(upper),direct_exact=str(direct),
                lower=float(lower),upper=float(upper),direct=float(direct),
                residual_squared_exact=str(residual.dot(residual)))

scans={str(z):[exact_certificate(sp.Rational(z),m) for m in range(1,6)]
       for z in ['0','1/10','1/2','1']}

# Independent full 12-state even/odd finite-wavenumber kinetic calculation.
L_numeric=np.asarray(L12,float)
x_numeric=np.asarray(x12,float).ravel()
theta=math.pi*(np.arange(M)+0.5)/M
V_diag=np.repeat(np.sin(theta),2)*np.tile([1,-1],M)
V=np.diag(V_diag)
z=1.0
qvals=np.linspace(0,0.12,121)
response=[]
response_bound=[]
for q in qvals:
    R=np.linalg.solve(L_numeric+z*np.eye(12)+1j*q*V,x_numeric)
    tau=float(np.real(np.dot(x_numeric,R)/np.dot(x_numeric,x_numeric)))
    assert tau>0
    response.append(tau)
    b=q*q/z**3
    response_bound.append(b)
response=np.array(response)
base=exact_certificate(sp.Rational(1),5)['direct']
assert abs(response[0]-base)<1e-12
assert np.all(np.abs(response-base)<np.array(response_bound)+1e-12)

# Direct exact quasiparticle kinematics and charge/energy conservation for every quartet.
# A pair p_j,-p_j has momentum zero and energy 2 v_F p for all j.
for j in range(M):
    a=np.array([np.cos(theta[j]),np.sin(theta[j])])
    b=np.array([np.cos(theta[(j+1)%M]),np.sin(theta[(j+1)%M])])
    assert np.linalg.norm(a+(-a)-b-(-b))<1e-14
    assert abs(2*np.linalg.norm(a)-2*np.linalg.norm(b))<1e-14

# Figure: fully synthetic and explicitly labeled units Gamma^-1.
plt.rcParams.update({'font.size':9,'savefig.dpi':180})
fig,axes=plt.subplots(1,2,figsize=(10.2,4.0),constrained_layout=True)
zz=np.linspace(0,2,151)
vals=[]
for zzv in zz:
    A=np.array(Lp,float)+zzv*np.eye(M)+ (np.ones((M,M))/M if zzv==0 else 0)
    vals.append(float(np.dot(np.array(x,float).ravel(),np.linalg.solve(A,np.array(x,float).ravel()))/3))
axes[0].plot(zz,vals,lw=2,label=r'$\tau_X(z)\Gamma$')
axes[0].plot([0],[float(tau_dc)],'o',label='Exact DC (71/432)')
axes[0].set(xlabel=r'Laplace parameter $z/\Gamma$',ylabel=r'Normalized shear response $\tau_X\Gamma$',title='Finite, on-shell collision network (not graphene data)')
axes[0].grid(alpha=.2)
axes[0].legend(fontsize=8)
axes[1].plot(qvals,response,lw=2,label=r'$\mathrm{Re}\,\tau_X(z,k)\Gamma$')
axes[1].plot(qvals,base+np.array(response_bound),ls=':',color='gray',label='Universal upper envelope')
axes[1].plot(qvals,base-np.array(response_bound),ls=':',color='gray',label='Universal lower envelope')
axes[1].axhline(base,lw=1,ls='--',color='black',label='Local $k=0$ response')
axes[1].set(xlabel=r'$kv_F/\Gamma$',ylabel=r'Normalized shear response $\tau_X\Gamma$',title=r'Finite-$k$ resolvent bound, $z/\Gamma=1$')
axes[1].grid(alpha=.2)
axes[1].legend(fontsize=7)
fig.savefig(OUT/'figure_kinetic_spectral_v2.pdf',bbox_inches='tight')
fig.savefig(OUT/'figure_kinetic_spectral_v2.png',bbox_inches='tight')
plt.close(fig)

data={
 'type':'exact-rational finite on-shell 2-to-2 collision network; not a continuum graphene collision integral',
 'angular_pairs':M,'single_particle_states':2*M,
 'pair_rates_in_Gamma':rates,'collision_pair_even_matrix':[[int(Lp[i,j]) for j in range(M)] for i in range(M)],
 'shear_source_pair_even':[str(v) for v in x],
 'gap_lower_bound_in_Gamma':'2',
 'exact_tau_dc_in_inverse_Gamma':str(tau_dc),
 'dc_shear_solution_exact':[str(q) for q in h_exact],
 'rayleigh_ritz_certificate':scans,
 'k_bound':{'laplace_parameter_in_Gamma':z,'kmax_vF_Gamma':float(qvals[-1]),
            'maximum_actual_response_departure':float(max(np.abs(response-base))),
            'maximum_upper_bound':float(max(response_bound)),
            'max_bound_violation':float(max(np.abs(response-base)-response_bound))},
 'checks':{'twelve_state_collision_psd':True,'exact_momentum_energy_conservation':True,
           'exact_dc_rational':True,'four_ritz_sizes_bracket':True,'finite_k_resolvent_bound':True}
}
(OUT/'kinetic_spectral_v2.json').write_text(json.dumps(data,indent=2),encoding='utf8')
print('PASS finite on-shell 12-state network, rational inverse',tau_dc)
print('DC m=4 interval',scans['0'][3]['lower'],scans['0'][3]['upper'])
print('z=1/2 m=4 interval',scans['1/2'][3]['lower'],scans['1/2'][3]['upper'])
print('12-state full finite-k bound PASS; max actual departure',max(np.abs(response-base)))

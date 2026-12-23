#!/usr/bin/env python3
"""R10: passive two-port unit-flux routing exclusively via internal elasticity.

1. An exact all-rational four-mass positive spring certificate.
2. A one-body curved-torus full-vector P1 FEM numerical comparison.
3. An exact two-ground-spring error/Gaussian event bound.

The smooth 3-D existence theorem is proved in paper.tex using Korn's
free-elasticity gap and an explicit rigid-motion projection; the P1 FEM
below does NOT furnish a smooth-geometry error enclosure.
"""
from __future__ import annotations
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sy
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import spsolve

from r5_curved_solid_torus import assemble

ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'
FIG=ROOT/'figures'

def rational_network():
    c=sy.Rational(1); g=sy.Rational(9,16)
    kh=sy.Rational(11,8); kp=sy.Rational(8,3); z=sy.Rational(2)
    P=sy.Matrix([[0,1],[1,0]])
    A=(kp+c)*sy.eye(2)
    C=sy.Matrix([[kh+c+g,-g],[-g,kh+c+g]])
    X=sy.simplify(A-z*sy.eye(2)-c*c*(C-z*sy.eye(2)).inv())
    S=sy.simplify((X-sy.I*sy.eye(2))*(X+sy.I*sy.eye(2)).inv())
    assert X==-P
    assert S==sy.I*P
    assert C-z*sy.eye(2)==sy.Matrix([[sy.Rational(15,16),-sy.Rational(9,16)],[-sy.Rational(9,16),sy.Rational(15,16)]])
    assert (C-z*sy.eye(2)).det()==sy.Rational(9,16)
    assert all(q>0 for q in (c,g,kh,kp))
    # No bypass: neither A nor the original spring-energy matrix has
    # any port1-to-port2 coupling. Setting the internal bridge g=0
    # suppresses the off-diagonal Schur self-energy identically.
    C_cut=sy.diag(kh+c,kh+c)
    X_cut=A-z*sy.eye(2)-c*c*(C_cut-z*sy.eye(2)).inv()
    assert X_cut[0,1]==0
    full=sy.Matrix([
      [kp+c,0,-c,0],
      [0,kp+c,0,-c],
      [-c,0,kh+c+g,-g],
      [0,-c,-g,kh+c+g]
    ])
    assert full[0,1]==0 and full[0,3]==0 and full[1,2]==0
    assert all(ev>0 for ev in full.eigenvals())
    return {'positive_springs':{'port_to_body':'1','body_cross':'9/16',
              'body_to_ground':'11/8','port_to_ground':'8/3'},
            'unit_masses':True,'frequency_squared':'2','lead_radiation':'1',
            'internal_dynamic_matrix':str(C-z*sy.eye(2)),
            'internal_spectral_gap_min':'3/8','effective_port_dynamic_matrix':str(X),
            'scattering_matrix':str(S),
            'reflectance_exact':'0','swap_efficiency_exact':'1',
            'direct_port_to_port_spring':False,
            'internal_cross_spring_removed_offdiag_exact':'0'}

def gaussian_ground_certificate():
    eps=F(3,5000)
    lower=F(4)/(4+8*eps*eps+eps**4)
    assert lower>F(999999,1000000)
    # Both port grounds remain positive under |e_j|<=eps.
    assert F(8,3)>eps
    # The exact efficiency of arbitrary real port-ground detunings is
    # eta=4 / ((2-e1e2)^2+(e1+e2)^2).
    a,b=sy.symbols('a b', real=True)
    P=sy.Matrix([[0,1],[1,0]])
    X=-P+sy.diag(a,b)
    D=X+sy.I*sy.eye(2)
    S=sy.simplify(sy.eye(2)-2*sy.I*D.inv())
    exact_eta=sy.simplify(S[1,0]*sy.conjugate(S[1,0]))
    target=4/((2-a*b)**2+(a+b)**2)
    assert sy.simplify(exact_eta-target)==0
    # For 12 arbitrary correlated standard normal marginals and
    # each |Z_j|<=6, both |e_j|<=36/60000=3/5000.
    # Union bound: 1-24 exp(-18) > 0.9999996.
    import math
    prob=1-24*math.exp(-18)
    assert prob>0.9999996
    return {'detunings_e1_e2':'independent real shifts of port ground springs',
            'exact_eta':'4 / ((2-e1*e2)^2 + (e1+e2)^2)',
            'bound_if_abs_ej_le_3_over_5000':str(lower),
            'bound_decimal':float(lower),
            'gaussian_definition':'e1=sum(Z1..Z6)/60000; e2=sum(Z7..Z12)/60000',
            'marginals':'12 standard normal, arbitrary correlation',
            'event':'max |Zj| <= 6',
            'probability_lower':'1-24*exp(-18)',
            'probability_lower_decimal':prob,
            'efficiency_above':'0.999999',
            'full_quartic_common_ground_detuning':True}

def fem_single_torus():
    # Single solid torus, standard *periodic* seam; not a two-bath
    # exchange-holonomy geometry. Ports are at distinct azimuthal nodes.
    K,M,meta=assemble(12,8,+1)
    n=K.shape[0]
    assert n==324
    i,j=2,29            # z-displacements at angles 0 and pi/6, interior disk centers
    c=20.;m=20.;z=2.
    attachments=np.zeros(n);attachments[i]=c;attachments[j]=c
    B=np.zeros((n,2));B[i,0]=c;B[j,1]=c
    Cminus=K/1e6+6*M+diags(attachments,format='csr')
    V=spsolve(Cminus,B)
    sig=B.T@V
    s=0.5*(sig[0,0]+sig[1,1]);h=0.5*(sig[0,1]+sig[1,0])
    assert h>0
    assert abs(sig[0,0]-sig[1,1])<1e-11
    # Ground springs can be positive by choosing port mass m large enough:
    kp=z*m-c+s
    gamma=h
    assert kp>0 and gamma>0
    P=np.array([[0.,1.],[1.,0.]])
    X=(kp+c-z*m)*np.eye(2)-sig
    S=np.eye(2)-2j*gamma*np.linalg.inv(X+1j*gamma*np.eye(2))
    err=float(np.linalg.norm(S-1j*P,ord=2))
    assert err<1e-9,err
    # Independent full (2+324)-DOF solve with no Schur reduction.
    portblock=csr_matrix((kp+c-z*m+1j*gamma)*np.eye(2))
    full=bmat([[portblock,-csr_matrix(B.T)],[-csr_matrix(B),Cminus]],format='csr')
    source=np.zeros((n+2,2),dtype=complex);source[:2,:]=np.eye(2)
    solution=spsolve(full,source)
    direct=np.eye(2)-2j*gamma*solution[:2,:]
    res=np.linalg.norm(full@solution-source)/(1+np.linalg.norm(source))
    mismatch=float(np.linalg.norm(S-direct,ord=2))
    assert mismatch<1e-9,mismatch
    assert res<1e-8,res
    assert np.linalg.norm(S.conj().T@S-np.eye(2))<1e-9
    assert abs(S[1,0])**2 >1-1e-9
    # Conforming FEM mesh makes the self energy h positive, but does not
    # constitute a certified bound for the exact smooth toroidal continuum.
    return {
      'scope':'single connected curved-polyhedral full-vector 3D Hooke torus; two separated local z-displacement springs; matched ideal leads',
      'geometry':'R=2,a=0.5; clamped lateral wall; periodic (not geometric Möbius) seam',
      'vector_elastic_DOF':n,'tetrahedra':meta['tetrahedra'],
      'port_DOF':2,'full_DOF':n+2,'port_1_DOF_index':i,'port_2_DOF_index':j,
      'angular_patch_separation_radians':'pi/6','distributed_spring_strength':c,
      'port_mass':m,'ground_spring':kp,'radiation_stiffness_gamma':gamma,
      'selfenergy_11':float(sig[0,0]),'selfenergy_22':float(sig[1,1]),
      'selfenergy_12':float(sig[0,1]),'selfenergy_21':float(sig[1,0]),
      'direct_port_coupling':False,
      'swap_efficiency_numerical':float(abs(S[1,0])**2),
      'reflection_power_numerical':float(abs(S[0,0])**2),
      'scattering_difference_from_iP':err,
      'independent_326_direct_vs_schur_difference':mismatch,
      'independent_326_direct_linear_residual':float(res),
      'fem_to_smooth_torus_error_certified':False,
      'geometric_Moebius_connector_certified':False
    }

def make_figures(network,fem,cert):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyBboxPatch
    FIG.mkdir(exist_ok=True)
    fig,ax=plt.subplots(figsize=(8.1,3.1));ax.set_xlim(-.2,8.2);ax.set_ylim(-.4,2.5)
    for x,y,label,kind in ((.9,1.45,'Port 1','port'),(3,1.45,'Body 1','body'),
                            (5,1.45,'Body 2','body'),(7.1,1.45,'Port 2','port')):
       c=Circle((x,y),.42,fill=False,lw=2)
       ax.add_patch(c);ax.text(x,y,label,ha='center',va='center',fontsize=9)
    for x1,x2,name in ((1.34,2.55,'c=1'),(3.45,4.55,'g=9/16'),(5.45,6.66,'c=1')):
       ax.plot([x1,x2],[1.45,1.45],lw=2);ax.text((x1+x2)/2,1.8,name,ha='center',fontsize=9)
    ax.text(.9,.25,'Ground: 8/3',ha='center',fontsize=9)
    ax.text(3,.25,'Ground: 11/8',ha='center',fontsize=9)
    ax.text(5,.25,'Ground: 11/8',ha='center',fontsize=9)
    ax.text(7.1,.25,'Ground: 8/3',ha='center',fontsize=9)
    ax.set_title('R10: passive perfect swap with no direct port-to-port spring')
    ax.axis('off');fig.tight_layout();fig.savefig(FIG/'fig20_r10_no_bypass_network.pdf');plt.close(fig)
    es=np.linspace(-.02,.02,101)
    e1,e2=np.meshgrid(es,es)
    eta=4/((2-e1*e2)**2+(e1+e2)**2)
    fig,ax=plt.subplots(figsize=(6.5,4.2));im=ax.imshow(1-eta,extent=[es.min(),es.max(),es.min(),es.max()],origin='lower',aspect='auto')
    fig.colorbar(im,ax=ax,label='Exact loss $1-\\eta$')
    ax.set(xlabel='Ground shift $e_1$',ylabel='Ground shift $e_2$',title='R10: exact two-error passive-network loss')
    fig.tight_layout();fig.savefig(FIG/'fig21_r10_ground_robustness.pdf');plt.close(fig)

def run():
    RES.mkdir(exist_ok=True)
    finite=rational_network()
    gauss=gaussian_ground_certificate()
    fem=fem_single_torus()
    make_figures(finite,fem,gauss)
    out={'finite_network_exact':finite,'gaussian_event_and_robustness':gauss,
         'single_connected_torus_FEM_only':fem,
         'continuous_single_torus_theorem':'see paper.tex R10: Korn-rigid projector positivity, exact Schur calibration; no FEM inference',
         'smooth_torus_Moebius_seam_realized':False,
         'device_measured':False}
    (RES/'r10_no_bypass_certificate.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n')
    return out
if __name__=='__main__':
    print(json.dumps(run(),indent=2,ensure_ascii=False))

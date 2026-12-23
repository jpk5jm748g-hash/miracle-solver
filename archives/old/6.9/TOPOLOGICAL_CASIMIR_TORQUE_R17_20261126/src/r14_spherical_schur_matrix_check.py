#!/usr/bin/env python3
"""Independent synthetic 6x6 block check of exact R14 derivative identities.
NOT a 3D Maxwell field solve or a proof of the continuum geometry bounds.
"""
import numpy as np, json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261124)
A=rng.normal(size=(3,3)); Pab=.025*(A+A.T)/2
Paa=.4*np.eye(3); Pbb=(1/3)*np.eye(3)
P=np.block([[Paa,Pab],[Pab.T,Pbb]])
sp=np.linalg.eigvalsh(P)
assert min(sp)>0 and max(sp)<1
n=np.array([0.6,0.8,0.0]); PiA=np.outer(n,n)
JA=np.eye(3); JB=np.eye(3); J=np.vstack([JA,JB])
x,y=.02,.032

def calc(theta):
    u=np.array([0,np.cos(theta),np.sin(theta)])
    ud=np.array([0,-np.sin(theta),np.cos(theta)])
    PiB=np.outer(u,u)
    PiBp=np.outer(ud,u)+np.outer(u,ud)
    Da=x*PiA; Db=y*PiB
    D=np.block([[Da,np.zeros((3,3))],[np.zeros((3,3)),Db]])
    K=np.linalg.inv(np.eye(6)+P@D)
    M=D@K
    Ma=Da@np.linalg.inv(np.eye(3)+Paa@Da)
    Mb=Db@np.linalg.inv(np.eye(3)+Pbb@Db)
    Q=np.trace(J.T@M@J-JA.T@Ma@JA-JB.T@Mb@JB)
    F=K@J; FA=F[:3,:]; FB=F[3:,:]
    FB0=np.linalg.inv(np.eye(3)+Pbb@Db)@JB
    Delta=FB-FB0
    q_der=y*np.trace(FB.T@PiBp@FB-FB0.T@PiBp@FB0)
    f=1/(1+y/3)
    q_reduced=-2*x*y*f*np.trace((PiBp@JB).T@Pab.T@PiA@FA)+y*np.trace(Delta.T@PiBp@Delta)
    q_born=-2*x*y*np.trace((PiBp@JB).T@Pab.T@PiA@JA)
    return dict(q=Q,q_der=q_der,q_reduced=q_reduced,q_born=q_born,
       sphere_identity_error=np.linalg.norm(FB0-(np.eye(3)-y/(3+y)*PiB)@JB))

errs=[]
for theta in [0.0,0.31,1.1,2.7]:
    z=calc(theta)
    h=1e-5
    finite=(calc(theta+h)['q']-calc(theta-h)['q'])/(2*h)
    err1=abs(z['q_der']-finite)
    err2=abs(z['q_der']-z['q_reduced'])
    errs.append({'theta':theta,'finite_diff':finite,'exact_derivative':z['q_der'],
         'spherical_reduction':z['q_reduced'],'error_finite_diff':err1,
         'error_spherical_reduction':err2,'sphere_exact_uniform_error':z['sphere_identity_error']})
    assert err1<1e-10 and err2<1e-14 and z['sphere_identity_error']<1e-15,(theta,err1,err2)
print('R14 SPHERE-RESOLVENT ALGEBRA: independent finite-matrix test PASS')
print('maximum finite-difference discrepancy',max(r['error_finite_diff'] for r in errs))
print('maximum exact reduction discrepancy',max(r['error_spherical_reduction'] for r in errs))
(root/'results/r14_spherical_matrix_check.json').write_text(json.dumps({'scope':'algebraic 6x6 proxy only, no 3D continuum direct solve','eigenvalues_P':sp.tolist(),'tests':errs},indent=2)+'\n')

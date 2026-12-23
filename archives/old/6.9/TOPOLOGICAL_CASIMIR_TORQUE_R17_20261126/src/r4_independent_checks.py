#!/usr/bin/env python3
"""Independent R4 non-certifying cubature, projection moments and spectral identities.
Uses actual finite three-dimensional volumes, not the ring centerline.
"""
import json,math,sys
from pathlib import Path
import numpy as np
from numba import njit
from scipy.integrate import quad
from fractions import Fraction as F
from casimir_torque_numeric import ribbon_nodes,V_a,V_b
from full_volume_born import sphere_nodes

@njit(cache=True)
def static_proj(ax,ay,az,nx,ny,nz,aw,bx,by,bz,bw):
    AA=0.0;BB=0.0;AB=0.0
    for ia in range(len(ax)):
        aa=0.0;bb=0.0;cc=0.0
        for ib in range(len(bx)):
            dx=bx[ib]-ax[ia];dy=by[ib]-ay[ia];dz=bz[ib]-az[ia]
            rsq=dx*dx+dy*dy+dz*dz
            rr=math.sqrt(rsq)
            nh=(nx[ia]*dx+ny[ia]*dy+nz[ia]*dz)/rr
            ry=dy/rr;rz=dz/rr
            jy=(3*nh*ry-ny[ia])/(rr**3)
            jz=(3*nh*rz-nz[ia])/(rr**3)
            aa+=bw[ib]*jy*jy
            bb+=bw[ib]*jz*jz
            cc+=bw[ib]*jy*jz
        AA+=aw[ia]*aa;BB+=aw[ia]*bb;AB+=aw[ia]*cc
    return AA,BB,AB

def main():
    # Independent direct circle quadrature of the analytic ratio.
    ring=[]
    for d in [F(13,2),F(7)]:
        t=float(F(1,2)/d)
        integrand=lambda s:2*math.sin(s)**2*(1-2*t*t+t*math.cos(s))/(1+t*t-2*t*math.cos(s))**4/(2*math.pi)
        got,err=quad(integrand,0,2*math.pi,epsabs=1e-13,epsrel=1e-12)
        target=float((1+2*(F(1,2)/d)**2)/(1-(F(1,2)/d)**2)**4)
        assert abs(got-target)<1e-12
        ring.append({'d_um':float(d),'direct_quad':got,'exact_formula':target})
    # Symbolic rank-one projection identity via random matrices and finite differences.
    rng=np.random.default_rng(407)
    for _ in range(100):
        n=rng.normal(size=3);n/=np.linalg.norm(n)
        K=rng.normal(size=(3,3)); K=(K+K.T)/2
        u=np.array([0.,1.,0.]);v=np.array([0.,0.,1.])
        def cc(theta):
            ww=math.cos(theta)*u+math.sin(theta)*v
            return (n@K@ww)*np.outer(n,ww)
        h=1e-6
        diff=(cc(h)-cc(-h))/(2*h)
        target=(n@K@v)*np.outer(n,u)+(n@K@u)*np.outer(n,v)
        assert np.max(np.abs(diff-target))<1e-9
        assert abs(np.sum(target**2)-((n@K@v)**2+(n@K@u)**2))<1e-12
    results=[]
    for d in [6.5,7.0]:
        for resolution,na,nb in [(0,(32,4,12),(3,4,8)),(1,(48,6,16),(4,6,12)),(2,(64,8,24),(5,8,16))]:
            ax,ay,az,ny,nz,nx,aw=ribbon_nodes(*na,m=1)
            bx,by,bz,bw=sphere_nodes(d*1e-6,*nb)
            aa,bb,ab=static_proj(ax,ay,az,nx,ny,nz,aw,bx,by,bz,bw)
            factor=(d*1e-6)**6/(V_a*V_b)
            t=.5/d
            gamma=(1+2*t*t)/(1-t*t)**4
            ratio=4*factor*ab
            obj={'d_um':d,'resolution_level':resolution,'ribbon_nodes':len(ax),'sphere_nodes':len(bx),
                 'full_6D_static_torque_ratio':ratio,'ring_exact':gamma,
                 '4d6_average_Ay2':4*factor*aa,'4d6_average_Az2':4*factor*bb,
                 'ribbon_volume_fraction_error':abs(np.sum(aw)/V_a-1),
                 'sphere_volume_fraction_error':abs(np.sum(bw)/V_b-1)}
            assert abs(ratio-gamma)<.035
            assert ratio>0.0
            results.append(obj)
            print('6D n=0 Born',obj,flush=True)
    # Strictly an independently converged floating-point coefficient, NOT used as sign proof.
    for d in [6.5,7.0]:
        r=[x for x in results if x['d_um']==d]
        assert abs(r[-1]['full_6D_static_torque_ratio']-r[-2]['full_6D_static_torque_ratio'])<1e-5
    output={'scope':'Numerical regression only; rigorous full Maxwell sign proved separately with Fraction.',
            'ring_direct_quadrature':ring,'projection_rank_one_fd_tests':100,'finite_volume_static_Born':results}
    out=Path(__file__).resolve().parent.parent/'results/r4_independent_checks.json'
    out.parent.mkdir(exist_ok=True,parents=True)
    out.write_text(json.dumps(output,indent=2)+'\n')
    print('R4 INDEPENDENT PROJECTION AND SIX-DIMENSIONAL CHECKS PASS')
if __name__=='__main__':main()

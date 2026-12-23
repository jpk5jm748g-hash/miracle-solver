#!/usr/bin/env python3
"""Independent 3D x 3D Born numerical check of R6. Diagnostic only.
Uses physically normalized ribbon/sphere cubature and the vacuum Yukawa dyadic.
Not a substitute for the exact-rational proof in r6_exact_certificate.py.
"""
import sys,json,math,argparse
from pathlib import Path
import numpy as np
from numba import njit
from full_volume_born import ribbon_nodes, sphere_nodes
from casimir_torque_numeric import V_a,V_b,H_BAR,C0,KB,omega_a,gamma_a,omega_b,gamma_b,lorentz

@njit(cache=True)
def eval_projections(A,B,kap):
    ax,ay,az,nx,ny,nz,aw=A;bx,by,bz,bw=B
    YY=np.zeros(len(kap)); ZZ=np.zeros(len(kap));YZ=np.zeros(len(kap))
    for ia in range(len(ax)):
        for ib in range(len(bx)):
            rx=bx[ib]-ax[ia];ry=by[ib]-ay[ia];rz=bz[ib]-az[ia]
            rr=math.sqrt(rx*rx+ry*ry+rz*rz)
            hx=rx/rr;hy=ry/rr;hz=rz/rr
            hn=nx[ia]*hx+ny[ia]*hy+nz[ia]*hz
            scale=aw[ia]*bw[ib]
            for n in range(len(kap)):
                x=kap[n]*rr
                aa=1+x+x*x;bb=3+3*x+x*x
                pre=math.exp(-x)/rr**3
                y=pre*(bb*hn*hy-aa*ny[ia]);z=pre*(bb*hn*hz-aa*nz[ia])
                YY[n]+=scale*y*y;ZZ[n]+=scale*z*z;YZ[n]+=scale*y*z
    return YY,ZZ,YZ

def main():
    pa=argparse.ArgumentParser();pa.add_argument('--out',default='results/r6_independent_6d.json');args=pa.parse_args()
    D=2.;T=300.;modes=10
    kap=(2*math.pi*KB*T/(H_BAR*C0)*1e-6)*np.arange(modes+1)
    xi=kap*C0*1e6
    f=lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)
    grids=[((32,4,12),(3,4,8)),((64,6,16),(4,6,12)),((96,8,24),(5,8,16))]
    out=[]
    for na,nb in grids:
        A0=ribbon_nodes(*na)
        # original ribbon order x,y,z,ny,nz,nx,volume-weight
        A=(A0[0]/1e-6,A0[1]/1e-6,A0[2]/1e-6,A0[5],A0[3],A0[4],A0[6]/V_a)
        B0=sphere_nodes(D*1e-6,*nb)
        B=(B0[0]/1e-6,B0[1]/1e-6,B0[2]/1e-6,B0[3]/V_b)
        yy,zz,yz=eval_projections(A,B,kap)
        tau_by_mode=8*D**6*f*yz;tau_by_mode[0]*=.5
        c2=4*D**6*f*yy;cp2=4*D**6*f*(yy+zz)
        res={'ribbon_grid':na,'sphere_grid':nb,'A_nodes':len(A[0]),'B_nodes':len(B[0]),
             'tau_born_by_mode_normalized':tau_by_mode.tolist(),
             'tau_born_sum_0_10_normalized':float(math.fsum(tau_by_mode.tolist())),
             'mode_C2_normalized':c2.tolist(),'mode_Cprime2_normalized':cp2.tolist(),
             'norm_weight_A':float(math.fsum(A[-1])),'norm_weight_B':float(math.fsum(B[-1]))}
        print('independent',res['A_nodes'],res['B_nodes'],'Born/τref',res['tau_born_sum_0_10_normalized'],flush=True)
        out.append(res)
    path=Path(args.out);path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps({'scope':'Diagnostic Born coefficient only; full Maxwell proof is exact-rational interval certificate.','T_K':T,'d_um':D,'modes':modes,'resolutions':out},indent=2)+'\n')
    assert abs(out[-1]['tau_born_sum_0_10_normalized']-out[-2]['tau_born_sum_0_10_normalized'])<1e-8
    print('INDEPENDENT 6D BORN DIAGNOSTIC: PASS',flush=True)
if __name__=='__main__':main()

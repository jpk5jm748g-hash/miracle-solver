#!/usr/bin/env python3
"""Actual six-dimensional volume Born interaction: finite Mobius solid torus and anisotropic sphere.
Calculated numerically with independent quadrature refinements. This is NOT yet interval-certified.
"""
import sys,math,json,csv,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from casimir_torque_numeric import *
from numba import njit

def sphere_nodes(d_m,Nr=4,Nz=6,Np=10):
    ru,wru=leggauss(Nr);ru=(ru+1)/2;wru=wru/2
    zz,wzz=leggauss(Nz)
    pp=(np.arange(Np)+.5)*2*math.pi/Np
    xs=[];ys=[];zs=[];ws=[]
    for i,r in enumerate(ru):
        for j,z in enumerate(zz):
            s=math.sqrt(1-z*z)
            for p in pp:
                xs.append(d_m+r_probe*r*s*math.cos(p))
                ys.append(r_probe*r*s*math.sin(p))
                zs.append(r_probe*r*z)
                ws.append(r_probe**3*r*r*wru[i]*wzz[j]*2*math.pi/Np)
    return tuple(np.array(x,dtype=np.float64) for x in (xs,ys,zs,ws))

@njit(cache=True)
def volume_sum(ax,ay,az,nx,ny,nz,aw,bx,by,bz,bw,kap,F):
    alltot=0.
    for ia in range(len(ax)):
        ai=0.
        for ib in range(len(bx)):
            dx=bx[ib]-ax[ia];dy=by[ib]-ay[ia];dz=bz[ib]-az[ia]
            rr=math.sqrt(dx*dx+dy*dy+dz*dz)
            hx=dx/rr;hy=dy/rr;hz=dz/rr
            ndoth=nx[ia]*hx+ny[ia]*hy+nz[ia]*hz
            termsum=0.
            for n in range(len(kap)):
                xx=kap[n]*rr
                aaa=1+xx+xx*xx;bbb=3+3*xx+xx*xx
                ef=math.exp(-xx)/(rr*rr*rr)
                Ay=ef*(bbb*ndoth*hy-aaa*ny[ia])
                Az=ef*(bbb*ndoth*hz-aaa*nz[ia])
                termsum+=F[n]*Ay*Az
            ai+=bw[ib]*termsum
        alltot+=aw[ia]*ai
    return alltot

def full_volume_torque(d_um,na=(32,4,12),nb=(3,4,8),N=20,m=1):
    ax,ay,az,ny,nz,nx,aw=ribbon_nodes(*na,m=m)
    bx,by,bz,bw=sphere_nodes(d_um*1e-6,*nb)
    T=300.
    kap=np.arange(N+1,dtype=float)*2*math.pi*KB*T/(H_BAR*C0)
    xi=kap*C0
    F=lorentz(xi,omega_a,gamma_a)*lorentz(xi,omega_b,gamma_b)
    F[0]*=.5
    t=volume_sum(ax,ay,az,nx,ny,nz,aw,bx,by,bz,bw,kap,F)
    tau=2*KB*T*chi_a/(4*math.pi)*chi_b/(4*math.pi)*t
    return tau, len(ax),len(bx),abs(float(sum(aw))-V_a)/V_a,abs(float(sum(bw))-V_b)/V_b

if __name__=='__main__':
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path('results');out.mkdir(exist_ok=True,parents=True)
    rows=[]
    for d in (2.,4.,6.):
        for i,(na,nb) in enumerate([((32,4,12),(3,4,8)),((48,6,16),(4,6,12)),((64,8,24),(5,8,16))]):
            st=time.perf_counter()
            val,NN_A,NN_B,errva,errvb=full_volume_torque(d,na=na,nb=nb,N=24)
            row={'d_um':d,'T_K':300.,'levels':i,'A_N':NN_A,'B_N':NN_B,'N_modes':24,'torque_Nm':val,
                 'A_volume_rel_error':errva,'B_volume_rel_error':errvb,'seconds':time.perf_counter()-st}
            rows.append(row);print('FULL_6D',row,flush=True)
    (out/'full_volume_born.json').write_text(json.dumps(rows,indent=2)+'\n')
    with (out/'full_volume_born.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

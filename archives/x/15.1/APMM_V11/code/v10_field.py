"""Finite-difference design exploration. mm grid, volt per unit drive; no interval certification."""
import json, pathlib, numpy as np
from numba import njit
P=pathlib.Path(__file__).resolve().parents[1]
@njit(cache=False)
def relax(u, fixed, omega=1.86, tol=1e-10, maxiter=30000):
    nx,ny,nz=u.shape
    for it in range(maxiter):
        dmax=0.
        for c in range(2):
            for i in range(nx-1):
                im=abs(i-1)
                for j in range(ny-1):
                    jm=abs(j-1)
                    for k in range((c-i-j)%2,nz-1,2):
                        if fixed[i,j,k]:continue
                        km=abs(k-1)
                        m=(u[i+1,j,k]+u[im,j,k]+u[i,j+1,k]+u[i,jm,k]+u[i,j,k+1]+u[i,j,km])/6.
                        d=omega*(m-u[i,j,k]);u[i,j,k]+=d
                        dmax=max(dmax,abs(d))
        if dmax<tol:return it+1,dmax
    return maxiter,dmax

def solve(h):
    x=np.linspace(0,6,round(6/h)+1); z=np.linspace(0,10,round(10/h)+1)
    X,Y,Z=np.meshgrid(x,x,z,indexing='ij'); rr=np.hypot(X,Y)
    active=((Z<=1.875)|((Z>=2.125)&(Z<=3.75)))
    rodx=((X-1.61)**2+Y**2<=.86**2)&active
    rody=((Y-1.61)**2+X**2<=.86**2)&active
    ring=(rr>=2.5)&(rr<=4.5)&(abs(Z-4.5)<=.25+1e-12)
    fixed=rodx|rody|ring; fixed[-1,:,:]=True;fixed[:,-1,:]=True;fixed[:,:,-1]=True
    rf=np.zeros_like(X);rf[rodx]=.5;rf[rody]=-.5
    dc=np.zeros_like(X);dc[ring|((rodx|rody)&(Z>=2.125))]=1.
    ir,er=relax(rf,fixed);id,ed=relax(dc,fixed)
    cr=2*(rf[1,0,0]-rf[0,0,0])/h**2
    cz=2*(dc[0,0,1]-dc[0,0,0])/h**2
    cx=2*(dc[1,0,0]-dc[0,0,0])/h**2
    res=dict(h_mm=h,shape=list(rf.shape),rf_iters=ir,dc_iters=id,rf_update=er,dc_update=ed,rf_curvature_per_mm2=cr,dc_axial_curvature_per_mm2=cz,dc_radial_curvature_per_mm2=cx,dc_origin=float(dc[0,0,0]))
    print(json.dumps(res),flush=True)
    return x,z,rf,dc,res
if __name__=='__main__':
    rows=[]
    for h in (.25,.2,.125,.1):
        x,z,rf,dc,r=solve(h);rows.append(r)
    np.savez_compressed(P/'data/v10_field.npz',x_mm=x,z_mm=z,rf=rf,dc=dc)
    (P/'data/v10_field.json').write_text(json.dumps(rows,indent=2)+'\n')

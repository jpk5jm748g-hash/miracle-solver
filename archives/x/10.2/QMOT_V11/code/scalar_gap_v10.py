"""Internal scalar transverse Helmholtz screening, not vector Maxwell/FEM.
Symmetric cores on a silica background, Dirichlet walls. Frequencies inferred
from the supermode effective index difference using a specified group index.
"""
from pathlib import Path
import numpy as np, json
from scipy.sparse import diags,kron,eye
from scipy.sparse.linalg import eigsh
ROOT=Path(__file__).resolve().parents[1]
L=1.55; k=2*np.pi/L; ne=2.1376; nc=1.44; ng=2.3; c=299792458

def modes(gap,dx=.05,pad=1.5):
    # align both core interfaces to grid; gap rounded to a grid multiple;
    # fractional-cell dielectric averaging avoids a staircase parameter sweep.
    xmax=gap/2+1+pad; zmax=.3+pad
    nx=int(np.ceil(2*xmax/dx))-1; nz=int(np.ceil(2*zmax/dx))-1
    x=(np.arange(nx)-(nx-1)/2)*dx; z=(np.arange(nz)-(nz-1)/2)*dx
    def frac(grid,a,b):return np.maximum(0,np.minimum(grid+dx/2,b)-np.maximum(grid-dx/2,a))/dx
    fx=frac(x,gap/2,gap/2+1)+frac(x,-gap/2-1,-gap/2); fz=frac(z,-.3,.3)
    n2=nc**2+(ne**2-nc**2)*np.outer(fz,fx)
    X=diags([np.ones(nx-1),-2*np.ones(nx),np.ones(nx-1)],[-1,0,1],format='csc')/dx**2
    Z=diags([np.ones(nz-1),-2*np.ones(nz),np.ones(nz-1)],[-1,0,1],format='csc')/dx**2
    A=kron(eye(nz),X)+kron(Z,eye(nx))+diags((k*k*n2).ravel())
    ev,vec=eigsh(A.tocsc(),k=2,sigma=k*k*ne*ne,which='LM',tol=1e-10)
    idx=np.argsort(ev)[::-1]; ev=ev[idx];vec=vec[:,idx]; n=np.sqrt(ev)/k
    res=[np.linalg.norm(A@vec[:,i]-ev[i]*vec[:,i])/abs(ev[i]) for i in range(2)]
    split=(c/(L*1e-6))*abs(n[0]-n[1])/ng
    return {'gap_um':gap,'dx_um':dx,'pad_um':pad,'n_even':float(n[0]),'n_odd':float(n[1]),'split_GHz':float(split/1e9),'residual':max(res),'nx':nx,'nz':nz}
if __name__=='__main__':
    rows=[]
    for gap in [.4,1.,1.5,2.,2.5,3.,3.5,4.]:
        r=modes(gap);rows.append(r);print(r,flush=True)
    # selected gap using linear interpolation in log splitting, then convergence study
    target=5.; gs=np.array([r['gap_um'] for r in rows]); ss=np.log([r['split_GHz'] for r in rows]); g=float(np.interp(np.log(target),ss[::-1],gs[::-1]));
    g=round(g/.01)*.01
    ref=[]
    for dx,pad in [(.06,1.5),(.04,1.5),(.03,1.8),(.03,2.2)]:
        r=modes(g,dx,pad);ref.append(r);print('REF',r,flush=True)
    from scipy.integrate import quad
    alpha=-np.polyfit([r['gap_um'] for r in rows[:4]],np.log([r['split_GHz'] for r in rows[:4]]),1)[0]
    slope,intercept=np.polyfit([r['gap_um'] for r in rows[:4]],np.log([r['split_GHz'] for r in rows[:4]]),1)
    fac=quad(lambda t:np.exp(-alpha*21*(1-np.cos(t))),-np.pi/2,np.pi/2,epsabs=1e-13)[0]/(2*np.pi)
    ring_gap=(intercept+np.log(fac)-np.log(5))/alpha
    curved={'alpha_per_um':float(alpha),'factor':float(fac),'target_gap_um':float(ring_gap),'model':'local coupling proportional to exp(-alpha gap), integrated over facing arc, no vector phase mismatch or bus'}
    (ROOT/'data/scalar_gap_v10.json').write_text(json.dumps({'scan':rows,'selected_gap_um':g,'convergence':ref,'scope':'scalar transverse screening; not curved-vector or directional coupling extraction','curved_local_coupler':curved},indent=2))

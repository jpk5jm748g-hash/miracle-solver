#!/usr/bin/env python3
"""Independent finite-element check of R7 exact 3D prismatic two-guide coupler.

Uses full 3 Cartesian vector components and 3D P1 tetrahedral Hooke stiffness,
not scalar 1D-element matrices. Each of the two straight equal prisms has
lambda=0, mu=E/2.  Only axial DOFs are connected by distributed positive
spring energy K/2 int (u1_x-u2_x)^2 dx. This is a finite-thickness spring
connector but NOT a physically built embedded curved toroidal junction.

Axial impedance radiation is imposed on ends, while transverse components are
constrained to zero at the ends (the analytic axial solution obeys this).
Discrete Robin operators are approximate for nonuniform transverse modes; FEM
transmission numbers are numerical tests, not interval enclosures of a curved
three-dimensional continuum geometry.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.sparse import bmat, coo_matrix, csr_matrix
from scipy.sparse.linalg import spsolve
from r4_continuum_ports import matrices, _boundary_quadratic
from r7_connector import amplitudes, exact_profile
ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results';FIGS=ROOT/'figures'

def spring_matrix(one_rod_M,rho,K):
    """Inter-rod stiffness K [Mx,-Mx;-Mx,Mx], Mx=∫phi_i phi_j dx."""
    n=one_rod_M.shape[0]
    rx=np.arange(0,n,3)
    mm=(one_rod_M[rx][:,rx]/rho).tocoo()
    def lift(rows,cols):
        return coo_matrix((K*mm.data,(3*mm.row+rows*n,3*mm.col+cols*n)),shape=(2*n,2*n)).tocsr()
    return lift(0,0)+lift(1,1)-lift(0,1)-lift(1,0)

def face_average(u,coords,triangles,side):
    acc=0j; total=0.
    for tri in triangles[side]:
        p=coords[tri];area=abs(np.linalg.det(p[1:,1:]-p[0,1:]))/2
        acc+=area*np.mean([u[3*i] for i in tri]);total+=area
    return acc/total

def run_one(nx=8,nc=2,L=1.,W=.25,E=1.,rho=1.):
    k=2*math.pi/L;omega=k*math.sqrt(E/rho); Kc=3*math.pi**2*E/(2*L**2)
    KS,D,M,Bp,f_left,cons,coords,tri,info=matrices(nx=nx,nc=nc,L=L,W=W,E0=E,rho=rho,loss=0.)
    n=KS.shape[0]
    cross=spring_matrix(M,rho,Kc)
    A=bmat([[KS-omega**2*M-1j*E*k*Bp, None],
            [None,KS-omega**2*M-1j*E*k*Bp]],format='csr')+cross
    rhs=np.zeros(2*n,complex);rhs[:n]=-2j*E*k*f_left
    constrain=np.r_[cons,cons+n]
    free=np.ones(2*n,bool);free[constrain]=False
    uu=np.zeros(2*n,complex)
    uu[free]=spsolve(A[free][:,free],rhs[free])
    residual=float(np.linalg.norm((A@uu-rhs)[free])/max(1.,np.linalg.norm(rhs[free])))
    left=[face_average(uu[q*n:(q+1)*n],coords,tri,'left') for q in range(2)]
    right=[face_average(uu[q*n:(q+1)*n],coords,tri,'right') for q in range(2)]
    t=[cmath_exp_neg(2*math.pi)*a for a in right] # exp(-ikL)=1 at design, retained for audit
    r=[left[0]-1,left[1]]
    R=abs(r[0])**2+abs(r[1])**2;T=abs(t[0])**2+abs(t[1])**2
    # Discrete surface energy identity (for distributed real and symmetric Robin).
    R_disc=sum(_boundary_quadratic(uu[q*n:(q+1)*n],coords,tri,'left',shift=1. if q==0 else 0.) for q in range(2))/(W*W)
    T_disc=sum(_boundary_quadratic(uu[q*n:(q+1)*n],coords,tri,'right') for q in range(2))/(W*W)
    exact=np.array([exact_profile(float(x),E,rho,L) for x in coords[:,0]])
    max_ax=float(max(np.max(np.abs(uu[0:n:3]-exact[:,0])),np.max(np.abs(uu[n:2*n:3]-exact[:,1]))))
    transverse=float(np.max(np.abs(np.r_[uu[1:n:3],uu[2:n:3],uu[n+1:2*n:3],uu[n+2:2*n:3]])))
    row={'nx':nx,'nc':nc,'total_dof':2*n,'tetrahedra':2*info['n_tetra'],
      'swap_efficiency_modal':abs(t[1])**2,'same_efficiency_modal':abs(t[0])**2,
      'reflection_modal':R,'total_modal_flux':T+R,
      'surface_flux_defect':abs(1-T_disc-R_disc),
      'relative_linear_residual':residual,
      'max_nodal_axial_error':max_ax,'max_transverse_amplitude':transverse}
    assert residual<1e-9, row
    assert row['surface_flux_defect']<5e-9,row
    return row

def cmath_exp_neg(theta):return complex(math.cos(theta),-math.sin(theta))

def build_results():
    rows=[]
    for nx,nc in [(4,2),(8,2),(12,2),(16,2),(24,2)]:
        rows.append(run_one(nx,nc))
    out={'model':'2 x full-vector 3D straight prisms, distributed cross springs',
         'exact_continuum_swap':1.0,'finite_elements':rows,
         'scope':'Numerical verification only; artificial Robin for nonuniform end modes; not curved-torus FEM certification.'}
    (RESULTS/'r7_3d_fem.json').write_text(json.dumps(out,indent=2))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(6.8,3.7))
    ax.semilogy([r['total_dof'] for r in rows],[1-r['swap_efficiency_modal'] for r in rows],
                marker='o',label=r'$1-\eta_{\mathrm{swap},h}$')
    ax.semilogy([r['total_dof'] for r in rows],[r['max_nodal_axial_error'] for r in rows],
                marker='s',label='Maximum axial nodal error')
    ax.set(xlabel='Total full-vector 3D finite-element degrees of freedom',ylabel='Error / deficit (dimensionless)')
    ax.grid(alpha=.23);ax.legend(fontsize=9)
    fig.tight_layout();fig.savefig(FIGS/'fig14_r7_fem_convergence.pdf');plt.close(fig)
    return out

if __name__=='__main__':print(json.dumps(build_results(),indent=2))

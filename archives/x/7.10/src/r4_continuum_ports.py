#!/usr/bin/env python3
"""R4: 3D vector Kelvin--Voigt elasticity, exact axial-port continuum
benchmark, and energy-passive P1 tetrahedral Galerkin discretization.

Physics: stress=(C-i omega D) epsilon(U), time convention exp(-i omega t).
Geometry: (0,L)x(0,W)^2, traction-free lateral sides, constrained transverse
components at the two end faces, and incident/outgoing axial impedance ports.
Ideal 1D-looking solution is an EXACT solution of this 3D continuum system
when first Lame parameter lambda=0; it is not a toroidal-curvature theorem.
"""
import json, math, os
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'; FIGS=ROOT/'figures'
RESULTS.mkdir(exist_ok=True);FIGS.mkdir(exist_ok=True)

def exact_3d_axial(omega=1., loss=0.05, L=2., E0=1., rho=1., a=1.):
    """Isotropic lambda=0, mu=E0/2, shear viscosity=loss/2 [Pa s].
    loss is viscous axial coefficient [Pa s], so E*=E0-i omega loss.
    Exact solution of the constrained, laterally traction-free 3D continuum.
    """
    z0=omega*np.sqrt(rho*E0)
    Ec=E0-1j*omega*loss
    kc=omega*np.sqrt(rho/Ec)
    zc=Ec*kc
    s=np.sin(kc*L);c=np.cos(kc*L)
    denom=2j*z0*zc*c+(zc*zc+z0*z0)*s
    r=-(zc*zc-z0*z0)*s/denom
    t=2j*z0*zc/denom
    # incoming amplitude a, left boundary U=a(1+r), traction sigma=i z0 a(1-r)
    U0=a*(1+r); sigma0=1j*z0*a*(1-r)
    def U(x):
        return np.cos(kc*x)*U0+np.sin(kc*x)*sigma0/zc
    def Uprime(x):
        return -kc*np.sin(kc*x)*U0+kc*np.cos(kc*x)*sigma0/zc
    # exact full-vector continuum solution (U(x),0,0)
    R=float(abs(r)**2);T=float(abs(t)**2);A=float(1-R-T)
    # absorption integral by adaptive 1d Gauss quadrature: D=loss*(epsilon_xx)^2
    from scipy.integrate import quad
    strain_integral=quad(lambda x: abs(Uprime(x))**2, 0,L,epsabs=1e-12,epsrel=1e-12)[0]
    dissipated=(omega**2/2)*loss*strain_integral
    incident=omega*z0/2*abs(a)**2
    absorption_integral=dissipated/incident
    assert abs(U(L)-a*t)<2e-12
    assert abs((Ec*Uprime(L))-1j*z0*a*t)<2e-12
    assert abs(A-absorption_integral)<3e-11, (A,absorption_integral)
    return {'omega':omega,'loss':loss,'L':L,'E0':E0,'rho':rho,'r':[r.real,r.imag], 't':[t.real,t.imag],
            'R':R,'T':T,'A':A,'absorption_integral':absorption_integral,
            'energy_balance_residual':abs(1-R-T-absorption_integral),
            'kc':[kc.real,kc.imag], 'Zc':[zc.real,zc.imag]}

def structured_mesh(nx=8, nc=2, L=2., W=1.):
    coords=[]
    for i in range(nx+1):
        for j in range(nc+1):
            for k in range(nc+1):coords.append([L*i/nx,W*j/nc,W*k/nc])
    coords=np.asarray(coords)
    def idx(i,j,k):return (i*(nc+1)+j)*(nc+1)+k
    from itertools import permutations
    tets=[]
    for i in range(nx):
        for j in range(nc):
            for k in range(nc):
                base=np.array([i,j,k],dtype=int)
                for p in permutations(range(3)):
                    v=[base.copy()]
                    v.append(v[-1].copy());v[-1][p[0]]+=1
                    v.append(v[-1].copy());v[-1][p[1]]+=1
                    v.append(v[-1].copy());v[-1][p[2]]+=1
                    tets.append([idx(*a) for a in v])
    # on x=const face, surface triangulation matching Freudenthal volume simplex.
    triangles={'left':[],'right':[]}
    for side,ii in [('left',0),('right',nx)]:
        for j in range(nc):
            for k in range(nc):
                a=idx(ii,j,k);b=idx(ii,j+1,k);c=idx(ii,j,k+1);d=idx(ii,j+1,k+1)
                triangles[side].extend([[a,b,d],[a,d,c]])
    return coords,np.asarray(tets,dtype=int),triangles

def matrices(nx=8,nc=2,L=2.,W=1., E0=1.,rho=1.,loss=0.05, dark=False):
    coords,tets,triangles=structured_mesh(nx,nc,L,W)
    ndof=coords.shape[0]*3
    cr=np.diag([E0,E0,E0,E0/2,E0/2,E0/2])
    dr=np.diag([loss,loss,loss,loss/2,loss/2,loss/2]);
    if dark: dr[0,0]=0.
    rr=[];cc=[];kk=[];dd=[];mm=[]
    for tet in tets:
        X=coords[tet]; A=np.column_stack((np.ones(4),X))
        v=abs(np.linalg.det(A))/6
        if v<=0:raise ValueError('Degenerate tetrahedron')
        g=np.linalg.inv(A)[1:,:]
        B=np.zeros((6,12))
        for j in range(4):
            gx,gy,gz=g[:,j]
            B[0,3*j]=gx;B[1,3*j+1]=gy;B[2,3*j+2]=gz
            B[3,3*j]=gy;B[3,3*j+1]=gx
            B[4,3*j+1]=gz;B[4,3*j+2]=gy
            B[5,3*j]=gz;B[5,3*j+2]=gx
        Ke=v*(B.T@cr@B); De=v*(B.T@dr@B)
        Me=np.kron((np.eye(4)+np.ones((4,4)))*(rho*v/20),np.eye(3))
        gids=np.concatenate([np.arange(3*i,3*i+3) for i in tet]); r,c=np.meshgrid(gids,gids,indexing='ij')
        rr.extend(r.flat);cc.extend(c.flat);kk.extend(Ke.flat);dd.extend(De.flat);mm.extend(Me.flat)
    def mk(a):return coo_matrix((a,(rr,cc)),shape=(ndof,ndof)).tocsr()
    K,D,M=mk(kk),mk(dd),mk(mm)
    R=[];C=[];V=[];f_left=np.zeros(ndof,dtype=complex)
    area_total=0
    for side in ('left','right'):
        for tri in triangles[side]:
            p=coords[tri]; area=abs(np.linalg.det((p[1:,1:]-p[0,1:])))/2.
            if side=='left':area_total+=area
            s=area/12*(np.eye(3)+np.ones((3,3)))
            ids=[3*i for i in tri]
            for ia in range(3):
                for ib in range(3):R.append(ids[ia]);C.append(ids[ib]);V.append(s[ia,ib])
            if side=='left':
                for id0 in ids:f_left[id0]+=area/3
    Bp=coo_matrix((V,(R,C)),shape=(ndof,ndof)).tocsr()
    constraints=np.array([3*i+j for i,c in enumerate(coords) for j in (1,2) if abs(c[0])<1e-10 or abs(c[0]-L)<1e-10],dtype=int)
    left=coo_matrix(([],([],[])),shape=(ndof,ndof))
    return K,D,M,Bp,f_left,constraints,coords,triangles,{'ndof':ndof,'n_tetra':len(tets),'n_port_tris':len(triangles['left'])+len(triangles['right']),'volume':L*W*W,'cross_area':area_total}

def _boundary_quadratic(vals,coords,triangles,side,shift=0.):
    # exact P1 surface norm with consistent triangle mass
    result=0j
    for tri in triangles[side]:
        p=coords[tri]; area=abs(np.linalg.det(p[1:,1:]-p[0,1:]))/2
        x=np.asarray([vals[3*i]-shift for i in tri])
        sm=area/12*(np.eye(3)+np.ones((3,3)))
        result+=x.conj()@sm@x
    return float(result.real)

def fem_run(nx=8,nc=2,loss=0.05,dark=False,L=2., W=1.,omega=1.,E0=1.,rho=1.):
    K,D,M,Bp,f_left,const,coords,tri,info=matrices(nx,nc,L,W,E0,rho,loss,dark)
    Z0=omega*np.sqrt(rho*E0)
    mat=K-1j*omega*D-omega**2*M-1j*Z0*Bp
    rhs=-2j*Z0*f_left
    free=np.ones(len(rhs),bool);free[const]=False
    u=np.zeros(len(rhs),dtype=complex)
    u[free]=spsolve(mat[free][:,free],rhs[free])
    res=np.linalg.norm((mat@u-rhs)[free])/max(1.,np.linalg.norm(rhs[free]))
    R=_boundary_quadratic(u,coords,tri,'left',shift=1.)/(W*W)
    T=_boundary_quadratic(u,coords,tri,'right',shift=0.)/(W*W)
    absorption=omega*(np.vdot(u,D@u)).real/(Z0*W*W)
    flux_error=abs(1-R-T-absorption)
    exact=exact_3d_axial(omega,0 if dark else loss,L,E0,rho)
    # Compare 3D displacement with exact 3D field in nodal values.
    Ec=E0-1j*omega*(0 if dark else loss)
    kc=omega*np.sqrt(rho/Ec); Zc=Ec*kc
    r=complex(*exact['r'])
    U0=1+r; sigma0=1j*Z0*(1-r)
    U_nodes=np.cos(kc*coords[:,0])*U0+np.sin(kc*coords[:,0])*sigma0/Zc
    diff=u[0::3]-U_nodes
    transverse_norm=float(np.linalg.norm(u.reshape(-1,3)[:,1:]))
    maximum_nodal_error=float(np.max(abs(diff)))
    assert flux_error<2e-10,(nx,nc,flux_error)
    assert res<2e-10,(nx,nc,res)
    return {**info,'nx':nx,'nc':nc,'loss':loss,'dark':dark,'R':R,'T':T,'A':absorption,
            'balance_residual':flux_error,'relative_linear_residual':res,'max_nodal_error':maximum_nodal_error,
            'transverse_solution_norm':transverse_norm,'T_exact':exact['T'], 'R_exact':exact['R'],
            'T_error':abs(T-exact['T'])}

def build_results(do_fig=True):
    cases=[exact_3d_axial(loss=l) for l in (0.,0.001,0.005,0.01,0.02,0.05,0.1)]
    # True all-strain damping / anisotropic transverse-only damping (lossless axial dark mode).
    rows=[]
    for nx,nc in [(4,2),(8,2),(12,3),(16,3)]:
        rows.append(fem_run(nx,nc,0.05,False))
    dark_rows=[]
    for nx,nc in [(4,2),(8,2),(12,3)]:
        dark_rows.append(fem_run(nx,nc,0.05,True))
    out={'config':{'geometry':'3D Euclidean rectangular prism, NOT embedded torus','length_m':2.,'width_m':1.,'lambda_Pa':0.,'mu_Pa':0.5,'rho_kg_m3':1.,'omega_rad_s':1.,'viscous_axial_Pa_s':0.05},
         'exact':cases,'lossy_fem':rows,'dark_fem':dark_rows}
    (RESULTS/'r4_3d_continuum_ports.json').write_text(json.dumps(out,indent=2))
    if do_fig:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        frequencies=np.linspace(0.35,2.6,180)
        fig,ax=plt.subplots(figsize=(7.1,3.9))
        for d in [0.,0.001,0.01,0.05]:
            ys=[exact_3d_axial(omega=float(w),loss=d)['T'] for w in frequencies]
            ax.plot(frequencies,ys,label=f'axial viscous coefficient d={d:g}')
        ax.set_xlabel('Angular frequency [rad/s]')
        ax.set_ylabel('Exact continuum axial transmission T')
        ax.set_ylim(0.77,1.015)
        ax.grid(alpha=.25)
        ax.legend(loc='lower left',fontsize=8)
        fig.tight_layout()
        fig.savefig(FIGS/'fig9_r4_continuum_transmission.pdf')
        plt.close(fig)
        fig,ax=plt.subplots(figsize=(6.9,3.6))
        ax.plot([a['ndof'] for a in rows],[a['T_error'] for a in rows],marker='o',label='full-strain damped 3D P1 FEM')
        ax.plot([a['ndof'] for a in dark_rows],[a['T_error'] for a in dark_rows],marker='s',label='dark-channel damping 3D P1 FEM')
        ax.set_yscale('log');ax.set_xlabel('Total 3D displacement degrees of freedom');ax.set_ylabel('Absolute T error vs exact continuum');
        ax.grid(alpha=.25);ax.legend(fontsize=8)
        fig.tight_layout();fig.savefig(FIGS/'fig10_r4_3d_fem_convergence.pdf');plt.close(fig)
    return out

if __name__=='__main__':
    out=build_results()
    print(json.dumps({'exact_loss_005':out['exact'][-2],'lossy_fem':out['lossy_fem'],'dark_fem':out['dark_fem']},indent=2))

#!/usr/bin/env python3
"""R6 illustrative 3-D vector tetrahedral FEM with radial core foundation.

Piecewise-linear INSCRIBED polyhedral torus. Element-centroid foundation
quadrature; thus NOT a verified smooth curved-domain eigenvalue enclosure.
The provable continuum bounds are in r6_shell_certificate.py, independent of FEM.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from r5_curved_solid_torus import element_matrices
from r6_shell_certificate import compute
ROOT=Path(__file__).resolve().parent.parent

def layered_disk_mesh(na, rings):
    pts=[(0.,0.)]
    tri=[]
    for rad in rings:
        pts.extend((rad*math.cos(2*math.pi*j/na),rad*math.sin(2*math.pi*j/na)) for j in range(na))
    for j in range(na):
        tri.append((0,1+j,1+(j+1)%na))
    for k in range(len(rings)-1):
        i0=1+k*na; o0=i0+na
        for j in range(na):
            jp=(j+1)%na
            tri.extend(((i0+j,o0+j,o0+jp),(i0+j,o0+jp,i0+jp)))
    return np.array(pts),tri,len(pts)-na

def calculate(nphi=8, na=8,
              rings=(.25,.5,.625,.75,.875,1.), R=2., a=.5,
              lam=1.e9,mu=1.e9,rho=1000.,V0=1.e14,b=.25,ell=.15):
    yz,tri,ninside=layered_disk_mesh(na,rings)
    ndisk=len(yz)
    nvar=nphi*ninside*3
    coords=np.empty(((nphi+1)*ndisk,3))
    for i in range(nphi+1):
        phi=2*math.pi*i/nphi; cp,sp=math.cos(phi),math.sin(phi)
        for j,(u,v) in enumerate(yz):
            r=R+a*u
            coords[i*ndisk+j,:]=[r*cp,r*sp,a*v]
    rr=[];cc=[];Kdata=[];Mdata=[];Mdeepdata=[]
    ntet=0; n_core=0; vol=0.
    for i in range(nphi):
        for tri0 in tri:
            aa,bb,cc0=sorted(tri0)
            # Three tets triangulating each triangular prism (as in R5)
            tets=((aa,bb,cc0,cc0+ndisk),(aa,bb,bb+ndisk,cc0+ndisk),
                  (aa,aa+ndisk,bb+ndisk,cc0+ndisk))
            for t in tets:
                gi=[i*ndisk+j for j in t]
                x=coords[gi]
                Ke,Me,v=element_matrices(x,lam,mu,rho)
                center=x.mean(axis=0)
                s=math.hypot(math.hypot(center[0],center[1])-R,center[2])
                foundation=V0 if s<=b else 0.
                Ke+=foundation/rho*Me
                if foundation: n_core+=1
                mc=Me if s<=b-ell else None
                ntet+=1; vol+=v
                idv=[];sign=[]
                for gi0 in gi:
                    k,d=divmod(gi0,ndisk)
                    if d>=ninside:
                        idv.extend([-1]*3); sign.extend([0]*3)
                    else:
                        j=3*((k%nphi)*ninside+d)
                        idv.extend((j,j+1,j+2))
                        sign.extend(((-1 if k==nphi else 1),)*3)
                for p in range(12):
                    x1=idv[p]
                    if x1<0: continue
                    sp=sign[p]
                    for q in range(12):
                        x2=idv[q]
                        if x2<0:continue
                        coef=sp*sign[q]
                        rr.append(x1); cc.append(x2)
                        Kdata.append(coef*Ke[p,q])
                        Mdata.append(coef*Me[p,q])
                        Mdeepdata.append(coef*mc[p,q] if mc is not None else 0.)
    K=coo_matrix((Kdata,(rr,cc)),shape=(nvar,nvar)).tocsr()
    M=coo_matrix((Mdata,(rr,cc)),shape=(nvar,nvar)).tocsr()
    Md=coo_matrix((Mdeepdata,(rr,cc)),shape=(nvar,nvar)).tocsr()
    lamvals,vecs=eigsh(K,k=2,M=M,sigma=0.,which='LM',tol=2.e-9,maxiter=1200)
    loc=int(np.argmin(lamvals)); w=float(lamvals[loc]); u=vecs[:,loc]
    residual=np.linalg.norm(K@u-w*M@u)/np.linalg.norm(K@u)
    frac=float(np.dot(u,Md@u)/np.dot(u,M@u))
    assert w>0 and frac>=-1e-15 and frac<=1 and residual<2.e-7,(w,residual,frac)
    nd=(nvar//3)//nphi
    us=u.reshape((nphi,nd,3))
    by_rad=[]
    for k,ring in enumerate((0.,)+tuple(rings[:-1])):
        indices=[0] if k==0 else list(range(1+(k-1)*na,1+k*na))
        by_rad.append((a*ring,float(np.mean(np.sum(us[:,indices,:]**2,axis=2)))))
    scale=max(y for _,y in by_rad)
    by_rad=[(x,y/scale) for x,y in by_rad]
    return {'nphi':nphi,'npsi':na,'ring_positions':list(rings),'dof':nvar,'tetrahedra':ntet,
            'core_elements':n_core,'mesh_volume_m3':vol,'lowest_two_s_minus2':sorted(lamvals.tolist()),
            'eig_residual_rel':float(residual),'core_depth_ge_0p15_mass_fraction_midpoint_quadrature':frac,
            'radial_l2_nodal_shape':[{'s_m':x,'relative_nodal_amplitude_sq':y} for x,y in by_rad],
            'scope':'INSCRIBED polyhedral 3D P1 FEM with centroid step-foundation quadrature; NOT a certified continuum result'}

def run():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    res={'certificate':compute(),'simulations':[]}
    for nphi,na,rings in ((8,8,(.25,.5,.625,.75,.875,1.)),
                          (10,10,(.20,.35,.5,.625,.75,.875,1.))):
        r=calculate(nphi,na,rings)
        res['simulations'].append(r)
        print(nphi,na,'dof',r['dof'],'eig',r['lowest_two_s_minus2'][0],
              'deep mass',r['core_depth_ge_0p15_mass_fraction_midpoint_quadrature'],
              'relative residual',r['eig_residual_rel'],flush=True)
    path=ROOT/'results'/'r6_curved_shell_fem.json'
    path.write_text(json.dumps(res,indent=2)+'\n')
    fig,axs=plt.subplots(1,2,figsize=(10.6,3.7))
    for r in res['simulations']:
        a=r['radial_l2_nodal_shape'];x=[v['s_m'] for v in a];y=[v['relative_nodal_amplitude_sq'] for v in a]
        axs[0].semilogy(x,[max(1e-15,v) for v in y],'-o',label=f"{r['dof']} free DOF")
    axs[0].axvline(.25,linestyle='--',linewidth=1)
    axs[0].set_xlabel('Meridional minor radius s (m)')
    axs[0].set_ylabel('Relative nodal |u|² (illustrative)')
    axs[0].set_title('3D P1 FEM localized odd mode')
    axs[0].legend(fontsize=8)
    axs[0].grid(alpha=.2)
    from math import exp
    ell_list=np.linspace(.02,.22,200)
    pref=float(__import__('fractions').Fraction(res['certificate']['gaussian_prefactor_exact']))
    axs[1].semilogy(ell_list,[pref*exp(-180*(ell-.02)) for ell in ell_list],label='Exact continuum upper-bound formula')
    axs[1].axvline(.15,linestyle='--',linewidth=1)
    axs[1].axhline(3.e-11,linestyle=':',linewidth=1,label='Certified 3e-11 threshold')
    axs[1].set_xlabel('Inward depth threshold ℓ (m)')
    axs[1].set_ylabel('Guaranteed upper mass-fraction bound')
    axs[1].set_title('Rational-certified Agmon envelope')
    axs[1].legend(fontsize=8)
    axs[1].grid(alpha=.2)
    fig.tight_layout()
    fig.savefig(ROOT/'figures'/'fig12_r6_shell_localization.pdf',bbox_inches='tight')
    plt.close(fig)
    return res

if __name__=='__main__':
    run()

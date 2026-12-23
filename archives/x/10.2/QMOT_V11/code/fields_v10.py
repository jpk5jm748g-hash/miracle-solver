"""Internal annular cross-section finite-volume electrostatics/steady heat;
scalar optical Helmholtz overlap and 1-D elastic screening, not full vector FEM.
SI units except grid coordinates in um. Insulated radial outer walls.
"""
from pathlib import Path
import numpy as np,json
from scipy.constants import epsilon_0,h,c
from scipy.sparse import coo_matrix,diags,kron,eye
from scipy.sparse.linalg import spsolve,eigsh
ROOT=Path(__file__).resolve().parents[1]; D=json.loads((ROOT/'data/design_v10.json').read_text()); geo=D['geometry_um']; mat=D['materials']; op=D['operation']; R=geo['ring_radius']; w=geo['ring_width']; t=geo['LN_thickness']; s=geo['oxide_top']; ew=geo['electrode_width']; met=geo['metal_thickness']; fm=op['f_m_Hz']; fo=c/op['lambda_o_m']

def grid(dx,pad,zlo,zhi):
    nr=round(2*pad/dx); nz=round((zhi-zlo)/dx)
    r=R-pad+(np.arange(nr)+.5)*dx; z=zlo+(np.arange(nz)+.5)*dx
    r,z=np.meshgrid(r,z); dr=2*pad/nr; dz=(zhi-zlo)/nz
    vol=2*np.pi*r*dr*dz*1e-18
    core=(abs(r-R)<w/2)&(abs(z)<t/2)
    return r,z,dr,dz,vol,core

def conductance(r,dr,dz,ar,az):
    nz,nr=r.shape; ids=np.arange(nz*nr).reshape(nz,nr)
    def hm(x,y):return 2*x*y/(x+y)
    a=ids[:,:-1].ravel(); b=ids[:,1:].ravel(); g= (hm(ar[:,:-1],ar[:,1:])*2*np.pi*(r[:,:-1]+r[:,1:])/2*dz/dr*1e-6).ravel()
    u=ids[:-1,:].ravel(); v=ids[1:,:].ravel(); j=(hm(az[:-1,:],az[1:,:])*2*np.pi*r[:-1,:]*dr/dz*1e-6).ravel()
    a=np.r_[a,u];b=np.r_[b,v];g=np.r_[g,j]; A=coo_matrix((np.r_[g,g,-g,-g],(np.r_[a,b,a,b],np.r_[a,b,b,a])),shape=(nr*nz,nr*nz)).tocsr()
    return A,a,b,g

def electro(dx,pad):
    r,z,dr,dz,vol,core=grid(dx,pad,-pad,pad); nz,nr=r.shape
    ar=epsilon_0*np.where(core,44.,mat['eps_SiO2_RF']);az=epsilon_0*np.where(core,mat['eps_LN_RF_z'],mat['eps_SiO2_RF']);A,a,b,g=conductance(r,dr,dz,ar,az)
    top=(abs(r-R)<ew/2)&(z>=t/2+s)&(z<t/2+s+met); bot=np.flip(top,axis=0)
    fixed=(top|bot).ravel(); free=~fixed; V=np.zeros(r.size);V[top.ravel()]=.5;V[bot.ravel()]=-.5
    V[free]=spsolve(A[free][:,free],-A[free][:,fixed]@V[fixed]); q=A@V
    C=float(np.sum(g*(V[a]-V[b])**2)); Qp=float(q[top.ravel()].sum());Qn=float(q[bot.ravel()].sum());res=float(np.linalg.norm(q[free],1)/C)
    Ctot=2*C+op['RF_parasitic_cap_F'];Vzp=np.sqrt(h*fm/(2*Ctot));Ez=-np.gradient(V.reshape(r.shape),dz*1e-6,axis=0)*Vzp
    # separate scalar optical mode, n_e everywhere inside core, constant silica cladding;
    # field weighting uses scalar electric perturbation expression, not Maxwell normalization.
    n2=np.where(core,mat['n_e']**2,mat['n_SiO2']**2);k0=2*np.pi/(op['lambda_o_m']*1e6)
    X=diags([np.ones(nr-1),-2*np.ones(nr),np.ones(nr-1)],[-1,0,1],format='csc')/dr**2
    Z=diags([np.ones(nz-1),-2*np.ones(nz),np.ones(nz-1)],[-1,0,1],format='csc')/dz**2
    H=kron(eye(nz),X)+kron(Z,eye(nr))+diags((k0*k0*n2).ravel());ev,vec=eigsh(H.tocsc(),k=1,sigma=k0*k0*mat['n_e']**2,tol=1e-10);psi=vec[:,0].reshape(r.shape);weight=psi**2*vol
    n_eff=float(np.sqrt(ev[0])/k0);g0=fo*mat['n_e']**4*mat['r33_m_per_V']/2*abs(float((Ez[core]*weight[core]).sum()/(n2*weight).sum()))
    return {'dx_um':dx,'pad_um':pad,'cells':r.size,'C_one_F':C,'C_total_F':Ctot,'L_H':1/((2*np.pi*fm)**2*Ctot),'V_zpf_V':Vzp,'mean_Ez_abs_V_m':float(np.average(abs(Ez[core]),weights=vol[core])),'scalar_neff':n_eff,'scalar_g0_Hz':g0,'relative_charge_energy_error':abs(Qp-C)/C,'relative_charge_imbalance':abs(Qp+Qn)/C,'relative_residual':res},(r,z,V.reshape(r.shape),Ez,psi)

def heat(dx,pad):
    r,z,dr,dz,vol,core=grid(dx,pad,-t/2-geo['oxide_bottom'],t/2+s+met);nz,nr=r.shape
    K=np.where(core,op['k_LN_T3_W_m_K4'],op['k_oxide_T3_W_m_K4'])/4
    A,a,b,g=conductance(r,dr,dz,K,K); B=op['B_W_m2_K4']; area=2*np.pi*r[0,:]*dr*1e-12; # series of half-cell and interface
    gb=area/(1/B+dz*1e-6/(2*K[0,:]));diag=np.zeros(r.size);diag[:nr]=gb; A=A+diags(diag)
    # one ring, half of the total heating, distributed uniformly in core
    src=np.zeros(r.shape);src[core]=.5*vol[core]/vol[core].sum();src=src.ravel();u=spsolve(A,src);Rth=float(u.max()); P=(op['T_limit_K']**4-op['bath_K']**4)/Rth
    return {'dx_um':dx,'pad_um':pad,'cells':r.size,'R4_K4_W':Rth,'P_limit_W':P,'heat_balance_residual':float(abs(np.dot(gb,u[:nr])-.5)/.5),'relative_equation_residual':float(np.linalg.norm(A@u-src,1)/.5)},(r,z,u.reshape(r.shape))

if __name__=='__main__':
    er=[];hr=[]
    for dx,pad in [(.1,2),(.05,2),(.025,2),(.025,3)]:
        e,field=electro(dx,pad);q,temp=heat(dx,pad);er.append(e);hr.append(q);print('ELECTRO',e,flush=True);print('HEAT',q,flush=True)
    # Bulk axial thickness acoustic screening: short-circuit E vs open D.
    cE=242.4e9;e33=1.33;rho=4640.;eps=epsilon_0*27.9;cD=cE+e33**2/eps
    elastic={'cE_Pa':cE,'cD_Pa':cD,'rho_kg_m3':rho,'e33_C_m2':e33,'free_free_E_Hz':float(np.sqrt(cE/rho)/(2*t*1e-6)),'free_free_D_Hz':float(np.sqrt(cD/rho)/(2*t*1e-6)),'clamped_free_E_Hz':float(np.sqrt(cE/rho)/(4*t*1e-6)),'shear_halfwave_Hz':float(np.sqrt(59.5e9/rho)/(2*t*1e-6)),'scope':'bulk 1-D uniform plate, not hybrid mechanical modes'}
    print('ELASTIC',elastic,flush=True)
    (ROOT/'data/fields_v10.json').write_text(json.dumps({'electrostatic':er,'thermal':hr,'elastic':elastic,'scope':'isolated-ring axisymmetric electrostatic and thermal finite volume, scalar transverse optical overlap, no metal optical loss or piezoelastic feedback'},indent=2))
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,3,figsize=(10,3.5),constrained_layout=True)
    r,z,V,Ez,psi=field
    for ax,f,title in [(axs[0],V,'RF potential (V per 1 V drive)'),(axs[1],abs(Ez),'Zero-point axial field (V/m)')]:
      im=ax.pcolormesh(r-R,z,f,shading='auto',rasterized=True);fig.colorbar(im,ax=ax,shrink=.75);ax.set_title(title,fontsize=9);ax.set_aspect('equal');ax.set_xlim(-1.8,1.8);ax.set_ylim(-1.6,1.6);ax.set_xlabel('radial offset (um)');ax.set_ylabel('z (um)')
    r,z,u=temp;P=hr[-1]['P_limit_W'];im=axs[2].pcolormesh(r-R,z,1000*(op['bath_K']**4+P*u)**.25,shading='auto',rasterized=True);fig.colorbar(im,ax=axs[2],shrink=.75);axs[2].set_title('Steady temperature (mK)',fontsize=9);axs[2].set_aspect('equal');axs[2].set_xlim(-1.8,1.8);axs[2].set_xlabel('radial offset (um)');axs[2].set_ylabel('z (um)')
    fig.savefig(ROOT/'figures/fields_v10.pdf');plt.close(fig)

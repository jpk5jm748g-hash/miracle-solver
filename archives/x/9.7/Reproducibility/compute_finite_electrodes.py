"""R48: 3-D cylindrical finite-difference Laplace with finite piecewise-constant electrodes.
Verifies one concrete finite-electrode implementation of R45 three-phase traces,
not 3-D retarded Maxwell or fabricated hardware. Units use a = 1 micrometre.
Numerical residuals are checked against the assembled stencil.
"""
import argparse, json, time
from pathlib import Path
import numpy as np
from numpy.fft import fft, ifft
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.interpolate import RectBivariateSpline

P=Path(__file__).resolve().parent
b,L,Z=0.5,30.,2.
a=1e-6; Vrf=0.0004121422412833584; r0=0.1
PATCH_T=12;PATCH_R=12;PATCH_Z=8

# harmonic multipoles (dimensionless phi in SI volts)
def analytic(r,theta,z):
    w2 = r**(-2)*np.exp(-2j*theta)
    w4 = r**(-4)*np.exp(-4j*theta)
    f1=(w4.real-2*w2.real)/8
    f2=z*(w2.real-w4.real)/2
    f3=-z*w2.imag/2
    return np.stack(np.broadcast_arrays(100*Vrf*f1,100*Vrf*f2,100*Vrf*f3, -0.5*w2.real, -0.5*w2.imag, z*w2.real),axis=0)

def segmented_trace(which,rv,tv,zv,side):
    # angular patches come in exact half-turn paired groups
    tp=np.floor((np.mod(tv,2*np.pi)/(2*np.pi))*PATCH_T+1e-9).astype(int)%PATCH_T
    tv=(tp+0.5)*2*np.pi/PATCH_T
    if side in ('inner','outer'):
        zp=np.clip(np.floor((zv+Z)/(2*Z)*PATCH_Z).astype(int),0,PATCH_Z-1)
        zv=-Z+(zp+0.5)*2*Z/PATCH_Z
        rv = np.full_like(tv, b if side=='inner' else L, dtype=float)
    else:
        rp=np.clip(np.floor((rv-b)/(L-b)*PATCH_R).astype(int),0,PATCH_R-1)
        rv=b+(rp+0.5)*(L-b)/PATCH_R
        zv=np.full_like(tv, -Z if side=='bottom' else Z, dtype=float)
    return analytic(rv,tv,zv)[which]

def matrices(nr,nt,nz):
    rr=b+(L-b)*np.linspace(0,1,nr)**1.62
    tt=2*np.pi*(np.arange(nt)+0.5)/nt
    zz=np.linspace(-Z,Z,nz)
    drp=rr[2:]-rr[1:-1];drm=rr[1:-1]-rr[:-2]; drh=(drp+drm)/2
    ap=((rr[1:-1]+rr[2:])/2)/(rr[1:-1]*drp*drh)
    am=((rr[1:-1]+rr[:-2])/2)/(rr[1:-1]*drm*drh)
    az=1/(zz[1]-zz[0])**2
    nr0=nr-2; nz0=nz-2
    I=np.arange(nr0*nz0).reshape(nr0,nz0)
    rows=[];cols=[];base=[];rb=[]; cb=[]; vb=[]
    for ii in range(nr0):
      for kk in range(nz0):
        p=int(I[ii,kk]);rows.append(p);cols.append(p);base.append(ap[ii]+am[ii]+2*az)
        if ii>0:rows.append(p);cols.append(int(I[ii-1,kk]));base.append(-am[ii])
        if ii<nr0-1:rows.append(p);cols.append(int(I[ii+1,kk]));base.append(-ap[ii])
        if kk>0:rows.append(p);cols.append(int(I[ii,kk-1]));base.append(-az)
        if kk<nz0-1:rows.append(p);cols.append(int(I[ii,kk+1]));base.append(-az)
    shape=(nr0*nz0,nr0*nz0)
    basemat=coo_matrix((base,(rows,cols)),shape=shape).tocsc()
    inv_r_sq=np.repeat(1/rr[1:-1]**2,nz0)
    return rr,tt,zz,ap,am,az,basemat,inv_r_sq

def solve(nr,nt,nz,mode='segmented',calibrate=True):
    t0=time.time(); rr,tt,zz,ap,am,az,B,ir2=matrices(nr,nt,nz)
    nc=6 if calibrate else 3
    theta=tt
    def tr(which,rs,thetas,zs,side):
      if mode=='segmented':return segmented_trace(which,rs,thetas,zs,side)
      return analytic(rs,thetas,zs)[which]
    # fixed Dirichlet boundaries for each 3-phase harmonic amplitude
    trace=np.zeros((nc,nr,nt,nz))
    for j in range(nc):
      for i,rho in enumerate(rr):
        thv=tt; rv=np.full(nt,rho)
        trace[j,i,:,0]=tr(j,rv,thv,np.full(nt,-Z),'bottom')
        trace[j,i,:,-1]=tr(j,rv,thv,np.full(nt,Z),'top')
      for k,z in enumerate(zz):
        trace[j,0,:,k]=tr(j,np.full(nt,b),tt,np.full(nt,z),'inner')
        trace[j,-1,:,k]=tr(j,np.full(nt,L),tt,np.full(nt,z),'outer')
    # 3-D FD stencil diagonal in theta Fourier index. Spectral solve is
    # EXACTLY equivalent to 3-D centered FD with periodic azimuthal differences.
    Vhat=np.zeros((nc,nr,nt,nz),complex)
    bdhat=fft(trace,axis=2)
    Vhat[:,:, :,0]=bdhat[:,:,:,0];Vhat[:,:,:,-1]=bdhat[:,:,:,-1]
    Vhat[:,0,:,:]=bdhat[:,0,:,:];Vhat[:,-1,:,:]=bdhat[:,-1,:,:]
    residual=[]
    for m in range(nt):
      lam=(2*np.sin(np.pi*m/nt)/(2*np.pi/nt))**2
      import scipy.sparse as sp
      A=B + sp.diags(lam*ir2)
      lu=splu(A)
      rhs=np.zeros((nc,nr-2,nz-2),complex)
      rhs[:,0,:]+=am[0]*bdhat[:,0,m,1:-1]
      rhs[:,-1,:]+=ap[-1]*bdhat[:,-1,m,1:-1]
      rhs[:,:,0]+=az*bdhat[:,1:-1,m,0]
      rhs[:,:,-1]+=az*bdhat[:,1:-1,m,-1]
      rhsvec=rhs.reshape(nc,-1).T
      solution=lu.solve(rhsvec.real)+1j*lu.solve(rhsvec.imag)
      Vhat[:,1:-1,m,1:-1]=solution.T.reshape(nc,nr-2,nz-2)
      residual.append(float(np.max(np.abs(A@solution-rhs.reshape(nc,-1).T)))/max(1,np.max(np.abs(rhs))))
    V=ifft(Vhat,axis=2).real
    max_imag=float(np.max(np.abs(ifft(Vhat,axis=2).imag)))
    # Interior full 3D max normalized Laplacian residual (normalized by field curvature scale)
    lap=[]
    for j in range(nc):
      W=V[j]
      ang=(np.roll(W[:, :, 1:-1],-1,axis=1)-2*W[:,:,1:-1]+np.roll(W[:,:,1:-1],1,axis=1))/(2*np.pi/nt)**2
      x=ap[:,None,None]*(W[2:,:,1:-1]-W[1:-1,:,1:-1])-am[:,None,None]*(W[1:-1,:,1:-1]-W[:-2,:,1:-1])
      y=az*(W[1:-1,:,2:]-2*W[1:-1,:,1:-1]+W[1:-1,:,:-2])
      l=x+y+ang[1:-1,:,:]/rr[1:-1,None,None]**2
      lap.append(float(np.max(np.abs(l)))/max(1,np.max(np.abs(W))*100))
    # center gradients/hessians on 3-D smooth solution interpolants
    w_hat=Vhat/nt
    def derivatives(i0,theta=0):
      entries=np.zeros((nc,10),complex)
      for m in range(nt):
       signed=m if m<=nt//2 else m-nt
       amp=np.exp(1j*signed*(theta-np.pi/nt))
       for j in range(nc):
        splR=RectBivariateSpline(rr,zz,w_hat[j,:,m,:].real,kx=3,ky=3,s=0)
        splI=RectBivariateSpline(rr,zz,w_hat[j,:,m,:].imag,kx=3,ky=3,s=0)
        def v(dx=0,dy=0):return (splR(i0,0,dx=dx,dy=dy)[0,0]+1j*splI(i0,0,dx=dx,dy=dy)[0,0])*amp
        f=v();fr=v(1,0);fz=v(0,1); frr=v(2,0); frz=v(1,1);fzz=v(0,2)
        entries[j]+=np.array([f,fr,1j*signed*f/i0,fz,frr,(fr/i0-signed*signed*f/i0**2),fzz,1j*signed*(fr/i0-f/i0**2),frz,1j*signed*fz/i0])
      return entries.real
    dplus=derivatives(1.,0)
    dminus=derivatives(1.,np.pi)
    # Calibration patterns belong to same three independent RF voltage channels.
    # The 3x3 gradient response has no postulated favorable coupling constant.
    calib_report=None
    if calibrate:
      M=dplus[3:6,1:4].T
      try: coefficients=np.linalg.solve(M,-dplus[:3,1:4].T).T
      except np.linalg.LinAlgError: coefficients=np.full((3,3),np.nan)
      calibrated_g=dplus[:3,1:4]+coefficients@dplus[3:6,1:4]
      dpp=dplus[:3]+coefficients@dplus[3:6]
      dmm=dminus[:3]+coefficients@dminus[3:6]
      # Full Cartesian Hessian at the x=s null.
      def hm(d):
        return np.array([[d[4],d[7],d[8]],[d[7],d[5],d[9]],[d[8],d[9],d[6]]])
      Q=np.stack([hm(d)/ (Vrf/r0**2) for d in dpp])
      # 3-D vacuum field energy averaged over a 1 GHz cycle. Smooth Maxwell
      # total energy is not certified: zero-gap patch jumps make the H1 energy
      # unbounded in the continuum. The mesh energy is diagnostic only.
      from scipy.integrate import trapezoid
      Vcal=V[:3]+np.einsum('jk,krmn->jrmn',coefficients,V[3:6])
      phase=np.array([0,np.pi/3,2*np.pi/3]);
      harmonic=np.einsum('j,jrmn->rmn',np.exp(1j*phase),Vcal)
      dR=np.gradient(harmonic,rr,axis=0,edge_order=2)
      dZ=np.gradient(harmonic,zz,axis=2,edge_order=2)
      dTheta=(np.roll(harmonic,-1,axis=1)-np.roll(harmonic,1,axis=1))/(4*np.pi/nt)
      intensity=(abs(dR)**2+abs(dZ)**2+abs(dTheta/rr[:,None,None])**2)
      energy_avg=8.8541878128e-12/4 * a * (2*np.pi/nt)* float(trapezoid(trapezoid(intensity*rr[:,None,None],rr,axis=0),zz,axis=1).sum())
      calib_report={'mesh_averaged_electric_energy_J':energy_avg,
          'dielectric_power_per_unit_tan_delta_W':float(2*np.pi*2e9*energy_avg),
          'mesh_energy_is_continuum_convergence_certificate':False,
          'max_calibrating_coefficient_mV':float(1000*np.max(abs(coefficients))),
          'gradient_response_matrix_per_V':M.tolist(),
         'calibrating_voltage_coefficients_V':coefficients.tolist(),
         'postcalibration_grad_plus_V_per_a':calibrated_g.tolist(),
         'postcalibration_grad_minus_V_per_a':dmm[:,1:4].tolist(),
         'postcalibration_Q_Hessians':Q.tolist(),
         'calibration_matrix_condition_number':float(np.linalg.cond(M)),
         'postcalibration_Floquet_secular_fraction':None}
      from scipy.integrate import solve_ivp
      def op(t):
         H=sum(mat*np.cos(t+f) for mat,f in zip(Q,[0,np.pi/3,2*np.pi/3]))
         return np.block([[np.zeros((3,3)),np.eye(3)],[-0.1*H,np.zeros((3,3))]])
      try:
         sol=solve_ivp(lambda t,x:(op(t)@x.reshape(6,6)).ravel(),(0,2*np.pi),np.eye(6).ravel(),rtol=1e-9,atol=1e-11,method='DOP853')
         multip=np.linalg.eigvals(sol.y[:,-1].reshape(6,6))
         calib_report['Floquet_max_modulus_departure']=float(np.max(abs(abs(multip)-1)))
         calib_report['Floquet_secular_fraction']=sorted([float(np.angle(x)/(2*np.pi)) for x in multip if np.angle(x)>1e-6])
      except Exception as exc:
         calib_report['Floquet_computation_error']=str(exc)
    # estimated electron-torus RF potential via Fourier reconstruction along r and z
    top=[]
    for j in range(3):
      # signal at r=19,20,21 and near z=0 (theta all)
      vv=[]
      for rad in (19.,20.,21.):
       i=np.searchsorted(rr,rad)-1
       a_=(rad-rr[i])/(rr[i+1]-rr[i])
       k=np.searchsorted(zz,0)-1;az_=(0-zz[k])/(zz[k+1]-zz[k])
       val=(1-a_)*((1-az_)*V[j,i,:,k]+az_*V[j,i,:,k+1])+a_*((1-az_)*V[j,i+1,:,k]+az_*V[j,i+1,:,k+1])
       vv.append(np.max(np.abs(val)))
      top.append(max(vv))
    return {'mode':mode,'grid':[nr,nt,nz],'elapsed_s':time.time()-t0,'rmesh_spacing_at_proton':float(np.diff(rr)[np.searchsorted(rr,1.)-1]),'max_fourier_solve_relative_residual':max(residual),'max_complex_roundoff':max_imag,'max_3D_FD_normalized_residual':max(lap),'grad_plus_V_per_a':dplus[:,1:4].tolist(),'grad_minus_V_per_a':dminus[:,1:4].tolist(),'hessian_diagonal_plus_V_per_a2':dplus[:,4:7].tolist(),'max_electron_phi_at_z0_V':top,'max_total_electron_phi_at_z0_V':float(sum(top)),'calibration':calib_report},V,rr,tt,zz

if __name__=='__main__':
    data=[]
    for shape in [(42,36,19),(60,48,25),(84,72,33),(120,96,49)]:
      x,*_=solve(*shape)
      print('grid',shape,'t_s',round(x['elapsed_s'],2),'L∞voltage',x['max_total_electron_phi_at_z0_V'],'g',x['grad_plus_V_per_a'],'fdres',x['max_3D_FD_normalized_residual'],flush=True)
      data.append(x)
    out={'source':'R45 analytic harmonic boundary traces replaced by 12 azimuthal x 12 radial x 8 height finite electrode patches','grid_results':data,'full_wave_Maxwell':False,'physical_device_certified':False,'material_geometry_calibration_complete':False}
    (P/'electrode_fd.json').write_text(json.dumps(out,indent=2))

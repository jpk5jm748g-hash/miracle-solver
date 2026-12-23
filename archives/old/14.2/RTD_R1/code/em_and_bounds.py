import numpy as np, json
from scipy.constants import c,mu_0,epsilon_0
from scipy.linalg import solve_banded
from scipy.optimize import root
from scipy.interpolate import CubicSpline
from pathlib import Path
BASE=Path(__file__).resolve().parents[1]; r=json.load(open(BASE/'data/oscillator.json')); V,I,*_=np.loadtxt(BASE/'data/iv_sp.csv',delimiter=',',skiprows=1).T
F=CubicSpline(V,I); gd=F(r['bias_internal_V'],1); Rs=r['Rs_ohm']; Cd=r['C_fF']*1e-15; Cp=r['Cp_fF']*1e-15; Gr=r['Gr_mS']*.001; Gl=r['Gl_mS']*.001; f=r['frequency_THz']*1e12; w=2*np.pi*f; vp=c/np.sqrt(2.2)
Yd=lambda s: (gd+s*Cd)/(1+Rs*(gd+s*Cd))+s*Cp
Yc=Yd(1j*w).imag/2; Zc=1/Yc; ell=.75*vp/f; Zout=1/Gr
# Ring TEM field solves V''=-(omega/vp)^2 V, V(0)=V(ell)=1 (peak phasor).
# Output port: uniform TEM line with an outgoing-wave boundary; unit port voltage.
def solve_ring(N):
    dx=ell/N; k=w/vp; n=N-1; ab=np.zeros((3,n),complex); ab[0,1:]=1; ab[2,:-1]=1; ab[1,:]=-2+(k*dx)**2; b=np.zeros(n,complex); b[0]=-1;b[-1]=-1
    U=np.r_[1,solve_banded((1,1),ab,b),1]; d0=(-3*U[0]+4*U[1]-U[2])/(2*dx); dn=(3*U[-1]-4*U[-2]+U[-3])/(2*dx)
    # current = -V'/(j omega L'); L'=Zc/vp
    Y=(dn-d0)/(1j*w*Zc/vp)
    return np.linspace(0,ell,N+1),U,Y

def solve_port(N):
    length=.8*vp/f; dx=length/N; k=w/vp; ab=np.zeros((3,N),complex); ab[0,1:]=1; ab[2,:-1]=1; ab[1,:]=-2+(k*dx)**2
    # second order outgoing boundary using ghost elimination: V'(L)=-jk V(L)
    ab[1,-1]=-2+(k*dx)**2-2j*k*dx; ab[2,-2]=2
    b=np.zeros(N,complex);b[0]=-1
    U=np.r_[1,solve_banded((1,1),ab,b)]; d0=(-3*U[0]+4*U[1]-U[2])/(2*dx)
    Yin=-d0/(1j*w*Zout/vp); pin=.5*Yin.real; pout=.5*abs(U[-1])**2/Zout
    return np.linspace(0,length,N+1),U,Yin,pin,pout
Yexact=2j*Yc*np.tan(w*ell/(2*vp)); rows=[]
for N in [100,200,400,800,1600]:
    x,U,Y=solve_ring(N); z,Q,Yp,pi,po=solve_port(N); rows.append([N,Y.real,Y.imag,abs(Y-Yexact),Yp.real,Yp.imag,pi,po,abs(pi-po)])
np.savetxt(BASE/'data/em_convergence.csv',rows,delimiter=',',header='N,ring_G_S,ring_B_S,ring_error_S,port_G_S,port_B_S,port_P_in_W_at_1Vpk,port_P_out_W,port_flux_residual_W',comments='')
np.savetxt(BASE/'data/em_fields.csv',np.column_stack([x*1e6,U.real,U.imag,z*1e6,Q.real,Q.imag]),delimiter=',',header='ring_z_um,ring_V_re,ring_V_im,port_z_um,port_V_re,port_V_im',comments='')
# frequency cutoff for constant negative quasi-static slope and Rs, Cd. Add constant load.
a=1+Rs*gd; cutoff=np.sqrt(max(0,-gd*a/Rs))/(2*np.pi*Cd)
loaded=np.sqrt(max(0,(-gd*a-(Gr+Gl)*a*a)/(Rs*(1+(Gr+Gl)*Rs))))/(2*np.pi*Cd)
Ytot=lambda s:Yd(s)+Gr+Gl+2*Yc*np.tanh(s*ell/(2*vp))
def residual(z):
    y=Ytot((z[0]+1j*z[1])*1e12); return [y.real,y.imag]
roots=[]
for a0 in [.1,1,3,5]:
 for b0 in np.linspace(.3,12,24):
    sol=root(residual,[a0,b0]); s=sol.x
    if sol.success and np.linalg.norm(residual(s))<1e-8 and s[0]>0 and s[1]>0 and all(np.linalg.norm(s-np.array(t))>1e-5 for t in roots):roots.append(s.tolist())
# Sharp relaxed single-moment envelope (discrete grid): all two-point distributions at mean internal bias.
mu=r['bias_internal_V']; x0=np.linspace(.10,mu,601);x1=np.linspace(mu,.40,601);X=x0[:,None]; Z=x1[None,:]; D=Z-X; p=np.divide(Z-mu,D,out=np.zeros_like(D),where=D>0); i0=F(X);i1=F(Z); im=p*i0+(1-p)*i1; pac=-(p*(X-mu)*i0+(1-p)*(Z-mu)*i1); eta=pac/(mu*im); idx=np.unravel_index(np.nanargmax(eta),eta.shape)
res=dict(gd_S=float(gd),unloaded_cutoff_THz=cutoff/1e12,loaded_cutoff_THz=loaded/1e12,ring_length_um=ell*1e6,ring_Z_ohm=Zc,port_Z_ohm=Zout,ring_B_S=Yexact.imag,port_power_per_Vpk_W=.5*Gr,ring_root_candidates_per_ps=roots,relaxed_grid_eta=float(eta[idx]),relaxed_grid_support_V=[float(X[idx[0],0]),float(Z[0,idx[1]])],relaxed_grid_Pac_max_W=float(pac.max()),relaxation_voltage_interval_V=[.10,.40],max_port_residual_W=rows[-1][-1],ring_admittance_error_S=rows[-1][3])
json.dump(res,open(BASE/'data/em_bounds.json','w'),indent=2); print(res)

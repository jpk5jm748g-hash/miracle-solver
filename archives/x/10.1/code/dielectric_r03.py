"""Full-vector Fourier-reduced magnetic-field FEM on a silica-air rectangular toroidal guide.
Outer PEC box, fitted dielectric interface; divergence penalty separates gradient branch.
Q1 numerical convergence only; no open-radiation linewidth or rigorous mesh enclosure.
Run OPENBLAS_NUM_THREADS=1 python code/dielectric_r03.py.
"""
import pathlib,math,json,sys,numpy as np,scipy
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh,solve
from numpy.polynomial.legendre import leggauss,legvander,Legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=pathlib.Path(__file__).resolve().parents[1]
source=(P/'code'/'advance_r03.py').read_text()
exec(compile(source.split('rows=[]\nfor p in (6,8,10,12,14,16,18):')[0],str(P/'code'/'advance_r03.py'),'exec'))
# positive azimuthal order for assembly; a negative-order field follows by conjugation.

def axis(core,air,step):
    na=int(np.ceil(air/step)); nc=int(np.ceil(core/step)); return np.concatenate([np.linspace(-core/2-air,-core/2,na+1)[:-1],np.linspace(-core/2,core/2,nc+1)[:-1],np.linspace(core/2,core/2+air,na+1)])
def grid(air,step):
    x=axis(W,air,step); z=axis(H,air,step); nx=len(x); nz=len(z); nn=nx*nz
    I,J=np.meshgrid(np.arange(nx-1),np.arange(nz-1),indexing='ij'); i=I.ravel(); j=J.ravel(); hx=x[i+1]-x[i]; hz=z[j+1]-z[j]; xm=x[i]+hx/2; zm=z[j]+hz/2
    nodes=np.column_stack([i*nz+j,(i+1)*nz+j,i*nz+j+1,(i+1)*nz+j+1]); inds=np.concatenate([nodes+nn*k for k in range(3)],axis=1)
    core=(abs(xm)<W/2)&(abs(zm)<H/2); er=np.where(core,n*n,1.)
    keep=np.ones(3*nn,dtype=bool); keep[:nz]=False; keep[(nx-1)*nz:nn]=False; keep[2*nn:][np.arange(nn)%nz==0]=False; keep[2*nn:][np.arange(nn)%nz==nz-1]=False
    return dict(x=x,z=z,nx=nx,nz=nz,nn=nn,i=i,j=j,hx=hx,hz=hz,xm=xm,zm=zm,nodes=nodes,inds=inds,core=core,er=er,keep=keep)

def shapes(s,t,hx,hz):
    F=np.array([(1-s)*(1-t),(1+s)*(1-t),(1-s)*(1+t),(1+s)*(1+t)])/4
    Dx=np.array([-(1-t),(1-t),-(1+t),(1+t)])[None,:]/(2*hx[:,None]); Dz=np.array([-(1-s),-(1+s),(1-s),(1+s)])[None,:]/(2*hz[:,None]); F=np.broadcast_to(F,Dx.shape)
    return F,Dx,Dz

def fem(g,m):
    hx,hz,xm,er=g['hx'],g['hz'],g['xm'],g['er']; ne=len(hx); K=np.zeros((ne,12,12)); M=K.copy(); D=K.copy(); gp,gw=leggauss(3)
    for i,s in enumerate(gp):
        for j,t in enumerate(gp):
            F,Dx,Dz=shapes(s,t,hx,hz); r=R+xm+s*hx/2; inv=1/r[:,None]; qv=m*inv; zero=np.zeros_like(F); wt=gw[i]*gw[j]*hx*hz/4*r/R
            # H=(Hr, i*Hphi_real, Hz); curl=(i*c_r, c_phi, i*c_z), divergence real.
            cr=np.concatenate([zero,-Dz,qv*F],axis=1); cp=np.concatenate([Dz,zero,-Dx],axis=1); cz=np.concatenate([-qv*F,Dx+inv*F,zero],axis=1)
            div=np.concatenate([Dx+inv*F,-qv*F,Dz],axis=1)
            def outer(a,b): return np.einsum('ni,nj->nij',a,b,optimize=True)
            divv=wt[:,None,None]*outer(div,div); D+=divv; K+=divv+(wt/er)[:,None,None]*(outer(cr,cr)+outer(cp,cp)+outer(cz,cz))
            mm=wt[:,None,None]*outer(F,F)
            for k in range(3):M[:,4*k:4*k+4,4*k:4*k+4]+=mm
    nn=g['nn']; idx=g['inds']; r=np.broadcast_to(idx[:,:,None],K.shape).ravel(); col=np.broadcast_to(idx[:,None,:],K.shape).ravel(); keep=g['keep']; dim=3*nn
    def sparse(A):return coo_matrix((A.ravel(),(r,col)),shape=(dim,dim)).tocsr()[keep][:,keep].tocsc()
    KS,MS,DS=sparse(K),sparse(M),sparse(D)
    # sigma is below expected lowest guided eigenvalue. Exact bound for continuous gradient modes from Neumann scalar Laplacian.
    sig=(m/(R+max(g['x']))/n)**2*.96
    ev,U=eigsh(KS,k=4,M=MS,sigma=sig,which='LM',tol=1e-11,maxiter=1000,v0=np.random.default_rng(2112).normal(size=KS.shape[0])); order=np.argsort(ev); ev=ev[order]; U=U[:,order]; resid=np.linalg.norm(KS@U-(MS@U)*ev,axis=0)/np.linalg.norm(KS@U,axis=0)
    dis=np.einsum('ij,ij->j',U,DS@U)/ev
    full=np.zeros((dim,4)); full[keep,:]=U
    def field(x,z,side=(0,0),mode=0,negative=False):
        # side selects core/cladding at an interface using infinitesimal search shift; evaluate actual trace coordinate.
        x=np.asarray(x); z=np.asarray(z); i=np.clip(np.searchsorted(g['x'],x+side[0]*1e-8,side='right')-1,0,g['nx']-2); j=np.clip(np.searchsorted(g['z'],z+side[1]*1e-8,side='right')-1,0,g['nz']-2); hx=g['x'][i+1]-g['x'][i]; hz=g['z'][j+1]-g['z'][j]; s=2*(x-g['x'][i])/hx-1; t=2*(z-g['z'][j])/hz-1
        F=np.column_stack([(1-s)*(1-t),(1+s)*(1-t),(1-s)*(1+t),(1+s)*(1+t)])/4; Dx=np.column_stack([-(1-t),1-t,-(1+t),1+t])/(2*hx[:,None]); Dz=np.column_stack([-(1-s),-(1+s),1-s,1+s])/(2*hz[:,None]); nodes=np.column_stack([i*g['nz']+j,(i+1)*g['nz']+j,i*g['nz']+j+1,(i+1)*g['nz']+j+1]); vals=full[:,mode].reshape(3,nn)[:,nodes]; hv=np.einsum('cni,ni->cn',vals,F); dx=np.einsum('cni,ni->cn',vals,Dx); dz=np.einsum('cni,ni->cn',vals,Dz); r=R+x; q0=m/r
        curl=np.vstack([1j*(q0*hv[2]-dz[1]),dz[0]-dx[2],1j*(dx[1]+hv[1]/r-q0*hv[0])]); ee=g['er'][i*(g['nz']-1)+j]; E=1j*curl/(np.sqrt(ev[mode])*ee)
        # Optical E at negative order is the conjugate of positive-order E (overall phase irrelevant).
        return E.conj() if negative else E,ee
    # Normalize E using exact same FEM quadrature; div penalty introduces slight non-unit electric norm.
    gp,gw=leggauss(3); norms=np.zeros(4); core_e=np.zeros(4)
    for i,s in enumerate(gp):
        for j,t in enumerate(gp):
            x=g['xm']+s*g['hx']/2; z=g['zm']+t*g['hz']/2; wt=gw[i]*gw[j]*g['hx']*g['hz']/4*(R+x)/R
            for k in range(4):
                E,er=field(x,z,mode=k); v=wt*er*np.sum(abs(E)**2,axis=0); norms[k]+=v.sum(); core_e[k]+=v[g['core']].sum()
    def evalfield(x,z,side=(0,0),mode=0,negative=False):
        E,er=field(x,z,side,mode,negative); return E/math.sqrt(norms[mode]),er
    assert np.all(ev>0)
    return dict(ev=ev,field=evalfield,dis=dis,resid=resid,core_fraction=core_e/norms,full=full,ndof=int(KS.shape[0]),freq=c*1e6/(2*math.pi)*np.sqrt(ev),grad_floor=(m/(R+max(g['x'])))**2)

def drive_optical(g,ss,pp,p):
    # integrate using fitted core cells; full vector PE and moving dielectric interface with both traces.
    gx,gw=leggauss(3)
    core=g['core']; hx,hz,xm,zm=[g[k][core] for k in ('hx','hz','xm','zm')]
    ns=(p+1)**2; Lpe=np.zeros(3*ns,complex); Lmb_core=Lpe.copy(); Lmb_air=Lpe.copy(); trace_num=0.; trace_den=0.
    def bilinear(x,z):
        Es,_=ss['field'](x,z); Ep,_=pp['field'](x,z,negative=True); T=np.einsum('in,jn->ijn',Es.conj(),Ep); return n**4*(p12*np.eye(3)[:,:,None]*np.trace(T,axis1=0,axis2=1)+(p11-p12)*(T+T.transpose(1,0,2))/2)
    for s,ws in zip(gx,gw):
        for t,wt0 in zip(gx,gw):
            x=xm+s*hx/2; z=zm+t*hz/2; r=R+x; w=ws*wt0*hx*hz/4*r/R; B,DX=basis(p,x,W/2); C,DZ=basis(p,z,H/2); T=bilinear(x,z)
            # PE: contract symmetric optical stress with full cylindrical strain (two offdiagonal contributions).
            def integrate(v,A,B): return (A.T@((w*v)[:,None]*B)).ravel()
            Lpe[:ns]+=integrate(T[0,0],DX,C)+integrate((T[1,1]+1j*q*T[0,1])/r,B,C)+integrate(T[0,2],B,DZ)
            Lpe[ns:2*ns]+=integrate((1j*q*T[1,1]-T[0,1])/r,B,C)+integrate(T[0,1],DX,C)+integrate(T[1,2],B,DZ)
            Lpe[2*ns:]+=integrate(T[2,2],B,DZ)+integrate(T[0,2],DX,C)+integrate(1j*q*T[1,2]/r,B,C)
    # interface traces at fitted segments. Compute core-side and air-side functional separately.
    for axis0,half,other,comp in [(0,W/2,g['z'],0),(1,H/2,g['x'],2)]:
        tang=np.where(abs((other[:-1]+other[1:])/2)<(H/2 if axis0==0 else W/2))[0]; mid=(other[tang]+other[tang+1])/2; dw=other[tang+1]-other[tang]
        for sign in (-1,1):
            for s,ww in zip(gx,gw):
                a=mid+s*dw/2; x=np.full_like(a,sign*half) if axis0==0 else a; z=a if axis0==0 else np.full_like(a,sign*half); w=ww*dw/2*(R+x)/R*sign; B,_=basis(p,x,W/2); C,_=basis(p,z,H/2)
                vals=[]
                for direction in (-1,1):
                    side=(direction*sign,0) if axis0==0 else (0,direction*sign); Es,eps=ss['field'](x,z,side); Ep,_=pp['field'](x,z,side,negative=True); tang_idx=[i for i in range(3) if i!=comp]
                    vals.append((n*n-1)*np.sum(Es[tang_idx].conj()*Ep[tang_idx],axis=0)-(1/(n*n)-1)*eps**2*Es[comp].conj()*Ep[comp])
                Lmb_core[comp*ns:(comp+1)*ns]+=(B.T@((w*vals[0])[:,None]*C)).ravel(); Lmb_air[comp*ns:(comp+1)*ns]+=(B.T@((w*vals[1])[:,None]*C)).ravel()
                trace_num+=np.sum(abs(w)*abs(vals[0]-vals[1])**2); trace_den+=np.sum(abs(w)*(abs(vals[0])**2+abs(vals[1])**2)/2)
    return Lpe,Lmb_core,Lmb_air,math.sqrt(trace_num/trace_den)

# Use a fixed elastic p=18 basis for cross-mesh comparison; individual resonances are not certified.
p=18; aa=assembly(p,p+9); vals,U=eigh(aa['K'],aa['M']); f=afac*np.sqrt(vals); zp=np.sqrt(hb/(2*2*math.pi*f*rho*volume_factor)); results=[]
for step,air in [(0.2,1.5),(.1,1.5),(.075,1.5),(.075,2.5),(.05,1.5)]:
    g=grid(air,step); ss=fem(g,ms); pp=fem(g,abs(mp)); ob=ss['freq'][0]-pp['freq'][0]; PE,MBc,MBa,trerr=drive_optical(g,ss,pp,p)
    scale=math.sqrt(ss['freq'][0]*pp['freq'][0])/2*1e6*zp
    gpe=scale*(PE@U); gmbc=-scale*(MBc@U); gmba=-scale*(MBa@U); gsum=gpe+(gmbc+gmba)/2
    near=np.flatnonzero(abs(f-ob)<.5e9); k=int(near[np.argmax(abs(gsum[near]))]) if len(near) else int(np.argmin(abs(f-ob)))
    # fixed-force driven response using the interface-averaged load, full viscosity matrix; compare one-sided trace alternatives.
    w=2*math.pi*ob; rat=w*rho/1e21; Di=w/1e9*aa['Kv']; H0=aa['K']-w*rat*aa['M']; De=rat*(2*math.pi*5e8)*aa['M']; Z=H0-1j*(Di+De)
    def resp(L):
        v=L.conj(); x=solve(Z,v,check_finite=False); e=float((x.conj()@De@x).real); inn=float((x.conj()@Di@x).real); total=float((v.conj()@x).imag); return dict(work=e,total=total,ratio=e/total,ledger=abs(total-e-inn)/abs(total))
    rr=dict(step_um=step,cladding_um=air,ndof=ss['ndof'],optical_pump_Hz=float(pp['freq'][0]),optical_signal_Hz=float(ss['freq'][0]),beat_Hz=float(ob),second_optical_gap_Hz=float(ss['freq'][1]-ss['freq'][0]),max_eigen_residual=float(max(ss['resid'].max(),pp['resid'].max())),signal_divergence_energy_fraction=float(ss['dis'][0]),signal_core_electric_fraction=float(ss['core_fraction'][0]),signal_eigenvalue=float(ss['ev'][0]),gradient_branch_floor=float(ss['grad_floor']),field_overlap_adjacent=float(abs(np.vdot(ss['full'][:,0],pp['full'][:,0]))/(np.linalg.norm(ss['full'][:,0])*np.linalg.norm(pp['full'][:,0]))),interface_stress_trace_relative=float(trerr),strongest_candidate=dict(acoustic_Hz=float(f[k]),detuning_Hz=float(f[k]-ob),PE_Hz=float(abs(gpe[k])),MB_core_Hz=float(abs(gmbc[k])),MB_air_Hz=float(abs(gmba[k])),coherent_mean_Hz=float(abs(gsum[k]))),driven_PE_plus_MB_core=resp(PE-MBc),driven_PE_plus_MB_air=resp(PE-MBa),driven_PE_plus_MB_mean=resp(PE-(MBc+MBa)/2))
    results.append(rr); print(rr,flush=True)
    (P/'data'/'r03_dielectric.json').write_text(json.dumps(dict(scope='Silica-air full-vector magnetic Q1 FEM with outer PEC; finite domain and finite mesh, 3D Fourier mechanical Ritz p=18; both interface traces, no radiation Q or device certification.',rows=results),indent=2))
    if step==.05:
        x,z=np.meshgrid(np.linspace(-W/2-air,W/2+air,180),np.linspace(-H/2-air,H/2+air,160),indexing='ij'); E,ep=ss['field'](x.ravel(),z.ravel()); e=(ep*np.sum(abs(E)**2,axis=0)).reshape(x.shape); plt.figure(figsize=(6,4)); plt.pcolormesh(x,z,e/e.max(),shading='auto',cmap='magma'); plt.plot([-W/2,W/2,W/2,-W/2,-W/2],[-H/2,-H/2,H/2,H/2,-H/2],'w--',lw=1); plt.xlabel('Radial offset (µm)'); plt.ylabel('Axial coordinate (µm)'); plt.colorbar(label='Normalized electric energy density'); plt.gca().set_aspect('equal'); plt.tight_layout(); plt.savefig(P/'figures'/'r03_dielectric_field.pdf'); plt.close()

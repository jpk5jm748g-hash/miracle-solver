#!/usr/bin/env python3
"""Moving ECG electronic subspace on a radial grid, projected nuclear kinetic via cross-node overlaps.
Fixed axis, finite basis/grid; not a full continuum calculation."""
from ecg import *
from scipy.sparse import bmat,block_diag,eye,csc_matrix
from scipy.sparse.linalg import eigsh,splu
from scipy.optimize import minimize
AUFS=.024188843265857

def cross(p,q,R,S,par):
    A,b=params(p,R); C,d=params(q,S); A=A[:,None];b=b[:,None];C=C[None,:];d=d[None,:];out=0.
    for swap in (False,True):
        cc=C[...,::-1,::-1] if swap else C; dd=d[...,::-1] if swap else d
        for sign in (1,-1):out+=(1 if sign==1 else par)*prim(A,b,cc,sign*dd,R)[0]/4
    return out

def build(N,nb,k,return_parent=False):
    p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1)[:nb];q=p[raw(p,p,R0,-1,pairwise=True)[0]>1e-10];x=np.linspace(.7,3.5,N+2)[1:-1];dx=x[1]-x[0];K=1/(1836.15267343*dx**2)
    diag=[[],[]];off=[[],[]];Z=[];old=None
    for R in x:
        a,ce,_=ritz(p,R);b,co,_=ritz(q,R,-1);cs=[ce[:,:k],co[:,:k]]
        diag[0].append(csc_matrix(np.diag(a[:k]+2*K)));diag[1].append(csc_matrix(np.diag(b[:k]+2*K)))
        Z.append(csc_matrix(cs[0].T@raw(p,q,R,-1)[2]@cs[1]))
        if old is not None:
            for i,(pp,par) in enumerate(((p,1),(q,-1))):off[i].append(csc_matrix(-K*old[i].T@cross(pp,pp,R-dx,R,par)@cs[i]))
        old=cs
    def mat(i):
        B=[[None]*N for _ in range(N)]
        for j in range(N):
            B[j][j]=diag[i][j]
            if j+1<N:B[j][j+1]=off[i][j];B[j+1][j]=off[i][j].T
        return bmat(B,format='csc')
    A,B=mat(0),mat(1);D0=block_diag(Z,format='csc');ne=8;e,Q=eigsh(A,k=ne,which='SA',tol=1e-10);idx=e.argsort();e=e[idx];Q=Q[:,idx];o0=eigsh(B,k=1,which='SA',tol=1e-9,return_eigenvectors=False)[0]
    src=D0.T@Q; omega=(e[1]-e[0])/2;X=[];alp=[]
    for i in range(ne):
        for w in (0.,omega,-omega):
            z=e[i]+w;assert z<o0
            v=splu(B-z*eye(B.shape[0],format='csc')).solve(src[:,i]);X.append(v)
            if w==0:alp.append(v)
    P,s,_=la.svd(np.stack(X,axis=1),full_matrices=False);P=P[:,s>1e-9*s[0]];O=P.T@(B@P);o,U=la.eigh((O+O.T)/2);P=P@U;dip=Q.T@(D0@P);alpha=np.asarray(alp)@src;alpha+=alpha.T.copy()
    rH=B@P-P*o;re=D0@P-Q@dip;ro=src-P@dip.T
    result=dict(N=N,nb=nb,k=k,e=e,o=o,dip=dip,alpha=alpha,gE=re.T@re,gH=rH.T@rH,gO=ro.T@ro,gC=rH.T@ro,odd_floor=float(o0),even_residual=float(np.max(np.linalg.norm(A@Q-Q*e,axis=0))))
    if return_parent:return result,A,B,D0,Q,np.asarray([v.toarray() for v in Z])
    return result

def pulse(z,T,offset,chirp,dtfs,eff=False):
    F=.02;n=len(z['e']);E=z['e']-z['e'][0];gap=E[1]
    if eff:v,U=la.eigh(-.5*F*F*z['alpha'])
    else:
        E=np.r_[E,z['o']-z['e'][0]];d=np.zeros((len(E),len(E)));d[:n,n:]=z['dip'];d[n:,:n]=z['dip'].T;v,U=la.eigh(d)
    N=int(np.ceil(T/dtfs));dt=T/N/AUFS;ph=np.exp(-.5j*dt*E);psi=np.zeros(len(E),complex);psi[0]=1.;res=0.;peak=0.
    for j in range(N):
        t=(j+.5)/N;x=np.pi*t;phase=((gap+offset)*t+chirp*(t/2-np.sin(2*x)/(4*np.pi)))*T/AUFS
        f=np.sin(x)**2*(1+np.cos(phase)) if eff else np.sqrt(2)*F*np.sin(x)*np.cos(phase/2)
        if not eff:
            a=psi[:n];b=psi[n:];rr=(np.vdot(b,z['gH']@b)+f*f*(np.vdot(b,z['gE']@b)+np.vdot(a,z['gO']@a))+2*f*np.real(np.vdot(b,z['gC']@a))).real;res+=dt*np.sqrt(max(0.,rr));peak=max(peak,float(np.vdot(b,b).real))
        psi=ph*(U@(np.exp(-1j*dt*f*v)*(U.T@(ph*psi))))
    return dict(T_fs=float(T),offset_Eh=float(offset),chirp_Eh=float(chirp),dt_fs=T/N,target_probability=float(abs(psi[1])**2),ground_probability=float(abs(psi[0])**2),odd_final=float(sum(abs(psi[n:])**2)),sampled_peak_odd=peak,residual_integral_sample_estimate=res,norm_error=float(abs(np.vdot(psi,psi)-1)))

def main():
    rows=[];models=[];runs=[]
    for N,nb,k in [(80,64,3),(120,96,4),(160,128,5)]:
        z=build(N,nb,k);models.append(z);rows.append(dict(N=N,ECG=nb,local_channels_per_parity=k,even_gap_eV=float((z['e'][1]-z['e'][0])*EH),ground_Eh=float(z['e'][0]),odd_floor=z['odd_floor'],alpha01=float(z['alpha'][0,1]),even_residual=z['even_residual'],odd_response_rank=len(z['o'])));print(rows[-1],flush=True);(D/'v7_joint.json').write_text(json.dumps(dict(spectra=rows),indent=2))
    z=models[-1];F=.02;alpha=z['alpha'];T0=8*np.pi*AUFS/(F*F*abs(alpha[0,1]));ch=-.5*F*F*(alpha[1,1]-alpha[0,0]);print('initial',T0,ch,flush=True)
    def par(a):return (T0*a[0],abs(ch)*a[1],ch*a[2])
    opt=minimize(lambda a:1-pulse(z,*par(a),.15,True)['target_probability'],[1,0,1],method='Nelder-Mead',options={'maxiter':45,'xatol':.001,'fatol':1e-7});p0=par(opt.x);eff=pulse(z,*p0,.05,True);print('eff',eff,flush=True)
    # Recenter the resonance on each grid independently; test same optimized time/chirp.
    for z in models:
        for dt in (.04,.02):
            row=pulse(z,*p0,dt);row.update(N=z['N'],ECG=z['nb'],k=z['k']);runs.append(row);print('pulse',row,flush=True);(D/'v7_joint.json').write_text(json.dumps(dict(spectra=rows,effective=eff,runs=runs),indent=2))
if __name__=='__main__':main()

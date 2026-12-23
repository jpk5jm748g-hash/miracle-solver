"""Eight-nucleus coupled spin benchmark: one conformational switch, global CP depolarization, equal rates. Times us, B mT, h rad/us. Declared design inputs, not native protein fit."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[v]='4'
import numpy as np
from scipy.linalg import eigh
from scipy.constants import mu_0,hbar
from threadpoolctl import threadpool_limits
import r3_spin as r3
from pathlib import Path
import json,time
ROOT=Path(__file__).resolve().parent
GAM={'H':2*np.pi*.04257747892,'N':2*np.pi*.0030766}
def radical(rows,b,scale):
    h,S=r3.radical(rows); h=scale*h+r3.G*np.einsum('i,ijk->jk',b,S)
    dims=[2]+[int(2*r[1]+1) for r in rows]
    for j,row in enumerate(rows):
        O=np.einsum('i,ijk->jk',b,r3.spin(row[1])); h-=GAM[row[0][0]]*r3.embed(O,j+1,dims)
    return h,S

def make(rowsA,rowsB,b,scale,r_nm,J):
    A,Sa=radical(rowsA,b,scale); B,Sb=radical(rowsB,b,scale)
    da,db=len(A),len(B); d=da*db; Z=d//4
    na,nb=da//2,db//2;ia=np.arange(na)[:,None];ib=np.arange(nb)[None,:]
    plus=(ia*db+nb+ib).ravel();minus=((na+ia)*db+ib).ravel()
    h=np.kron(A,np.eye(db))+np.kron(np.eye(da),B)
    dd=mu_0/(4*np.pi)*(r3.g*r3.muB)**2/hbar/(r_nm*1e-9)**3*1e-6
    for i in range(3):h+=(J+dd*(1 if i!=2 else -2))*np.kron(Sa[i],Sb[i])
    return h,plus,minus,Z

def spec(rowsA,rowsB,b,scale,r_nm,J):
    h,plus,minus,Z=make(rowsA,rowsB,b,scale,r_nm,J);d=len(h);t=time.monotonic()
    herm=max(float(np.max(np.abs(h[i:i+64,:]-h[:,i:i+64].conj().T))) for i in range(0,d,64))
    e,U=eigh(h,overwrite_a=True,check_finite=False,driver='evd');del h
    W=(U[plus,:]-U[minus,:])/np.sqrt(2);P=W.conj().T@W;del W
    W=U[:,::max(1,d//32)];orth=float(np.max(np.abs(W.conj().T@W-np.eye(W.shape[1]))))
    print(f'spec d={d} scale={scale} J={J} r={r_nm} {time.monotonic()-t:.1f}s',flush=True)
    return e,U,P,Z,herm,orth

def run_pair(rowsA,rowsB,b):
    e,U,P,Z,h0,o0=spec(rowsA,rowsB,b,1,1.8,0)
    f,V,Q,Z1,h1,o1=spec(rowsA,rowsB,b,1.01,2.0,5.0);d=4*Z;assert Z==Z1
    w=e[:,None]-e[None,:];v=f[:,None]-f[None,:]
    delta=P/Z;delta[np.diag_indices(d)]-=1/d
    k=1.;rows=[];T=U.conj().T@V;del U,V
    for gamma in (0.,.2,1.):
        r=k+gamma;E=Q/(r-1j*v);E0=(T@E)@T.conj().T;del E
        for lam in (0.,1.):
            X=delta/(r+lam+1j*w);pre=float(np.vdot(P,X).real);post=float(np.vdot(E0,X).real)
            p=.25+k*(pre+lam*post);assert 0<=p<=1
            rows.append([gamma,lam,p,pre,post]);del X
        x=delta/(r+1j*w);pS=.25+k*np.vdot(P,x).real;pT=.75+k*(np.trace(x).real-np.vdot(P,x).real)
        assert abs(pS+pT-1)<1e-12;del x,E0
    return rows,dict(d=d,hermiticity=max(h0,h1),sampled_orthogonality=max(o0,o1))

def main():
    out=[];checks=[]
    with threadpool_limits(limits=4):
        for theta in (0,90):
            rows,chk=run_pair(r3.A,r3.B,.05*r3.direction(theta));checks.append(chk)
            out.extend([[theta,*r] for r in rows]);print(theta,rows,flush=True)
            np.savetxt(ROOT/'r4_full_spin.csv',out,delimiter=',',header='theta_deg,gamma_per_us,switch_rate_per_us,singlet_yield,pre_integral,post_integral',comments='')
    a=np.array(out)
    contrasts=[dict(gamma=g,switch_rate=l,signed_transverse_minus_parallel=float(a[6+i,3]-a[i,3])) for i,(g,l) in enumerate(a[:6,1:3])]
    info=dict(checks=checks,contrasts=contrasts,model=dict(k=1,initial_r_nm=1.8,final_r_nm=2,initial_J=0,final_J=5,hyperfine_scale_final=1.01,B_mT=.05,nuclear_zeeman=True,quadrupoles=False))
    (ROOT/'r4_full_spin.json').write_text(json.dumps(info,indent=2)+'\n');print(info,flush=True)
if __name__=='__main__':main()

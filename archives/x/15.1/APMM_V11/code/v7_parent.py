#!/usr/bin/env python3
"""Direct parent finite moving-ECG radial-grid propagation, Chebyshev H0 half-step.
Bessel tail diagnostics and time refinement, not a continuum proof."""
from v7_joint import *
from scipy.special import jv
from math import factorial
from time import monotonic

def cheb(A,dt):
    diag=A.diagonal();rad=np.asarray(abs(A).sum(axis=1)).ravel()-abs(diag);lo=min(diag-rad);hi=max(diag+rad);c=(lo+hi)/2;h=(hi-lo)/2; X=((A-c*eye(A.shape[0],format='csc'))/h).tocsr().astype(complex);v=abs(dt*h)
    k=0
    while True:
        k+=1
        tail=2*np.exp(v*v/4)*(v/2)**k/factorial(k)/(1-(v/2)/(k+1)) if k+1>v/2 else 1.
        if tail<1e-16:break
    coeff=np.array([(1 if j==0 else 2)*(-1j)**j*jv(j,dt*h) for j in range(k)])*np.exp(-1j*dt*c)
    def exp(a):
        p=a; q=X@a;b=coeff[0]*p+coeff[1]*q
        for i in range(2,k):p,q=q,2*(X@q)-p;b+=coeff[i]*q
        return b
    return exp,dict(order=k-1,tail_estimate=tail,scaled_argument=v)

def simulate(z,A,B,Q,Z,T,off,ch,dtfs):
    start=monotonic();N=z['N'];k=z['k'];steps=int(np.ceil(T/dtfs));dt=T/steps/AUFS;E0=z['e'][0];gap=z['e'][1]-E0
    # common energy phase removed, independent sparse parity blocks
    eprop,de=cheb(A-E0*eye(A.shape[0],format='csc'),dt/2);oprop,do=cheb(B-E0*eye(B.shape[0],format='csc'),dt/2)
    u,s,vh=np.linalg.svd(Z);ut=u.transpose(0,2,1);v=vh.transpose(0,2,1);a=Q[:,0].astype(complex);b=np.zeros_like(a);peak=0.
    def mv(U,x):return (U@x[:,:,None])[:,:,0]
    for j in range(steps):
        t=(j+.5)/steps;x=np.pi*t;phase=((gap+off)*t+ch*(t/2-np.sin(2*x)/(4*np.pi)))*T/AUFS;f=np.sqrt(2)*.02*np.sin(x)*np.cos(phase/2)
        ae=mv(ut,eprop(a).reshape(N,k));be=mv(vh,oprop(b).reshape(N,k));c=np.cos(dt*f*s);d=-1j*np.sin(dt*f*s)
        a=eprop(mv(u,c*ae+d*be).ravel());b=oprop(mv(v,d*ae+c*be).ravel())
        if j%100==0:peak=max(peak,float(np.vdot(b,b).real))
    return dict(N=N,nb=z['nb'],k=k,dimension=2*N*k,dt_fs=T/steps,T_fs=T,target_probability=float(abs(Q[:,1]@a)**2),ground_probability=float(abs(Q[:,0]@a)**2),odd_final=float(np.vdot(b,b).real),sampled_peak_odd=peak,norm_error=float(abs(np.vdot(a,a)+np.vdot(b,b)-1)),chebyshev_even=de,chebyshev_odd=do,elapsed_s=monotonic()-start)

if __name__=='__main__':
    p=json.loads((D/'v7_joint.json').read_text())['effective'];T,off,ch=[p[key] for key in ('T_fs','offset_Eh','chirp_Eh')];rows=[]
    for N,nb,k,ds in [(80,64,3,[.04,.02]),(160,128,5,[.04,.02])]:
        z,A,B,_,Q,Z=build(N,nb,k,True)
        for dt in ds:
            row=simulate(z,A,B,Q,Z,T,off,ch,dt);rows.append(row);print(row,flush=True);(D/'v7_parent.json').write_text(json.dumps(rows,indent=2))

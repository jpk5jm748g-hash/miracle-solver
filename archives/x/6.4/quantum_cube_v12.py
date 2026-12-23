"""Vectorized exact Gauss-basis construction and sparse midpoint propagation.
Same dimensionless Hamiltonian as V11, no external solver. Float diagnostics.
"""
import json, time, sys, platform
import numpy as np
import scipy
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
from quantum_cube_v11 import xyz, nv, ne, edges, axis, D, bg, stag, tr, ch, inv, faces, ce,mass,hop,mag,T,amp,P
from itertools import combinations,product

def build(R):
    base=2*R+3 # enough for one-step exterior states too
    power=base**np.arange(ne,dtype=np.int64); unit=base**ne
    assert unit*256 < 2**63
    vals=np.array(list(product(range(-R,R+1),repeat=len(ch))),dtype=np.int16)
    states=[]
    for occ in combinations(range(nv),nv//2):
        n=np.zeros(nv,dtype=np.int64); n[list(occ)]=1; mask=sum(1<<i for i in occ)
        ls=(n[1:]-bg[1:]-vals@D[1:,ch].T)@inv.T
        good=np.max(abs(ls),axis=1)<=R
        e=np.zeros((good.sum(),ne),dtype=np.int16); e[:,ch]=vals[good];e[:,tr]=ls[good]
        states.append((e+R+1)@power+mask*unit)
    keys=np.sort(np.concatenate(states)); del states
    assert np.all(np.diff(keys)>0)
    masks=keys//unit; ee=((keys[:,None]//power)%base-R-1).astype(np.int16)
    occ=((masks[:,None]>>np.arange(nv))&1).astype(np.int16); assert not np.any(ee@D.T-occ+bg)
    n=len(keys); initial=np.searchsorted(keys,int(bg@(2**np.arange(nv)))*unit+(R+1)*sum(power))
    diag=ce*(ee.astype(np.int32)**2).sum(1)+mass*(occ@stag);lin=2*ce*ee[:,np.array(axis)==0].sum(1);quad=ce*sum(a==0 for a in axis)
    rr=[];cc=[];vv=[];er=[];ec=[];ev=[]
    def add(ids,target,c):
        jj=np.searchsorted(keys,target); safe=np.minimum(jj,n-1); good=(jj<n)&(keys[safe]==target)
        rr.append(jj[good].astype(np.int32));cc.append(ids[good].astype(np.int32));vv.append(c[good]);er.append(target[~good]);ec.append(ids[~good].astype(np.int32));ev.append(c[~good])
    for l,(i,j) in enumerate(edges):
        ids=np.flatnonzero(occ[:,i]!=occ[:,j]); mask=masks[ids]; move=2*occ[ids,j].astype(np.int64)-1
        par=np.sum(occ[ids,min(i,j)+1:max(i,j)],axis=1)%2
        target=(mask^((1<<i)|(1<<j)))*unit+(keys[ids]%unit)+move*power[l]
        add(ids,target,-hop*(1-2*par))
    ids=np.arange(n,dtype=np.int32)
    for f in faces:
        for s in [-1,1]:add(ids,keys+s*int(f@power),np.full(n,-mag))
    V=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(n,n)).tocsr(); del rr,cc,vv
    assert (V-V.T).nnz==0
    ext,ix=np.unique(np.concatenate(er),return_inverse=True);B=coo_matrix((np.concatenate(ev),(ix,np.concatenate(ec))),shape=(len(ext),n)).tocsr();del er,ec,ev
    return keys,initial,diag,lin,quad,V,B,occ,ee,masks,unit

def run(R,steps):
    t0=time.time();keys,i,base,lin,quad,V,B,occ,ee,masks,unit=build(R);n=len(keys)
    print('built',R,n,V.nnz,B.nnz,'sec',time.time()-t0,flush=True)
    psi=np.zeros(n,complex);psi[i]=1; dt=T/steps
    def a(t):return amp*np.sin(np.pi*t/T)**2
    def H(t):
        z=a(t);return V+diags(base+lin*z+quad*z*z)
    def energy(t):return float(np.vdot(psi,H(t)@psi).real)
    e0=energy(0);prev=e0;wp=wn=0;prevleak=float(np.linalg.norm(B@psi));leakint=0;norm=0;prevpower=0;work=0; trace=[]
    for k in range(steps):
        mid=H((k+.5)*dt);psi=expm_multiply((-1j*dt)*mid,psi,traceA=-1j*dt*mid.diagonal().sum());t=(k+1)*dt
        en=energy(t);de=en-prev;wp+=max(de,0);wn+=max(-de,0);prev=en
        leak=float(np.linalg.norm(B@psi));leakint+=dt*(leak+prevleak)/2;prevleak=leak
        norm=max(norm,abs(np.vdot(psi,psi).real-1));p=abs(psi)**2
        power=(amp*np.pi/T*np.sin(2*np.pi*t/T))*float(p@(lin+2*quad*a(t)));work+=dt*(power+prevpower)/2;prevpower=power
        trace.append([t,en,leak,float(p@occ[:,bg==0].sum(1))])
        if (k+1)%max(1,steps//4)==0:print('step',R,k+1,steps,'sec',time.time()-t0,flush=True)
    p=abs(psi)**2; mat=occ[:,bg==0].sum(1);elec=ce*(ee.astype(np.int32)**2).sum(1)
    _,r=np.unique(masks,return_inverse=True);_,c=np.unique(keys%unit,return_inverse=True);X=coo_matrix((psi,(r,c))).tocsr();rho=(X@X.getH()).toarray()
    result=dict(R=R,steps=steps,dimension=n,gauss_max=0,energy_change=prev-e0,positive_partition_work=wp,negative_partition_work=wn,work_quadrature=work,work_error=abs(work-(prev-e0)),excitation=float(p@mat),electric_energy=float(p@elec),matter_purity=float(np.trace(rho@rho).real),flux_leakage_integral_trapezoid=leakint,peak_norm_error=norm,nnz=V.nnz,exterior_nnz=B.nnz,seconds=time.time()-t0)
    np.savetxt(P/f'cube_trace_v12_R{R}_N{steps}.csv',trace,delimiter=',',header='time,energy,leakage_norm,matter_excitation',comments='')
    print(json.dumps(result),flush=True);return result

if __name__=='__main__':
    rows=[]
    for v in sys.argv[1:] or ['2:120','3:60','3:120']:
        R,N=map(int,v.split(':'));rows.append(run(R,N));(P/'quantum_cube_v12.json').write_text(json.dumps(dict(rows=rows,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),indent=2)+'\n')

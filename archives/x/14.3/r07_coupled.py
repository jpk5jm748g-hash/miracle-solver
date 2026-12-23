"""Spatial nonlocal fluorescence with ideal image relay and finite-volume heat.
No measured inputs. Pump uses exact per-cell scalar attenuation from R03.
"""
import math,json,time,sys,platform
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.linalg import solve,lu_factor,lu_solve
from scipy.optimize import brentq
from scipy.fft import dctn,idctn
import scipy
import r03_solver as r
import r07_transport as tr
q,z=tr.q,tr.z; f=r.Ef/r.Ep; C=.012; P=20.; xi=.0002; extra=xi*P
ret=math.sqrt((1-C)*(1-r.M))

def certificate(counts,escape,N,v):
    scale=10**12; vnum=np.rint(v*scale).astype(np.int64); assert np.max(abs(vnum))<=scale
    # counts sum N and scale*N fits signed int64; final products use Python integers.
    dots=counts.T.astype(np.int64)@vnum
    den=100000*N*scale
    rnum=max(abs(int(vi)*100000*N-99900*int(ei)*scale-98901*int(di)) for vi,ei,di in zip(vnum,escape,dots))
    gam=F(98901*int(counts.sum(0).max()),100000*N)
    residual=F(rnum,den); err=residual/(1-gam)
    return dict(exact_residual=str(residual),gamma=str(gam),exact_error_bound=str(err),error_bound=float(err),v_min_lower=float(F(int(vnum.min()),scale)-err),v_max_upper=float(F(int(vnum.max()),scale)+err))

class Model:
    def __init__(self,file):
        a=np.load(file);self.shape=tuple(int(x) for x in a['shape']);self.nc=math.prod(self.shape);self.N=int(a['N']);self.alpha=float(a['alpha']);self.K=a['counts']/self.N;self.e=a['escapes']/self.N;self.lu=lu_factor(np.eye(self.nc)-q*z*self.K);self.v=solve(np.eye(self.nc)-q*z*self.K.T,q*self.e);self.cert=certificate(a['counts'],a['escapes'],self.N,self.v)
        dx,dy,dz=tr.L/np.array(self.shape);self.area=dx*dy;self.dz=dz;self.faces=np.zeros(self.shape);self.faces[0,:,:]+=dy*dz;self.faces[-1,:,:]+=dy*dz;self.faces[:,0,:]+=dx*dz;self.faces[:,-1,:]+=dx*dz;self.faces[:,:,0]+=dx*dy;self.faces[:,:,-1]+=dx*dy;self.S=self.faces.sum();self.eig=r.KAP*dx*dy*dz*sum(4*np.sin(np.pi*np.arange(n)/(2*n)).reshape(tuple(n if i==j else 1 for i in range(3)))**2/d**2 for j,(n,d) in enumerate(zip(self.shape,(dx,dy,dz))));self.safeeig=self.eig.copy();self.safeeig[0,0,0]=1
        self.drive=math.sqrt(C*P/(self.shape[0]*self.shape[1]))
    def pump(self,T):
        def run(x,ledger=False):
            J=x*x/self.area;rs=[];bs=[]
            for j in range(self.shape[2]):
                J,R,B=r.propagate(J,T[:,:,j],self.dz)
                if ledger:rs.append(R*self.area);bs.append(B*self.area)
            if ledger:return J*self.area,np.stack(rs,2),np.stack(bs,2)
            return J*self.area
        # Positive scalar amplitude per transverse cell in ideal image plane.
        low=np.zeros(self.shape[:2]);hi=np.full_like(low,self.drive/(1-ret))
        for _ in range(38):
            mid=(low+hi)/2;res=mid-ret*np.sqrt(run(mid))-self.drive;low=np.where(res<0,mid,low);hi=np.where(res>=0,mid,hi)
        x=(low+hi)/2;J,R,B=run(x,True); refl=(math.sqrt(1-C)*math.sqrt(P/x.size)-math.sqrt(C*(1-r.M))*np.sqrt(J))**2;mirror=r.M*J.sum();resid=np.max(abs(x-ret*np.sqrt(J)-self.drive));return R,B,dict(circulation_W=float((x*x).sum()),reflected_W=float(refl.sum()),mirror_W=float(mirror),optical_amp_residual=float(resid),pump_ledger_W=float(abs(P-R.sum()-B.sum()-mirror-refl.sum())))
    def heat(self,T,nonlocal_=True):
        R,B,lg=self.pump(T);rr=R.ravel();exc=lu_solve(self.lu,rr);absorb=self.K@exc;esc=q*f*self.e@exc
        # Energy units: exc is Ep times excitation rate; q*f times exc is emitted W.
        cool=(q*f*(exc-absorb)-rr).reshape(self.shape)
        if not nonlocal_:cool=((f*self.v-1)*rr).reshape(self.shape)
        H=self.faces*((r.load+extra+xi*esc)/self.S+r.G/self.S*(r.Th-T)+r.eps*r.sigma*(r.Th**4-T**4));res=H+B-cool
        lg.update(active_W=float(R.sum()),background_W=float(B.sum()),escape_fluorescence_W=float(esc),effective_eta=float(esc/(f*R.sum())),net_W=float(-res.sum()),heat_W=float(H.sum()),fluorescence_ledger_W=float(abs(cool.sum()-(esc-R.sum()))),renewal_resid_W=float(np.linalg.norm(exc-rr-q*z*absorb,1)),nonlocal_delta_max_cell_W=float(np.max(abs(q*f*(exc-absorb)-rr-(f*self.v-1)*rr))))
        return res,lg,R,cool
    def equilibrium(self,nonlocal_=True):
        dev=np.zeros(self.shape);hist=[]
        for it in range(30):
            tm=brentq(lambda t:self.heat(t+dev,nonlocal_)[1]['net_W'],70,150,xtol=1e-10)
            src,lg,R,cool=self.heat(tm+dev,nonlocal_);rhs=dctn(src,type=2,norm='ortho');rhs[0,0,0]=0;dn=idctn(rhs/self.safeeig,type=2,norm='ortho');err=float(np.max(abs(dn-dev)));hist.append(err);dev=.3*dev+.7*dn
            if err<2e-9:break
        T=tm+dev;src,lg,R,cool=self.heat(T,nonlocal_);res=src-idctn(dctn(T,type=2,norm='ortho')*self.eig,type=2,norm='ortho');lg.update(mean_K=float(T.mean()),min_K=float(T.min()),max_K=float(T.max()),res_max_W=float(np.max(abs(res))),iterations=it+1,history_K=hist,local_equivalent=not nonlocal_);return lg,T,R,cool

def main():
    rows=[];cas=[]
    for file in sorted(Path('.').glob('r07_kernel_*.npz')):
        start=time.time();m=Model(file);a,T,R,Q=m.equilibrium();b,Tl,_,_=m.equilibrium(False)
        row=dict(file=str(file),shape=m.shape,alpha=m.alpha,certificate=m.cert,nonlocal_result=a,local_equivalent=b,max_temperature_difference_K=float(np.max(abs(T-Tl))),seconds=time.time()-start)
        for temp in [80.,100.]:
            _,lg,rr,_=m.heat(np.full(m.shape,temp));row['at'+str(int(temp))]=lg
            if m.shape[0]==12 and m.alpha==1 or m.shape[0]==6 and m.alpha in [10.,50.]:
                stat=tr.cascade(m.shape,rr.ravel(),m.alpha,500000,7100+int(temp)+int(m.alpha));lo,hi=stat['CP95'];base=m.heat(np.full(m.shape,temp))[1];# H includes xi*F; remove to apply fresh escape prediction
                H0=base['heat_W']-xi*base['escape_fluorescence_W'];stat['net_W_CP95']=[(1-xi)*f*base['active_W']*u-base['active_W']-base['background_W']-H0 for u in [lo,hi]];stat.update(alpha=m.alpha,T_K=temp,shape=m.shape);cas.append(stat);print('cascade',stat,flush=True)
        np.savez_compressed(str(file).replace('kernel','field'),T=T,T_local=Tl,R=R,Q=Q);rows.append(row);print('coupled',row,flush=True)
    out=dict(rows=rows,cascades=cas,environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),scope='synthetic isotropic geometric fluorescence, ideal no-diffraction relay and finite volume heat')
    Path('r07_coupled.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()

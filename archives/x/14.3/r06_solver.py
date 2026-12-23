"""R06 numerical examples, no measurements. Actual scalar ray/FFT finite-volume recalculation."""
import json,math,time,platform,sys
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.fft import dctn,idctn
import r03_solver as r
import r05_solver as s
import r05_coupled as c
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
A=s.A**2; ret=math.sqrt((1-s.C)*(1-r.M)); drive=math.sqrt(s.C*s.PIN); q=.999

def eta(e,z):return q*e/(1-q*(1-e)*z)
def gc(e,z,xi):return (1-xi)*eta(e,z)*r.Ef/r.Ep-1

def uniform(T,e,z,xi):
    g=gc(e,z,xi)
    x=brentq(lambda x:x-ret*math.sqrt(float(r.propagate(x*x/A,T,r.L)[0])*A)-drive,0,100,xtol=1e-12)
    J,R,B=r.propagate(x*x/A,T,r.L); J,R,B=float(J)*A,float(R)*A,float(B)*A
    reflection=(math.sqrt(1-s.C)*math.sqrt(s.PIN)-math.sqrt(s.C)*math.sqrt((1-r.M)*J))**2
    F=eta(e,z)*r.Ef/r.Ep*R; M=r.M*J; H=r.loads(T,s.A)+xi*s.PIN
    # Return fraction of escaped fluorescence, and conservative external pump-return heat cap.
    Q=(1-xi)*F-R-B-H
    return dict(T_K=T,e=e,z=z,return_fraction=xi,eta_ext=eta(e,z),x_sqrtW=x,circulation_W=x*x,active_W=R,background_W=B,fluorescence_W=F,mirror_W=M,reflected_W=reflection,net_W=Q,heat_upper_W=H,pump_ledger_residual_W=abs(s.PIN-R-B-M-reflection),ledger_scope='ideal uniform image relay, no internal diffraction, fixed warm pump return budget xi*20')

def wave_case(e,z,xi):
    # Local homogeneous renewal, no spatial redistribution of fluorescence heating.
    oldg,oldload=r.GOPT,r.load
    try:
        r.GOPT=gc(e,z,xi);r.load=oldload+xi*s.PIN
        root=brentq(lambda t:s.cavity(c.N,t)[0]['net_W'],72,120,xtol=1e-7)
        _,E,_,_=s.cavity(c.N,root);_,T=c.thermal(E,root); hist=[]
        for j in range(20):
            E,it=c.optical(E,T);_,Tn=c.thermal(E,float(T.mean()));err=float(np.max(abs(Tn-T)));hist.append(dict(i=j+1,delta_K=err,Tmean_K=float(Tn.mean()),optical_iterations=it));T=Tn
            if err<1e-7:break
        out,R,B=c.screen(E,T,True);warm=c.phase*math.sqrt(1-r.M)*c.U(out);refl=math.sqrt(1-s.C)*math.sqrt(s.PIN)*c.g-math.sqrt(s.C)*warm
        faces=np.zeros_like(T);faces[0,:,:]+=c.dx*c.dz;faces[-1,:,:]+=c.dx*c.dz;faces[:,0,:]+=c.dx*c.dz;faces[:,-1,:]+=c.dx*c.dz;faces[:,:,0]+=c.dx*c.dx;faces[:,:,-1]+=c.dx*c.dx;S=faces.sum();heat=faces*(r.load/S+r.G/S*(r.Th-T)+r.eps*r.sigma*(r.Th**4-T**4));n,nz=c.n,c.nz; eig=r.KAP*c.V*(4*np.sin(np.pi*np.arange(n)/(2*n))[:,None,None]**2/c.dx**2+4*np.sin(np.pi*np.arange(n)/(2*n))[None,:,None]**2/c.dx**2+4*np.sin(np.pi*np.arange(nz)/(2*nz))[None,None,:]**2/c.dz**2)
        res=heat-r.GOPT*R+B-idctn(dctn(T,type=2,norm='ortho')*eig,type=2,norm='ortho');a,b=float(R.sum()),float(B.sum());cl=c.power(E)-c.power(E[c.ix]);m=r.M*c.power(out);rf=c.power(refl);pl=abs(s.PIN-a-b-cl-m-rf);opt=math.sqrt(c.power(c.F(E,T)-E));assert pl<1e-5 and opt<1e-7 and np.max(abs(res))<1e-9
        name=f'r06_field_e{int(e*100)}_z{int(z*100)}.npz';np.savez_compressed(name,E=E,T=T)
        return dict(e=e,z=z,xi=xi,eta_ext=eta(e,z),isothermal_K=root,mean_K=float(T.mean()),min_K=float(T.min()),max_K=float(T.max()),power_W=c.power(E),active_W=a,background_W=b,clip_W=cl,mirror_W=m,reflected_W=rf,heat_W=float(heat.sum()),pump_ledger_residual_W=pl,optical_residual_sqrtW=opt,thermal_residual_W=float(np.max(abs(res))),history=hist,field=name,scope='rectangular scalar FFT ring with local fluorescence closure; e=.89 sensitivity only, not specular rectangular feasibility')
    finally:r.GOPT,r.load=oldg,oldload

def main():
    cases=[(.90,1.,0),(.89,.99,.0002),(.80,.99,.0002),(.89,.95,.0002)];rows=[]
    for e,z,xi in cases:
        t=brentq(lambda t:uniform(t,e,z,xi)['net_W'],70,140,xtol=1e-10);row=uniform(t,e,z,xi);rows.append(row);print('uniform',row,flush=True)
    # Robust cooling requirements at the previous R05 fixed-field benchmarks.
    req=[]
    for row in json.loads(Path('r05_modes.json').read_text()):
        if row['N']==256 or row['T_K']==100:
            a,b,H=row['active_W'],row['background_W'],row['heat_W'];xi=.0002; y=(1+(b+H+xi*20)/a)/((1-xi)*r.Ef/r.Ep)
            for e in [.8,.89,.9]:
                z=(1-q*e/y)/(q*(1-e));req.append(dict(T_K=row['T_K'],e=e,required_eta=y,required_recycle_strict_lower=max(0,z)))
    wave=[]
    for e,z,xi in [(.80,.99,.0002),(.89,.99,.0002)]:
        w=wave_case(e,z,xi);wave.append(w);print('coupled',w,flush=True)
    results=dict(environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),uniform=rows,required_recycling=req,wave=wave)
    Path('r06_results.json').write_text(json.dumps(results,indent=2)+'\n')
    fig,ax=plt.subplots(figsize=(6.5,3.8));ts=np.linspace(74,100,101)
    for e,z,xi in cases:ax.plot(ts,[1000*uniform(t,e,z,xi)['net_W'] for t in ts],label=f'e={e:.2f}, z={z:.2f}, return={xi*100:.02f}%')
    ax.axhline(0,color='black',lw=.7);ax.set(xlabel='Temperature (K)',ylabel='Conservative net cooling (mW)');ax.legend(fontsize=8);ax.grid(alpha=.2);fig.tight_layout();fig.savefig('r06_cooling.pdf');plt.close(fig)
if __name__=='__main__':main()

"""R2 reproducible, scoped numerical benchmarks; not a predictive full-device NEGF."""
import json,itertools
import numpy as np
from scipy.constants import hbar,h,c,e,m_e,epsilon_0,k as kB,mu_0
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq,linear_sum_assignment
from scipy.special import roots_laguerre,expit
from scipy.integrate import trapezoid
from numpy.polynomial import Polynomial as Poly
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import qcl as r
D=r.D; F=r.F; C=hbar*hbar/(2*m_e*e*1e-18)

def spectrum(th,field,mw,mb,offset,n,phi=None):
    L=sum(th); dz=L/n; z=(np.arange(3*n)+.5)*dz-1.5*L
    b=np.searchsorted(np.cumsum(th),(z+L/2)%L)%2==0
    m=np.where(b,mb,mw); V=offset*b-field*z
    if phi is not None: V=V-np.tile(phi,3)
    off=-C*2/(m[:-1]+m[1:])/dz**2; diag=V+np.r_[2*C/m[0]/dz**2,-off]+np.r_[-off,2*C/m[-1]/dz**2]
    E,v=eigh_tridiagonal(diag,off,select='v',select_range=(-.5,.8))
    return z,V,E,v,b,dz

def pairs(B,lo,hi):
    z,V,E,v,b,dz=B;n=len(z)//3; loc=(v[n:2*n]**2).sum(axis=0); out=[]
    for u in np.flatnonzero(loc>.55):
      for l in np.flatnonzero(loc>.55):
        g=E[u]-E[l]
        if lo<g<hi:out.append((float(abs(np.dot(v[:,u]*z,v[:,l]))),int(u),int(l),float(g)))
    return sorted(out,reverse=True)

def hartree(th,field,mw,mb,offset,eps,ns,lo,hi,n):
    B=spectrum(th,field,mw,mb,offset,n); pair=pairs(B,lo,hi)[0]; _,u,l,_=pair
    z,V,E,v,b,dz=B;prev=v[:,[u,l]]; donor=(~b[n:2*n]).astype(float);donor/=donor.sum();phi=np.zeros(n)
    q=2*np.pi*np.fft.fftfreq(n,dz*1e-9); symbol=4*np.sin(q*dz*1e-9/2)**2/(dz*1e-9)**2
    for it in range(400):
      B=spectrum(th,field,mw,mb,offset,n,phi);z,V,E,v,b,dz=B
      rows,ids=linear_sum_assignment(-abs(prev.T@v)**2);chosen=ids[np.argsort(rows)];psi=v[:,chosen];overlap=float(np.min(abs((prev*psi).sum(axis=0))))
      ne=((psi**2)@np.array([.6,.4])).reshape(3,n).sum(axis=0);charge=e*ns*(donor-ne)/(dz*1e-9)
      ff=np.fft.fft(charge);out=np.zeros(n,complex);out[1:]=ff[1:]/(epsilon_0*eps*symbol[1:]);nxt=np.fft.ifft(out).real
      err=float(np.max(abs(nxt-phi)));prev=psi
      if err<1e-10:break
      phi=.8*phi+.2*nxt
    rr=epsilon_0*eps*np.fft.ifft(symbol*np.fft.fft(phi)).real-charge
    return dict(iterations=it+1,converged=err<1e-10,res_V=err,poisson_res_rel=float(np.linalg.norm(rr)/max(np.linalg.norm(charge),1e-30)),neutral_rel=float(abs(charge.sum())/np.sum(abs(charge))),gap_eV=float(E[chosen[0]]-E[chosen[1]]),dip_nm=float(abs(np.dot(psi[:,0]*z,psi[:,1]))),phi_pp_mV=float(np.ptp(phi)*1000),overlap=overlap,ns_m2=ns,dz_nm=dz,initial_gap_eV=pair[3]),(B,chosen,phi,donor,ne)

def lo_thermal(psi1,psi2,dz,gap,T,mass,Elo,epss,epsi,nquad=64,pad=16):
    f=psi1*psi2;n=2**int(np.ceil(np.log2(len(f)*pad)));q=2*np.pi*np.fft.fftshift(np.fft.fftfreq(n,dz*1e-9));ff=abs(np.fft.fftshift(np.fft.fft(f,n)))**2
    x,w=roots_laguerre(nquad);kb=kB*T/e;nb=1/np.expm1(Elo/kb);pref=mass*m_e*(e*e*Elo*e/(2*epsilon_0)*(1/epsi-1/epss))/(2*np.pi*hbar**3)*1e-12
    def term(g,sign):
      d=g-sign*Elo;emin=max(0.,-d);ei=emin+kb*x;ef=ei+d
      ki=np.sqrt(2*mass*m_e*e*ei)/hbar;kf=np.sqrt(2*mass*m_e*e*np.maximum(ef,0))/hbar
      den=np.sqrt((q[None,:]**2+(ki-kf)[:,None]**2)*(q[None,:]**2+(ki+kf)[:,None]**2))
      val=trapezoid(ff[None,:]/den,q,axis=1)
      return float(pref*np.dot(w,val)*np.exp(-emin/kb)*(nb+(sign==1)))
    return [term(gap,1),term(gap,-1),term(-gap,1),term(-gap,-1)]

def slab(lam,d,ncore,nclad,loss_core=2.,loss_clad=5.):
    k0=2*np.pi/lam;a=d/2;V=k0*a*np.sqrt(ncore*ncore-nclad*nclad);ratio=ncore*ncore/nclad**2
    u=brentq(lambda u:u*np.tan(u)-ratio*np.sqrt(max(0,V*V-u*u)),1e-13,min(V,np.pi/2)*(1-1e-12));w=np.sqrt(V*V-u*u);beta=np.sqrt((ncore*k0)**2-(u/a)**2)
    ic=a*(1+np.sin(2*u)/(2*u));io=a*np.cos(u)**2/w;dic=(u/a)**2*a*(1-np.sin(2*u)/(2*u));dio=(w/a)**2*io;den=beta*(ic/ncore**2+io/nclad**2)
    gc=(beta**2*ic+dic)/(k0*ncore**3*den);go=(beta**2*io+dio)/(k0*nclad**3*den);gz=beta**2*ic/(k0*ncore**3*den)
    return dict(neff=beta/k0,core_power_fraction=(ic/ncore**2)/(ic/ncore**2+io/nclad**2),gain_z_overlap=gz,loss_core_factor=gc,loss_clad_factor=go,alpha_pert_cm=gc*loss_core+go*loss_clad,disp_res=abs(u*np.tan(u)-ratio*w))

def negf(ngrid):
    H0=np.array([[.025,.012,0],[.012,0,.009],[0,.009,-.025]]);K=np.array([[.025,.008,.004],[.008,.025,.008],[.004,.008,.025]])
    gamma=np.array([.012,.004,.012]);E=np.linspace(-1,1,ngrid);fL=expit((.12-E)*e/(kB*300));fR=expit((-.12-E)*e/(kB*300));n0=np.full(3,.5);n=n0.copy();eye=np.eye(3)
    for it in range(300):
      H=H0+np.diag(K@(n-n0));G=np.linalg.inv(E[:,None,None]*eye-H+1j*np.diag(gamma)/2);tr=abs(G)**2*gamma[None,:,None]*gamma[None,None,:]
      fp=(tr[:,1,0]*fL+tr[:,1,2]*fR)/(tr[:,1,0]+tr[:,1,2]);fs=np.stack([fL,fp,fR],axis=1)
      rho=trapezoid(np.einsum('eij,ej,ekj->eik',G,gamma*fs,G.conj()),E,axis=0)/(2*np.pi);new=rho.diagonal().real;err=np.max(abs(new-n))
      if err<1e-11:break
      n=.7*n+.3*new
    flux=np.sum(tr*(fs[:,:,None]-fs[:,None,:]),axis=2);cur=e*e/h*trapezoid(flux,E,axis=0)
    spec=1j*(G-G.conj().transpose(0,2,1));spec2=np.einsum('eij,j,ekj->eik',G,gamma,G.conj())
    return dict(iterations=it+1,density_res=float(err),occupations=new.tolist(),min_rho_eig=float(np.linalg.eigvalsh(rho).min()),currents_A=cur.tolist(),current_sum_A=float(cur.sum()),probe_flux_max=float(abs(flux[:,1]).max()),spectral_identity_max=float(abs(spec-spec2).max()),grid=ngrid,energy_window_eV=[-1,1])

def poly_opt(pp):
    gap,Q,sigma,a=pp;s=Poly([0,1]);A,b,k,rr=r.rates(300,gap,Q,a);rows=[]
    for N,ns,Om in itertools.product([20,30,40,50,60],[1,2,3,4,5],[.3,.6,1.,1.5,2.]):
      invW=Poly([r.PHI+(rr+A)/2,.5])/(2*Om*Om);U=A+s;B=b+s;wi=k+U*k*invW+B;wu=B+rr*B*invW+k;wl=rr*U*invW+U+rr;Z=wi+wu+wl;dn=wu-wl;jn=k*wl-rr*wi
      Cg=.75*(1-np.exp(-N/18))*sigma*ns*1e15/(r.L*1e-9)/100;amn=Cg*dn-r.AI*Z;II=e*ns*1e15*1e12*r.AREA
      num=N*gap*s*amn*Z;den=Cg*jn*((N*r.FIELD*r.L+r.VC)*Z+r.RS*II*jn);crit=num.deriv()*den-num*den.deriv();jlim=e*ns*1e15*1e12/1e7
      roots=[0.]
      for p in [crit,amn-Z,amn-20*Z,jlim*jn-5*Z,dn,jn]:roots.extend(float(x.real) for x in p.roots() if abs(x.imag)<1e-7*(1+abs(x.real)) and x.real>=0)
      for x in roots:
        am=amn(x)/Z(x);J=jlim*jn(x)/Z(x)
        if 1-1e-8<=am<=20+1e-8 and J<=5+1e-8 and jn(x)>0 and dn(x)>0:
          out=r.op(300,N,float(am),ns,Om,pp);out['s_poly']=x;out['eta_poly']=float(num(x)/den(x));out['poly_match']=abs(out['eta']-out['eta_poly']);rows.append(out)
    rows.sort(key=lambda x:x['eta'],reverse=True);return rows

def photon_heat(T,s,N,am,ns,Om,pp,cth):
    gap,Q,sigma,a=pp;G=.75*(1-np.exp(-N/18));n=ns*1e15;vg=c/r.NG;al=(r.AI+am)*100;p,j,_,_=r.pop(s,Om,T,gap,Q,a);I=e*n*j*1e12*r.AREA;Pin=I*(N*r.FIELD*r.L+r.VC+r.RS*I)
    ds=vg*(G*sigma*n*(p[1]-p[2])/(r.L*1e-9)-al)*s;Eph=gap*e*r.AREA*N*r.L*1e-9*1e12/(vg*G*sigma);P=Eph*vg*am*100*s
    return np.array([ds,(Pin-P-Eph*ds-(T-r.TS)/r.RTH)/cth])

def main():
    B=r.bands(.025,3);pp=r.params(B);gap,Q,sigma,a=pp;results={};cases=[]
    for n in [round(r.L/.1),round(r.L/.05),round(r.L/.025)]:
      res,pack=hartree(r.TH,r.FIELD,r.MW,r.MB,r.OFFSET,r.ES,1e15,.24,.29,n);cases.append(res)
    results['midIR_hartree']=cases;BB,ids,phi,don,ne=pack;z,V,E,v,b,dz=BB
    np.savez_compressed(D/'r2_hartree.npz',z_nm=z,V_eV=V,phi_V=phi,donor_cell=don,electron_cell=ne,states=v[:,ids],E_eV=E[ids]);print('Hartree',cases,flush=True)
    th=np.array([2.88,7.45,1.76,15.]);thscan=[]
    for field in np.linspace(.0018,.0035,35):
      BT=spectrum(th,field,.067,.096,.28,round(sum(th)/.05));ps=pairs(BT,.010,.023)
      if ps:
        dip,u,l,g=ps[0];thscan.append(dict(field_Vnm=float(field),dip_nm=dip,gap_eV=g,f_THz=g*e/h/1e12,u=u,l=l))
    pick=min(thscan,key=lambda x:abs(x['f_THz']-4));field=pick['field_Vnm'];thres=[]
    for dx in [.1,.05,.025]:
      z0=spectrum(th,field,.067,.096,.28,round(sum(th)/dx));p=pairs(z0,.010,.023)[0];thres.append(dict(dx_nm=z0[5],gap_eV=p[3],dip_nm=p[0],f_THz=p[3]*e/h/1e12))
    tH,tpack=hartree(th,field,.067,.096,.28,12.9,4.5e14,.010,.023,round(sum(th)/.05));results['THz']={'scan_count':len(thscan),'nominal':pick,'convergence':thres,'hartree':tH,'period_nm':float(sum(th)),'sheet_doping_m2':4.5e14,'voltage_fraction':thres[-1]['gap_eV']/(field*sum(th))};r.table(D/'r2_thz_scan.csv',thscan);BT,ti,tphi,td,tn=tpack;zt,Vt,Et,vt,bt,dzt=BT;print('THz',results['THz'],flush=True)
    los=[]
    for tag,ps1,ps2,dx,g,m,elo,es,ei,temps in [('midIR',B['v'][:,B['u']],B['v'][:,B['l']],B['dx'],gap,.043,.034,13.9,11.6,[100,200,300,400]),('THz',vt[:,ti[0]],vt[:,ti[1]],dzt,tH['gap_eV'],.067,.036,12.9,10.9,[77,150,200,261,300])]:
      for T in temps:
        y=lo_thermal(ps1,ps2,dx,g,T,m,elo,es,ei);yy=lo_thermal(ps1,ps2,dx,g,T,m,elo,es,ei,128);ratio=(y[2]+y[3])/(y[0]+y[1]);exact=np.exp(-g*e/(kB*T));los.append(dict(tag=tag,T_K=T,down_emit_ps=y[0],down_abs_ps=y[1],up_emit_ps=y[2],up_abs_ps=y[3],balance_relative_error=abs(ratio/exact-1),quadrature_relative_error=max(abs(np.array(y)-yy)/np.maximum(np.abs(yy),1e-100))))
    r.table(D/'r2_lo.csv',los);results['lo']=los;print('LO done',flush=True)
    results['negf']=[negf(8001),negf(16001)];print('NEGF done',flush=True)
    results['waveguide']={str(N):slab(h*c/(gap*e),N*r.L*1e-9,3.2,3.05) for N in [20,40,60]};freq=4e12;rs=np.sqrt(np.pi*freq*mu_0/4.1e7);eta0=np.sqrt(mu_0/epsilon_0)/3.6;results['THz_parallel_plate']={'f_Hz':freq,'spacing_um':10,'sigma_Sm':4.1e7,'surface_R_ohm':rs,'alpha_power_cm':2*rs/(eta0*10e-6)/100}
    opt=poly_opt(pp);r.table(D/'r2_continuous_candidates.csv',opt);results['continuous_optimum']=opt[0];results['candidate_count']=len(opt);results['poly_agreement_max']=max(x['poly_match'] for x in opt);print('opt',opt[0],flush=True)
    old=json.loads((D/'results.json').read_text())['hot'];T=old['T'];s=old['s'];kw=[old[x] for x in ('N','am','ns','Om')];st=[]
    for cth in [1e-5,1e-4,1e-3]:
      fun=lambda x:photon_heat(x[1],x[0],*kw,pp,cth);x=np.array([s,T]);h1=1e-5;h2=1e-3;jac=np.column_stack([(fun(x+np.array([h1,0]))-fun(x-np.array([h1,0])))/(2*h1),(fun(x+np.array([0,h2]))-fun(x-np.array([0,h2])))/(2*h2)]);st.append(dict(C_JK=cth,trace=float(np.trace(jac)),det=float(np.linalg.det(jac)),eigs_real=np.linalg.eigvals(jac).real.tolist(),eigs_imag=np.linalg.eigvals(jac).imag.tolist()))
    results['optothermal']=st;sens=[]
    for kx,sign in itertools.product(range(len(r.TH)),[-1,1]):
      thx=r.TH.copy();thx[kx]+=.1*sign;Bx=spectrum(thx,r.FIELD,r.MW,r.MB,r.OFFSET,round(sum(thx)/.05));ps=pairs(Bx,.20,.32)
      if ps:
        dip,u,l,g=ps[0];sens.append(dict(layer=kx+1,delta_nm=.1*sign,gap_eV=g,dip_nm=dip,wavelength_um=h*c/(e*g)*1e6))
    r.table(D/'r2_tolerances.csv',sens);results['tolerances']={'cases':len(sens),'gap_min_eV':min(x['gap_eV'] for x in sens),'gap_max_eV':max(x['gap_eV'] for x in sens)}
    for name,zz,vv,ee,vec,ix,dd,L in [('midIR',z,V,E,v,ids,dz,r.L),('thz',zt,Vt,Et,vt,ti,dzt,sum(th))]:
      fig,ax=plt.subplots(figsize=(7,3.3));ax.plot(zz,vv,color='black',lw=.9,label='biased + Hartree')
      for kx,col in enumerate(['tab:red','tab:blue']):ax.plot(zz,ee[ix[kx]]+vec[:,ix[kx]]**2/dd*.12,color=col,label=['upper candidate','lower candidate'][kx])
      ax.set(xlim=(-L,L),xlabel='Growth coordinate (nm)',ylabel='Energy (eV)');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(F/f'r2_{name}.pdf');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,3.3))
    for tag in ['midIR','THz']:
      a1=[x for x in los if x['tag']==tag];ax.plot([x['T_K'] for x in a1],[x['down_emit_ps']+x['down_abs_ps'] for x in a1],'-o',label=tag+' down');ax.plot([x['T_K'] for x in a1],[x['up_emit_ps']+x['up_abs_ps'] for x in a1],'--s',label=tag+' up')
    ax.set(xlabel='Temperature (K)',ylabel='LO rate (1/ps)',yscale='log');ax.legend(fontsize=8);fig.tight_layout();fig.savefig(F/'r2_lo.pdf');plt.close(fig)
    (D/'r2_results.json').write_text(json.dumps(results,indent=2));print('COMPLETE',flush=True)
if __name__=='__main__':main()
